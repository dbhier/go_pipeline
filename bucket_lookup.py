#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reverse bucket lookup for the GO location hierarchy project.

Accepts a free-text Level 4 or Level 5 bucket label (for example "synapse",
"dendrite", or "plasma membrane"), fuzzy-matches it against the curated
bucket registry in data/location_primary_assignment.csv, asks the user to
confirm one match, then returns either:
  - the GO CC terms assigned to that bucket (--terms), or
  - the human proteins/genes carrying at least one GO CC annotation assigned
    to that bucket (--genes).

With --genes, you can additionally break the gene list down by Human Protein
Atlas (HPA) "Protein class" using proteinatlas_flat.tsv as a lookup:
  - --by-class prints a text table (with an ASCII bar) in the console.
  - --plot PNG_PATH saves the same breakdown as a horizontal bar chart PNG
    (implies --by-class).

Note: a protein can belong to more than one HPA protein class, so it is
counted once per class it belongs to; class counts can sum to more than the
total number of genes.

Search space is intentionally restricted to Level 4 and Level 5 bucket labels
only. Branch labels (CAS/PCC/VC) and raw GO term names are NOT searched.

Examples:
    python bucket_lookup.py "synapse" --genes
    python bucket_lookup.py "dendrit" --terms
    python bucket_lookup.py "plasma membrane" --genes
    python bucket_lookup.py "axon" --genes --by-class
    python bucket_lookup.py "axon" --genes --plot axon_protein_classes.png
"""




from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

try:
    from rapidfuzz import fuzz
except ImportError:
    fuzz = None

GO_CC_LONG_PATH = Path(__file__).parent / "data" / "uniprot_human_go_cc_long.csv"
BUCKET_ASSIGNMENT_PATH = Path(__file__).parent / "data" / "location_primary_assignment.csv"
PROTEINATLAS_PATH = Path(__file__).parent / "proteinatlas_flat.tsv"







@dataclass
class BucketCandidate:
    score: float
    bucket_label: str
    bucket_level: str
    parent_level4: str
    match_source: str


@dataclass
class BucketAssignment:
    go_id: str
    go_name: str
    native_branch: str
    level4_bucket: str
    level5_bucket: str


@dataclass
class GeneHit:
    symbol: str
    uniprot_id: str
    matched_go_count: int
    matched_go_ids: list[str] = field(default_factory=list)


def _split_pipe(value: str) -> list[str]:
    return [v.strip() for v in (value or "").split("|") if v.strip()]


def _parse_go_cc_field(raw: str) -> list[tuple[str, str]]:
    if not raw or not raw.strip():
        return []

    out = []
    for chunk in raw.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        m = GO_TERM_RE.match(chunk)
        if m:
            out.append((m.group("go_id"), m.group("name").strip()))
    return out


class BucketIndex:
    def __init__(
        self,
        bucket_assignment_path: str = str(BUCKET_ASSIGNMENT_PATH),
        uniprot_go_cc_path: str = str(GO_CC_LONG_PATH),
    ):

        self.bucket_assignment_path = bucket_assignment_path
        self.uniprot_go_cc_path = uniprot_go_cc_path


        self.assignments: list[BucketAssignment] = []
        self.level4_labels: set[str] = set()
        self.level5_labels: set[str] = set()
        self.level5_to_level4: dict[str, set[str]] = defaultdict(set)
        self.go_to_assignment: dict[str, BucketAssignment] = {}

        with open(bucket_assignment_path, encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                a = BucketAssignment(
                    go_id=row["go_id"].strip(),
                    go_name=row.get("name", "").strip(),
                    native_branch=row.get("native_branch", "").strip(),
                    level4_bucket=row.get("level4_bucket", "").strip(),
                    level5_bucket=row.get("level5_bucket", "").strip(),
                )
                self.assignments.append(a)
                self.go_to_assignment[a.go_id] = a

                if a.level4_bucket:
                    self.level4_labels.add(a.level4_bucket)
                if a.level5_bucket:
                    self.level5_labels.add(a.level5_bucket)
                    if a.level4_bucket:
                        self.level5_to_level4[a.level5_bucket].add(a.level4_bucket)
        self.uniprot_to_go: dict[str, list[tuple[str, str]]] = defaultdict(list)
        self.uniprot_to_symbol: dict[str, str] = {}

        with open(uniprot_go_cc_path, encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                entry = (row.get("uniprot_id") or "").strip()
                go_id = (row.get("go_id") or "").strip()
                go_name = (row.get("go_name") or "").strip()
                gene_symbol = (row.get("gene_symbol") or "").strip()

                if not entry or not go_id:
                    continue

                self.uniprot_to_go[entry].append((go_id, go_name))

                if gene_symbol:
                    self.uniprot_to_symbol.setdefault(entry, gene_symbol)



    def _score(self, query: str, target: str) -> float:
        q = query.lower().strip()
        t = target.lower().strip()

        if not q or not t:
            return 0.0
        if q == t:
            return 100.0
        if q in t:
            return 96.0 - 0.15 * max(0, len(t) - len(q))

        if fuzz is not None:
            return max(
                fuzz.WRatio(q, t),
                fuzz.partial_ratio(q, t) * 0.97,
                fuzz.token_sort_ratio(q, t) * 0.95,
            )

        import difflib
        return difflib.SequenceMatcher(None, q, t).ratio() * 100.0

    def search(self, query: str, top_n: int = 10) -> list[BucketCandidate]:
        query = query.strip()
        if not query:
            return []

        candidates: list[BucketCandidate] = []

        for label in sorted(self.level4_labels):
            candidates.append(
                BucketCandidate(
                    score=self._score(query, label),
                    bucket_label=label,
                    bucket_level="level4",
                    parent_level4="",
                    match_source=label,
                )
            )

        for label in sorted(self.level5_labels):
            parents = sorted(self.level5_to_level4.get(label, set()))
            parent_text = parents[0] if parents else ""
            candidates.append(
                BucketCandidate(
                    score=self._score(query, label),
                    bucket_label=label,
                    bucket_level="level5",
                    parent_level4=parent_text,
                    match_source=label,
                )
            )

        candidates = [c for c in candidates if c.score >= 60]
        candidates.sort(
            key=lambda c: (-c.score, c.bucket_level != "level5", c.bucket_label.lower())
        )
        return candidates[:top_n]

    def get_terms(self, candidate: BucketCandidate) -> list[BucketAssignment]:
        hits = []
        for a in self.assignments:
            if candidate.bucket_level == "level4":
                if a.level4_bucket == candidate.bucket_label:
                    hits.append(a)
            else:
                if a.level5_bucket == candidate.bucket_label:
                    hits.append(a)

        hits.sort(
            key=lambda a: (
                a.native_branch,
                a.level4_bucket,
                a.level5_bucket,
                a.go_name,
                a.go_id,
            )
        )
        return hits

    def get_genes(self, candidate: BucketCandidate) -> list[GeneHit]:
        target_terms = self.get_terms(candidate)
        target_go_ids = {a.go_id for a in target_terms}

        gene_hits: list[GeneHit] = []
        for uniprot_id, annotations in self.uniprot_to_go.items():
            matched = sorted({go_id for go_id, _name in annotations if go_id in target_go_ids})
            if matched:
                gene_hits.append(
                    GeneHit(
                        symbol=self.uniprot_to_symbol.get(uniprot_id, "?"),
                        uniprot_id=uniprot_id,
                        matched_go_count=len(matched),
                        matched_go_ids=matched,
                    )
                )

        gene_hits.sort(key=lambda g: (-g.matched_go_count, g.symbol, g.uniprot_id))
        return gene_hits


class ProteinAtlasIndex:
    """Lookup of gene identifier -> set of HPA "Protein class" values.

    Built from a flat (one-protein-class-per-row) Human Protein Atlas export
    such as proteinatlas_flat.tsv. A gene commonly appears on several rows,
    once per protein class it belongs to; the "Uniprot" column can also list
    more than one accession per row, separated by a comma.
    """

    def __init__(self, path: str = str(PROTEINATLAS_PATH)):
        self.path = path
        self.uniprot_to_classes: dict[str, set[str]] = defaultdict(set)
        self.symbol_to_classes: dict[str, set[str]] = defaultdict(set)

        with open(path, encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                protein_class = (row.get("Protein class") or "").strip()
                if not protein_class:
                    continue

                gene_symbol = (row.get("Gene") or "").strip()
                if gene_symbol:
                    self.symbol_to_classes[gene_symbol].add(protein_class)

                uniprot_field = (row.get("Uniprot") or "").strip()
                for uniprot_id in _split_comma(uniprot_field):
                    self.uniprot_to_classes[uniprot_id].add(protein_class)

    def classes_for(self, uniprot_id: str, symbol: str = "") -> set[str]:
        classes = self.uniprot_to_classes.get(uniprot_id or "", set())
        if not classes and symbol:
            classes = self.symbol_to_classes.get(symbol, set())
        return classes


def _split_comma(value: str) -> list[str]:
    return [v.strip() for v in (value or "").split(",") if v.strip()]


def classify_gene_hits(
    gene_hits: list[GeneHit], atlas: ProteinAtlasIndex
) -> tuple[dict[str, int], dict[str, list[str]], list[str]]:
    """Tally gene_hits by HPA protein class.

    A gene with multiple protein classes is counted once per class, so the
    returned counts can sum to more than len(gene_hits). Genes with no HPA
    protein class on record are returned separately as 'unclassified'.
    """
    class_counts: dict[str, int] = defaultdict(int)
    class_to_genes: dict[str, list[str]] = defaultdict(list)
    unclassified: list[str] = []

    for g in gene_hits:
        classes = atlas.classes_for(g.uniprot_id, g.symbol)
        if not classes:
            unclassified.append(g.symbol)
            continue
        for c in classes:
            class_counts[c] += 1
            class_to_genes[c].append(g.symbol)

    return dict(class_counts), dict(class_to_genes), unclassified


def print_class_table(
    class_counts: dict[str, int], unclassified: list[str], total_genes: int
) -> None:
    rows = sorted(class_counts.items(), key=lambda kv: (-kv[1], kv[0]))
    if unclassified:
        rows.append(("Unclassified", len(unclassified)))

    print("\nPROTEIN CLASS BREAKDOWN (Human Protein Atlas)")
    print("=" * 60)

    if not rows:
        print("No protein class data found for these genes.")
        return

    max_count = max(count for _, count in rows)
    for name, count in rows:
        bar_len = max(1, round(40 * count / max_count))
        print(f"{name:<38} {count:>4}  {'#' * bar_len}")

    print(
        f"\n{total_genes} gene(s) total. A gene can belong to more than one "
        f"protein class, so counts above may sum to more than {total_genes}."
    )


def plot_class_chart(
    class_counts: dict[str, int],
    unclassified: list[str],
    out_path: str,
    title: str,
) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise SystemExit(
            "--plot requires matplotlib. Install it with: pip install matplotlib"
        ) from exc

    rows = sorted(class_counts.items(), key=lambda kv: kv[1])
    if unclassified:
        rows.append(("Unclassified", len(unclassified)))
        rows.sort(key=lambda kv: kv[1])

    labels = [r[0] for r in rows]
    counts = [r[1] for r in rows]

    fig_height = max(3.0, 0.4 * len(labels) + 1.0)
    fig, ax = plt.subplots(figsize=(9, fig_height))
    ax.barh(labels, counts, color="#4C72B0")
    ax.set_xlabel("Number of proteins")
    ax.set_title(title)

    max_count = max(counts) if counts else 0
    for i, c in enumerate(counts):
        ax.text(c + max_count * 0.01, i, str(c), va="center", fontsize=9)

    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def save_terms_csv(hits: list[BucketAssignment], path: str) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["go_id", "go_name", "native_branch", "level4_bucket", "level5_bucket"]
        )
        for a in hits:
            writer.writerow(
                [a.go_id, a.go_name, a.native_branch, a.level4_bucket, a.level5_bucket]
            )


def save_genes_csv(hits: list[GeneHit], path: str) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["symbol", "uniprot_id", "matched_go_count", "matched_go_ids"])
        for g in hits:
            writer.writerow(
                [g.symbol, g.uniprot_id, g.matched_go_count, "; ".join(g.matched_go_ids)]
            )


def confirm_bucket_cli(candidates: list[BucketCandidate], query: str) -> BucketCandidate | None:
    if not candidates:
        print(f"No bucket match found for '{query}'.")
        return None

    if len(candidates) == 1 and candidates[0].score == 100.0:
        c = candidates[0]
        parent = f" | parent={c.parent_level4}" if c.parent_level4 else ""
        print(f"Resolved '{query}' -> {c.bucket_label} ({c.bucket_level}{parent})")
        return c

    print(f"'{query}' matched {len(candidates)} bucket candidate(s):\n")
    for i, c in enumerate(candidates, 1):
        parent = f" | parent={c.parent_level4}" if c.parent_level4 else ""
        print(
            f"  [{i}] {c.bucket_label:<38} score={c.score:>5.1f}  "
            f"{c.bucket_level}{parent}"
        )

    while True:
        choice = input(f"\nSelect 1-{len(candidates)} (or 0 to cancel): ").strip()
        if choice == "0":
            return None
        if choice.isdigit() and 1 <= int(choice) <= len(candidates):
            return candidates[int(choice) - 1]
        print("Invalid selection.")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reverse lookup from a Level 4/5 bucket label to GO terms or genes."
    )
    parser.add_argument("query", help="Level 4 or Level 5 bucket label to match")

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--genes",
        action="store_true",
        help="Return genes/proteins for the matched bucket",
    )
    group.add_argument(
        "--terms",
        action="store_true",
        help="Return GO CC terms for the matched bucket",
    )

    parser.add_argument(
        "--top",
        type=int,
        default=10,
        help="Number of fuzzy-match candidates to show (default: 10)",
    )

    parser.add_argument(
        "--by-class",
        action="store_true",
        help="With --genes, break the results down by HPA protein class "
        "and print a text table in the console",
    )
    parser.add_argument(
        "--plot",
        metavar="PNG_PATH",
        default=None,
        help="With --genes, save the protein-class breakdown as a bar "
        "chart PNG at this path (implies --by-class)",
    )
    parser.add_argument(
        "--hpa-path",
        default=str(PROTEINATLAS_PATH),
        help="Path to the HPA flat TSV used for the protein-class "
        "breakdown (default: %(default)s)",
    )
    parser.add_argument(
        "--output",
        metavar="CSV_PATH",
        default=None,
        help="Also save the matched terms (--terms) or genes (--genes) to "
        "this CSV file",
    )

    args = parser.parse_args()

    if (args.by_class or args.plot) and not args.genes:
        parser.error("--by-class/--plot require --genes")

    idx = BucketIndex()
    candidates = idx.search(args.query, top_n=args.top)
    confirmed = confirm_bucket_cli(candidates, args.query)

    if confirmed is None:
        print("Cancelled.")
        return

    print("\n" + "=" * 60)

    if args.terms:
        hits = idx.get_terms(confirmed)
        print(f"TERMS: {confirmed.bucket_label} ({confirmed.bucket_level})")
        print("=" * 60)
        print(f"{len(hits)} GO CC term(s)\n")

        for i, a in enumerate(hits, 1):
            sub = f" | level5={a.level5_bucket}" if a.level5_bucket else ""
            print(
                f"[{i}] {a.go_id}  {a.go_name} | branch={a.native_branch} "
                f"| level4={a.level4_bucket}{sub}"
            )

        if args.output:
            save_terms_csv(hits, args.output)
            print(f"\nSaved {len(hits)} term(s) to {args.output}")

    else:
        hits = idx.get_genes(confirmed)
        print(f"GENES: {confirmed.bucket_label} ({confirmed.bucket_level})")
        print("=" * 60)
        print(f"{len(hits)} protein(s) with at least one matching GO CC term\n")

        for i, g in enumerate(hits, 1):
            print(
                f"[{i}] {g.symbol:<12} {g.uniprot_id:<10} "
                f"matched_go={g.matched_go_count:<2} {', '.join(g.matched_go_ids)}"
            )

        if args.by_class or args.plot:
            atlas = ProteinAtlasIndex(args.hpa_path)
            class_counts, _class_to_genes, unclassified = classify_gene_hits(
                hits, atlas
            )
            print_class_table(class_counts, unclassified, len(hits))

            if args.plot:
                title = (
                    f"Protein classes - {confirmed.bucket_label} "
                    f"({len(hits)} proteins)"
                )
                plot_class_chart(class_counts, unclassified, args.plot, title)
                print(f"\nSaved bar chart to {args.plot}")

        if args.output:
            save_genes_csv(hits, args.output)
            print(f"\nSaved {len(hits)} gene(s) to {args.output}")


if __name__ == "__main__":
    main()
