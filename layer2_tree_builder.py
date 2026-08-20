"""
Layer 2: given a confirmed UniProt accession, look up its GO Cellular
Component (CC) annotations and join each GO id against the location
bucket-assignment table to build the nested tree dict expected by
draw_protein_tree() (Layer 3) -- {branch: {level4: {level5_or_leaf: n}}}.

Data sources (pulled from the Mac project, see data/ in this folder):
  - data/uniprot_human_go_cc_full.tsv
        columns: Entry, "Gene Ontology (cellular component)"
        second column is a semicolon-separated list of
        "term name [GO:XXXXXXX]" entries per UniProt accession.
  - data/location_primary_assignment.csv
        columns: go_id, name, native_branch, level4_bucket, level4_key,
        level5_bucket, level5_key, resolution_basis
        (4,076 GO CC terms -> their bucket path in the 3-branch taxonomy)

Only populated buckets are included in the output tree (per the existing
draw_protein_tree contract) -- there are no empty placeholder branches.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field

GO_TERM_RE = re.compile(r"^(?P<name>.+?)\s*\[(?P<go_id>GO:\d{7})\]$")


@dataclass
class GOAnnotation:
    go_id: str
    term_name: str  # UniProt's own label for the term (not used for bucketing,
    # kept only for diagnostics / the Layer 4 prompt)


@dataclass
class BucketEntry:
    name: str
    native_branch: str  # "CAS" | "PCC" | "VC"
    level4_bucket: str  # display name, "" if this GO id is a branch root
    level5_bucket: str  # display name, "" if the leaf sits at level4


@dataclass
class ProteinGOResult:
    uniprot_id: str
    annotations: list[GOAnnotation] = field(default_factory=list)
    unmapped_go_ids: list[str] = field(default_factory=list)  # GO ids annotated
    # to this protein but absent from the bucket-assignment table (unexpected;
    # surfaced so it's never silently dropped)
    tree: dict = field(default_factory=dict)

    @property
    def total_count(self) -> int:
        return len(self.annotations) - len(self.unmapped_go_ids)


def _parse_go_cc_field(raw: str) -> list[GOAnnotation]:
    """Parses UniProt's 'term name [GO:XXXXXXX]; term name [GO:XXXXXXX]; ...'
    format into a list of GOAnnotation. Skips empty/malformed entries."""
    if not raw or not raw.strip():
        return []
    out = []
    for chunk in raw.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        m = GO_TERM_RE.match(chunk)
        if m:
            out.append(GOAnnotation(go_id=m.group("go_id"), term_name=m.group("name").strip()))
        # Silently skip chunks that don't match the expected "name [GO:...]"
        # shape rather than raising -- a handful of malformed rows should
        # never crash a whole pipeline run; unmapped_go_ids below is the
        # visible signal for anything genuinely lost.
    return out


class GOCCIndex:
    """Loads and indexes the two Mac-sourced data files."""

    def __init__(
        self,
        uniprot_go_cc_path: str = "data/uniprot_human_go_cc_full.tsv",
        bucket_assignment_path: str = "data/location_primary_assignment.csv",
    ):
        self.uniprot_go_cc_path = uniprot_go_cc_path
        self.bucket_assignment_path = bucket_assignment_path

        # accession -> raw GO CC field (lazy-parsed per protein, since a
        # typical run only looks up 1 protein at a time)
        self._uniprot_raw: dict[str, str] = {}
        with open(uniprot_go_cc_path, encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            go_cc_col = "Gene Ontology (cellular component)"
            for row in reader:
                entry = row.get("Entry", "").strip()
                if entry:
                    self._uniprot_raw[entry] = row.get(go_cc_col, "")

        # go_id -> BucketEntry
        self._bucket_index: dict[str, BucketEntry] = {}
        with open(bucket_assignment_path, encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                go_id = row["go_id"].strip()
                self._bucket_index[go_id] = BucketEntry(
                    name=row.get("name", "").strip(),
                    native_branch=row.get("native_branch", "").strip(),
                    level4_bucket=row.get("level4_bucket", "").strip(),
                    level5_bucket=row.get("level5_bucket", "").strip(),
                )

    def has_accession(self, uniprot_id: str) -> bool:
        return uniprot_id in self._uniprot_raw

    def build_tree(self, uniprot_id: str) -> ProteinGOResult:
        """Full Layer 2 pipeline for one confirmed accession: fetch its GO CC
        annotations, join each against the bucket table, and build the nested
        tree dict. Raises KeyError if the accession has no GO CC row at all
        (distinct from an accession that has a row but an empty annotation
        list, which is valid and yields an empty tree)."""
        if uniprot_id not in self._uniprot_raw:
            raise KeyError(
                f"UniProt accession {uniprot_id!r} not found in {self.uniprot_go_cc_path}"
            )

        annotations = _parse_go_cc_field(self._uniprot_raw[uniprot_id])
        result = ProteinGOResult(uniprot_id=uniprot_id, annotations=annotations)

        # counts[branch][level4][level5_or_None] = n
        counts: dict[str, dict[str, dict[str | None, int]]] = {}

        for ann in annotations:
            entry = self._bucket_index.get(ann.go_id)
            if entry is None:
                result.unmapped_go_ids.append(ann.go_id)
                continue
            branch = entry.native_branch
            level4 = entry.level4_bucket
            level5 = entry.level5_bucket or None
            if not branch:
                # Shouldn't happen for a real protein annotation (this pattern
                # is reserved for the 3 branch-root GO terms themselves), but
                # guard defensively rather than crash or silently drop.
                branch = "(unresolved branch)"
            if not level4:
                # GO id is a genuine branch root/unclassified term with no
                # level4 bucket at all -- bucket it visibly instead of
                # dropping it. Matches the label used for this exact case in
                # the original hand-curated ATP1A1 reference (PCC branch:
                # a bare "protein-containing complex" annotation with no
                # further sub-classification -> "(unclassified complex)").
                level4 = "(unclassified complex)" if branch == "PCC" else "(branch root / unbucketed)"
            counts.setdefault(branch, {}).setdefault(level4, {}).setdefault(level5, 0)
            counts[branch][level4][level5] += 1

        # Convert to the exact nested-dict shape draw_protein_tree expects:
        # a level4 bucket with ONLY level5=None entries collapses to a single
        # leaf int at level4; a level4 bucket with any real level5 keys
        # becomes a dict of level5 -> leaf int (level5=None entries, if any,
        # are folded in under a "(unclassified)" leaf so no count is lost).
        tree: dict = {}
        for branch, l4_map in counts.items():
            tree[branch] = {}
            for level4, l5_map in l4_map.items():
                if set(l5_map.keys()) == {None}:
                    tree[branch][level4] = l5_map[None]
                else:
                    sub = {}
                    for level5, n in l5_map.items():
                        key = level5 if level5 is not None else "(unclassified)"
                        sub[key] = n
                    tree[branch][level4] = sub

        result.tree = tree
        return result


if __name__ == "__main__":
    import json

    idx = GOCCIndex()
    # Regression check against the GRIN1 reference dendrogram (Q05586,
    # attached by the user): expected 19 total GO CC terms.
    res = idx.build_tree("Q05586")
    print(f"GRIN1 (Q05586): {res.total_count} GO CC terms mapped, "
          f"{len(res.unmapped_go_ids)} unmapped")
    print(json.dumps(res.tree, indent=2))
    if res.unmapped_go_ids:
        print("Unmapped GO ids:", res.unmapped_go_ids)
