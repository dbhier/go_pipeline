"""
Layer 1 -- User Input Layer for the protein-dendrogram pipeline.

Accepts free-text protein input (e.g. "tubulin", "GRIN1", "Q05586") and
resolves it to a specific UniProt accession + HGNC symbol, presenting
ranked candidates for user confirmation when the input is ambiguous.

Reference data: hgnc_complete_set.txt (HGNC complete gene set -- symbol,
aliases, previous symbols, full name, UniProt id(s)). This is the ONLY
new reference file Layer 1 needed; no existing file in the project tree
had a name/alias -> UniProt mapping (verified against
data/uniprot_human_go_cc_full.tsv, which has only Entry + GO CC columns).

Usage as a library:
    from layer1_fuzzy_match import HGNCIndex
    idx = HGNCIndex("hgnc_complete_set.txt")
    candidates = idx.search("tubulin", top_n=10)
    for c in candidates:
        print(c.score, c.symbol, c.uniprot_id, c.name, c.matched_on)

Usage as a CLI (interactive confirmation):
    python layer1_fuzzy_match.py "tubulin"
    python layer1_fuzzy_match.py "Q05586"      # direct accession, skips fuzzy match
"""
from __future__ import annotations

import csv
import re
import sys
from dataclasses import dataclass, field

try:
    from rapidfuzz import fuzz
except ImportError:
    fuzz = None  # falls back to a plain substring/difflib scorer below

UNIPROT_ACCESSION_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$")


@dataclass
class Candidate:
    score: float
    symbol: str
    hgnc_id: str
    name: str
    uniprot_id: str          # primary (first) UniProt accession
    uniprot_ids_all: list    # full list, in case of multiple isoform accessions
    matched_on: str          # which field/term produced the match, for transparency


@dataclass
class HGNCRecord:
    hgnc_id: str
    symbol: str
    name: str
    uniprot_ids: list
    search_terms: dict = field(default_factory=dict)  # term -> field label


def _split_pipe(value: str) -> list:
    return [v.strip() for v in (value or "").split("|") if v.strip()]


class HGNCIndex:
    def __init__(self, hgnc_tsv_path: str):
        self.records: list[HGNCRecord] = []
        with open(hgnc_tsv_path, encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                uniprot_ids = _split_pipe(row.get("uniprot_ids", ""))
                if not uniprot_ids:
                    continue  # Layer 2 needs a UniProt accession to join against GO CC data
                symbol = row.get("symbol", "").strip()
                if not symbol:
                    continue
                name = row.get("name", "").strip()
                terms = {symbol.lower(): "approved symbol"}
                # gene_group (e.g. "Tubulin beta family") is checked ahead of the
                # generic name/alias fields -- it's the strongest signal for a
                # bare family-name query like "tubulin", since it's a curated,
                # precise family label rather than free text that happens to
                # mention the word (e.g. a tubulin-*modifying enzyme*'s name).
                for group in _split_pipe(row.get("gene_group", "")):
                    terms.setdefault(group.lower(), "gene family")
                if name:
                    terms.setdefault(name.lower(), "full name")
                for alias in _split_pipe(row.get("alias_symbol", "")):
                    terms.setdefault(alias.lower(), "alias symbol")
                for prev in _split_pipe(row.get("prev_symbol", "")):
                    terms.setdefault(prev.lower(), "previous symbol")
                for alias_name in _split_pipe(row.get("alias_name", "")):
                    terms.setdefault(alias_name.lower(), "alias name")
                for prev_name in _split_pipe(row.get("prev_name", "")):
                    terms.setdefault(prev_name.lower(), "previous name")
                self.records.append(
                    HGNCRecord(
                        hgnc_id=row.get("hgnc_id", "").strip(),
                        symbol=symbol,
                        name=name,
                        uniprot_ids=uniprot_ids,
                        search_terms=terms,
                    )
                )

    def lookup_accession(self, accession: str) -> HGNCRecord | None:
        """Direct reverse lookup: UniProt accession -> HGNC record, if known."""
        accession = accession.strip().upper()
        for rec in self.records:
            if accession in [u.upper() for u in rec.uniprot_ids]:
                return rec
        return None

    def search(self, query: str, top_n: int = 10) -> list[Candidate]:
        query = query.strip()
        if not query:
            return []

        # Direct UniProt accession input -- skip fuzzy matching entirely.
        if UNIPROT_ACCESSION_RE.match(query.upper()):
            rec = self.lookup_accession(query)
            if rec:
                return [
                    Candidate(
                        score=100.0,
                        symbol=rec.symbol,
                        hgnc_id=rec.hgnc_id,
                        name=rec.name,
                        uniprot_id=rec.uniprot_ids[0],
                        uniprot_ids_all=rec.uniprot_ids,
                        matched_on="direct UniProt accession",
                    )
                ]
            # Unknown accession to HGNC (e.g. non-human/obsolete) -- return as an
            # unconfirmed pass-through candidate; Layer 2 can still try the join.
            return [
                Candidate(
                    score=50.0,
                    symbol="(unknown symbol)",
                    hgnc_id="",
                    name="(not found in HGNC complete set)",
                    uniprot_id=query.upper(),
                    uniprot_ids_all=[query.upper()],
                    matched_on="direct UniProt accession (unverified against HGNC)",
                )
            ]

        query_lower = query.lower()
        scored: list[Candidate] = []
        for rec in self.records:
            best_score = 0.0
            best_term = None
            best_field = None
            for term, field_label in rec.search_terms.items():
                if len(term) < 3:
                    continue  # 1-2 char aliases/symbols are too short for any fuzzy match to be meaningful
                if term == query_lower:
                    score = 100.0
                elif fuzz is not None:
                    # Weighted blend, not max(). token_set_ratio alone treats any
                    # term that fully CONTAINS the query as a tied 100 regardless
                    # of what else is in the term -- e.g. query "tubulin" scores
                    # 100 against both "tubulin alpha family" (a real tubulin) AND
                    # "tubulin polyglutamylase complex subunits" (an unrelated
                    # tubulin-modifying enzyme), an unwanted tie. token_sort_ratio
                    # (whole-string similarity) breaks that tie correctly: 51.9 vs
                    # 29.8, because the real family name is much closer in overall
                    # length/shape to the bare query. Blending keeps token_set's
                    # subset-match credit while using token_sort to separate loose
                    # from tight matches, and it also avoids the short-alias false-
                    # positive problem partial_ratio/WRatio had (verified: "in"/"gr"
                    # style 2-letter aliases score in the 40s-50s here, well under
                    # threshold, instead of the artificial ~90-100 partial_ratio gave).
                    score = 0.6 * fuzz.token_set_ratio(query_lower, term) + 0.4 * fuzz.token_sort_ratio(query_lower, term)
                    # Clean word-boundary prefix bonus. Regression case: query
                    # "cytochrome c" vs HGNC's systematic name for the real gene,
                    # "cytochrome c, somatic" (score ~83.6), loses to the unrelated
                    # gene CYC1's name "cytochrome c1" (score 96.0) on pure edit
                    # distance, because "c1" is only one character different from
                    # "c". The distinguishing signal: in "c1" the extra character is
                    # glued directly onto the query with no separator (a different
                    # paralog, e.g. c1/c2/b5), whereas in ", somatic" the query is
                    # followed by a non-alphanumeric break (a genuine continuation
                    # of the same base name). Reward only the latter pattern.
                    if term.startswith(query_lower) and (
                        len(term) == len(query_lower) or not term[len(query_lower)].isalnum()
                    ):
                        score = min(97.0, score + 8.0)
                else:
                    score = 100.0 if query_lower in term or term in query_lower else 0.0
                if score > best_score:
                    best_score, best_term, best_field = score, term, field_label
            if best_score >= 70.0:
                # Tie-break signal for the very common case of ties at score=100
                # (a generic word like "tubulin" matches dozens of gene names that
                # merely mention it, e.g. tubulin-modifying enzymes). Prefer records
                # whose matched term STARTS WITH the query -- "tubulin beta 3 class
                # iii" starts with "tubulin" (a real tubulin); "alpha tubulin
                # acetyltransferase 1" does not (a tubulin-modifying enzyme).
                starts_with = best_term.startswith(query_lower)
                scored.append(
                    (
                        Candidate(
                            score=round(best_score, 1),
                            symbol=rec.symbol,
                            hgnc_id=rec.hgnc_id,
                            name=rec.name,
                            uniprot_id=rec.uniprot_ids[0],
                            uniprot_ids_all=rec.uniprot_ids,
                            matched_on=f"{best_field}: '{best_term}'",
                        ),
                        starts_with,
                    )
                )
        field_priority = {
            "approved symbol": 0,
            "full name": 1,
            "gene family": 2,
            "alias symbol": 3,
            "previous symbol": 4,
            "alias name": 5,
            "previous name": 6,
        }
        scored.sort(
            key=lambda pair: (
                -pair[0].score,
                not pair[1],
                field_priority.get(pair[0].matched_on.split(":")[0], 9),
                pair[0].symbol,
            )
        )
        return [c for c, _ in scored[:top_n]]


def confirm_candidate_cli(candidates: list[Candidate], query: str) -> Candidate | None:
    """Prints ranked candidates and prompts the user to confirm one. Returns
    the confirmed Candidate, or None if the user aborts."""
    if not candidates:
        print(f"No match found for '{query}'.")
        return None
    if len(candidates) == 1 and candidates[0].score == 100.0:
        c = candidates[0]
        print(f"Resolved '{query}' -> {c.symbol} ({c.uniprot_id}) -- {c.name}")
        return c
    print(f"'{query}' matched {len(candidates)} candidate(s):\n")
    for i, c in enumerate(candidates, 1):
        print(f"  [{i}] {c.symbol:<12} {c.uniprot_id:<10} score={c.score:<5} {c.name}")
        print(f"       matched on: {c.matched_on}")
    while True:
        choice = input(f"\nSelect 1-{len(candidates)} (or 0 to cancel): ").strip()
        if choice == "0":
            return None
        if choice.isdigit() and 1 <= int(choice) <= len(candidates):
            return candidates[int(choice) - 1]
        print("Invalid selection, try again.")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python layer1_fuzzy_match.py <protein name or UniProt accession>")
        sys.exit(1)
    query = " ".join(sys.argv[1:])
    idx = HGNCIndex("hgnc_complete_set.txt")
    print(f"Loaded {len(idx.records)} HGNC records with a UniProt mapping.\n")
    candidates = idx.search(query, top_n=15)
    confirmed = confirm_candidate_cli(candidates, query)
    if confirmed:
        print(f"\nCONFIRMED: {confirmed.symbol} / {confirmed.uniprot_id} -- {confirmed.name}")
