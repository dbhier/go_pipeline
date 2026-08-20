#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug 18 08:34:31 2026

@author: danielhier
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-



import csv
import re
from pathlib import Path

BASE = Path(__file__).parent
HGNC_PATH = BASE / "hgnc_complete_set.txt"
UNIPROT_GO_CC_PATH = BASE / "data" / "uniprot_human_go_cc_full.tsv"
OUT_PATH = BASE / "data" / "uniprot_human_go_cc_long.csv"


GO_TERM_RE = re.compile(r"^(?P<name>.+?)\s*\\[(?P<go_id>GO:\\d{7})\\]$")

def split_pipe(value: str) -> list[str]:
    return [v.strip() for v in (value or "").split("|") if v.strip()]


def parse_go_cc_field(raw: str) -> list[tuple[str, str]]:
    if not raw or not raw.strip():
        return []

    out: list[tuple[str, str]] = []
    for chunk in raw.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        m = GO_TERM_RE.match(chunk)
        if m:
            out.append((m.group("go_id"), m.group("name").strip()))
    return out


def load_uniprot_to_symbol(hgnc_path: Path) -> dict[str, str]:
    uniprot_to_symbol: dict[str, str] = {}

    with hgnc_path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            symbol = (row.get("symbol") or "").strip()
            if not symbol:
                continue

            for uid in split_pipe(row.get("uniprot_ids", "")):
                uniprot_to_symbol.setdefault(uid, symbol)

    return uniprot_to_symbol


def build_long_csv() -> None:
    uniprot_to_symbol = load_uniprot_to_symbol(HGNC_PATH)

    total_proteins = 0
    total_rows = 0
    parsed_rows = 0
    skipped_chunks = 0

    with UNIPROT_GO_CC_PATH.open(encoding="utf-8") as fin, OUT_PATH.open(
        "w", encoding="utf-8", newline=""
    ) as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        writer = csv.DictWriter(
            fout,
            fieldnames=["uniprot_id", "gene_symbol", "go_id", "go_name"],
        )
        writer.writeheader()

        for row in reader:
            uniprot_id = (row.get("Entry") or "").strip()
            raw_go_cc = row.get("Gene Ontology (cellular component)", "")

            if not uniprot_id:
                continue

            total_proteins += 1
            parsed = parse_go_cc_field(raw_go_cc)

            if raw_go_cc and raw_go_cc.strip():
                raw_chunks = [c.strip() for c in raw_go_cc.split(";") if c.strip()]
                skipped_chunks += max(0, len(raw_chunks) - len(parsed))

            for go_id, go_name in parsed:
                writer.writerow(
                    {
                        "uniprot_id": uniprot_id,
                        "gene_symbol": uniprot_to_symbol.get(uniprot_id, ""),
                        "go_id": go_id,
                        "go_name": go_name,
                    }
                )
                parsed_rows += 1

    print(f"Wrote: {OUT_PATH}")
    print(f"Proteins scanned: {total_proteins}")
    print(f"Annotation rows written: {parsed_rows}")
    print(f"Unparsed chunks skipped: {skipped_chunks}")


if __name__ == "__main__":
    build_long_csv()
