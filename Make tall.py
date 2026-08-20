#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import csv
from pathlib import Path

BASE = Path(__file__).parent
HGNC_PATH = BASE / "hgnc_complete_set.txt"
UNIPROT_GO_CC_PATH = BASE / "data" / "uniprot_human_go_cc_full.tsv"
OUT_PATH = BASE / "data" / "uniprot_human_go_cc_long.csv"


def split_pipe(value):
    return [v.strip() for v in (value or "").split("|") if v.strip()]


def load_uniprot_to_symbol(hgnc_path):
    lookup = {}

    with hgnc_path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            symbol = (row.get("symbol") or "").strip()

            for uniprot_id in split_pipe(row.get("uniprot_ids", "")):
                lookup.setdefault(uniprot_id, symbol)

    return lookup


def parse_go_annotation(chunk):
    chunk = chunk.strip()

    if "[" not in chunk or not chunk.endswith("]"):
        return None

    go_name, bracketed_id = chunk.rsplit("[", 1)
    go_id = bracketed_id[:-1].strip()

    if not go_id.startswith("GO:") or len(go_id) != 10:
        return None

    return go_id, go_name.strip()


def build_long_csv():
    uniprot_to_symbol = load_uniprot_to_symbol(HGNC_PATH)

    proteins = 0
    annotations = 0
    skipped = 0

    with UNIPROT_GO_CC_PATH.open(encoding="utf-8") as fin, \
         OUT_PATH.open("w", encoding="utf-8", newline="") as fout:

        reader = csv.DictReader(fin, delimiter="\t")
        writer = csv.DictWriter(
            fout,
            fieldnames=["uniprot_id", "gene_symbol", "go_id", "go_name"]
        )
        writer.writeheader()

        for row in reader:
            uniprot_id = (row.get("Entry") or "").strip()
            raw_go_cc = (row.get("Gene Ontology (cellular component)") or "").strip()

            if not uniprot_id:
                continue

            proteins += 1

            for chunk in raw_go_cc.split(";"):
                parsed = parse_go_annotation(chunk)

                if parsed is None:
                    if chunk.strip():
                        skipped += 1
                    continue

                go_id, go_name = parsed

                writer.writerow({
                    "uniprot_id": uniprot_id,
                    "gene_symbol": uniprot_to_symbol.get(uniprot_id, ""),
                    "go_id": go_id,
                    "go_name": go_name,
                })
                annotations += 1

    print(f"Wrote: {OUT_PATH}")
    print(f"Proteins scanned: {proteins}")
    print(f"Annotation rows written: {annotations}")
    print(f"Unparsed chunks skipped: {skipped}")


if __name__ == "__main__":
    build_long_csv()
