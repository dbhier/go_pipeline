#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug 18 07:33:34 2026

@author: danielhier
"""

#!/usr/bin/env python3
"""
Combined CLI: Layer 1 (fuzzy match + confirm) -> Layer 2 (GO CC lookup +
bucket join) -> Layer 3 (dendrogram render) -> optional Layer 4 (LLM
explanation) for one protein per run.

Usage:
    python protein_pipeline.py "<protein name, symbol, or UniProt accession>" [output.png] [--text-tree] [--explain] [--model MODEL_ID]

If the output path is omitted, the PNG is saved as "<SYMBOL>_dendrogram.png"
in the current directory. Pass --text-tree to also print a compact,
horizontal console tree of populated buckets only. Pass --explain to also
run Layer 4: this makes a real (billed) call to the Anthropic API using the
ANTHROPIC_API_KEY already set on disk, prints the explanation, and saves it
as "<SYMBOL>_explanation.txt" next to the PNG. Without --explain, Layers 1-3
run exactly as before -- no API call, no cost.
"""



import argparse
from pathlib import Path

from layer1_fuzzy_match import HGNCIndex, confirm_candidate_cli
from layer2_tree_builder import GOCCIndex
from layer4_llm_explanation import DEFAULT_MODEL, explain_protein_location
from protein_dendrogram import draw_protein_tree

HGNC_PATH = Path(__file__).parent / "hgnc_complete_set.txt"
GO_CC_PATH = Path(__file__).parent / "data" / "uniprot_human_go_cc_full.tsv"
BUCKET_ASSIGNMENT_PATH = Path(__file__).parent / "data" / "location_primary_assignment.csv"


def render_text_tree(protein_label: str, total_count: int, tree: dict) -> str:
    """Returns a compact ASCII view of the populated location tree only."""

    def _walk(node, prefix: str = "") -> list[str]:
        items = list(node.items())
        lines: list[str] = []
        for i, (label, value) in enumerate(items):
            is_last = i == len(items) - 1
            branch = "└── " if is_last else "├── "
            child_prefix = prefix + ("    " if is_last else "│   ")
            if isinstance(value, dict):
                lines.append(f"{prefix}{branch}{label}")
                lines.extend(_walk(value, child_prefix))
            else:
                lines.append(f"{prefix}{branch}{label} (n={value})")
        return lines

    lines = [f"{protein_label} — {total_count} GO CC terms", ""]
    lines.extend(_walk(tree))
    return "\n".join(lines)


def run_pipeline(
    query: str,
    out_path: str | None = None,
    explain: bool = False,
    model: str = DEFAULT_MODEL,
    text_tree: bool = False,
) -> str | None:
    """Runs Layers 1-3 for one query, then Layer 4 if explain=True. Returns
    the output PNG path on success, or None if the user cancelled at the
    Layer 1 confirmation step or the resolved accession has no GO CC
    annotations to render."""

    # --- Layer 1: resolve query -> confirmed UniProt accession ---
    hgnc = HGNCIndex(str(HGNC_PATH))
    candidates = hgnc.search(query, top_n=10)
    confirmed = confirm_candidate_cli(candidates, query)
    if confirmed is None:
        print(f"Cancelled: no accession confirmed for '{query}'.")
        return None

    # --- Layer 2: GO CC lookup + bucket join -> tree dict ---
    go_index = GOCCIndex(str(GO_CC_PATH), str(BUCKET_ASSIGNMENT_PATH))
    try:
        result = go_index.build_tree(confirmed.uniprot_id)
    except KeyError as e:
        print(f"Error: {e}")
        return None

    if not result.tree:
        print(
            f"{confirmed.symbol} ({confirmed.uniprot_id}) has no GO CC "
            f"annotations that map to a location bucket -- nothing to render."
        )
        return None

    if result.unmapped_go_ids:
        print(
            f"Note: {len(result.unmapped_go_ids)} GO CC annotation(s) for "
            f"{confirmed.symbol} are not present in the bucket-assignment "
            f"table and were excluded: {', '.join(result.unmapped_go_ids)}"
        )

    protein_label = f"{confirmed.symbol} ({confirmed.uniprot_id})"

    if text_tree:
        print("\n" + render_text_tree(protein_label, result.total_count, result.tree) + "\n")

    # --- Layer 3: render dendrogram PNG ---
    if out_path is None:
        out_path = f"{confirmed.symbol}_dendrogram.png"
    draw_protein_tree(protein_label, result.total_count, result.tree, out_path)

    # --- Layer 4 (optional): LLM explanation of the location profile ---
    if explain:
        print("\nGenerating LLM explanation (Layer 4)...")
        try:
            explanation = explain_protein_location(protein_label, result, model=model)
        except Exception as e:
            print(f"Layer 4 failed: {e}")
        else:
            print("\n" + "=" * 60)
            print(f"EXPLANATION: {protein_label}")
            print("=" * 60)
            print(explanation)
            explanation_path = Path(out_path).with_name(
                Path(out_path).stem + "_explanation.txt"
            )
            explanation_path.write_text(explanation, encoding="utf-8")
            print(f"\nSaved explanation to {explanation_path}")

    return out_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Layer 1-3 protein location pipeline, with optional Layer 4 LLM explanation."
    )
    parser.add_argument("query", help="Protein name, gene symbol, or UniProt accession")
    parser.add_argument("output", nargs="?", default=None, help="Output PNG path (optional)")
    parser.add_argument(
        "--text-tree",
        action="store_true",
        help="Also print a compact console tree of populated location buckets",
    )
    parser.add_argument(
        "--explain",
        action="store_true",
        help="Also run Layer 4: generate an LLM explanation (real Anthropic API call)",
    )
    parser.add_argument(
        "--model",
        default=DEFAULT_MODEL,
        help=f"Anthropic model for the explanation (default: {DEFAULT_MODEL})",
    )
    args = parser.parse_args()
    run_pipeline(
        args.query,
        args.output,
        explain=args.explain,
        model=args.model,
        text_tree=args.text_tree,
    )
