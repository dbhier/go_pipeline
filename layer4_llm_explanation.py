"""
Layer 4: assembles a grounded LLM prompt for one protein's rendered location
tree (Layer 2/3 output) and calls an LLM to produce a plain-language
explanation of where the protein is found and why.

The prompt is built ONLY from data already in this pipeline -- no term
content is invented or recalled from the model's own training:
  (a) the rendered tree structure itself (branch -> level4 -> level5 -> n)
  (b) the actual GO definition text for every GO:ID that contributed to the
      tree, pulled from data/go-basic.obo
  (c) the branch/level4/level5 bucket definitions from bucket_definitions.json
      for every bucket that appears in this protein's tree

Model call: default is Claude Opus 5 (model id "claude-opus-5"), but the
`model` parameter is swappable to any other Claude model id. API key
resolution order (matching the existing project convention set by
go_audit/adjudicate.py, which reads a local key file rather than an env
var): first checks the ANTHROPIC_API_KEY environment variable, then falls
back to a ".anthropic_key" file in this directory. Point either at the
end user's own key -- nothing here is hardcoded to a specific account.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

DEFAULT_MODEL = "claude-opus-5"
PIPELINE_DIR = Path(__file__).parent
GO_OBO_PATH = PIPELINE_DIR / "data" / "go-basic.obo"
BUCKET_DEFS_PATH = PIPELINE_DIR / "bucket_definitions.json"
BUCKET_ASSIGNMENT_PATH = PIPELINE_DIR / "data" / "location_primary_assignment.csv"
KEY_FILE_PATH = PIPELINE_DIR / ".anthropic_key"


# ---------------------------------------------------------------------------
# go-basic.obo parsing (name + def for specific GO ids only)
# ---------------------------------------------------------------------------

def load_go_definitions(go_ids: set[str], obo_path: str | Path = GO_OBO_PATH) -> dict[str, dict[str, str]]:
    """Streams go-basic.obo once and returns {go_id: {"name": ..., "def": ...}}
    for exactly the requested go_ids (32MB file -- streamed, not loaded whole
    into a dict for every term, since a typical run only needs a few dozen)."""
    wanted = set(go_ids)
    found: dict[str, dict[str, str]] = {}
    if not wanted:
        return found

    current_id = None
    current_name = None
    current_def = None
    in_term_block = False

    with open(obo_path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "[Term]":
                in_term_block = True
                current_id = current_name = current_def = None
                continue
            if line.startswith("[") and line != "[Term]":
                in_term_block = False
                continue
            if not in_term_block:
                continue
            if line.startswith("id: "):
                current_id = line[len("id: "):].strip()
            elif line.startswith("name: "):
                current_name = line[len("name: "):].strip()
            elif line.startswith("def: "):
                # def line format: def: "text" [xref, xref, ...]
                raw = line[len("def: "):].strip()
                if raw.startswith('"'):
                    end = raw.find('"', 1)
                    current_def = raw[1:end] if end != -1 else raw.strip('"')
                else:
                    current_def = raw
            elif line == "" and current_id:
                # blank line ends the term block
                if current_id in wanted:
                    found[current_id] = {
                        "name": current_name or "",
                        "def": current_def or "",
                    }
                    if len(found) == len(wanted):
                        break
                in_term_block = False

    # catch a final term block with no trailing blank line
    if current_id and current_id in wanted and current_id not in found:
        found[current_id] = {"name": current_name or "", "def": current_def or ""}

    return found


# ---------------------------------------------------------------------------
# Prompt assembly
# ---------------------------------------------------------------------------

SYSTEM_PROMPT = (
    "You are a molecular cell biology assistant explaining where a human "
    "protein is located within the cell, using ONLY the structured evidence "
    "provided in the user message: the protein's rendered subcellular-location "
    "tree (built from its Gene Ontology Cellular Component annotations, "
    "bucketed into a 3-branch taxonomy: CAS = cellular anatomical structure, "
    "PCC = protein-containing complex, VC = virion component), the exact GO "
    "definition text for each contributing term, and the definitions of the "
    
    "taxonomy buckets themselves. Do not introduce facts, mechanisms, or "
    "locations that are not supported by this evidence. Write a concise, "
    "telegraphic explanation (roughly 120-170 words) covering: (1) the "
    "protein's dominant location(s) by term count, (2) what the CAS vs PCC "
    "split (if both present) tells us -- CAS reflects where the protein "
    "itself is physically found, PCC reflects complexes it participates in, "
    "which may be assembled/found elsewhere, (3) any notable minority "
    "locations and what they might indicate biologically. Use plain "
    "language suitable for a researcher who is not a GO/ontology specialist. "
    "Prefer short declarative sentences, minimal definitional padding, and no "
    "repetition of the same conclusion in different words. This output is "

    
     "displayed in a plain terminal, not a Markdown renderer, "
    "so write in plain prose only: no '#'/'##' headers, no '**bold**' or "
    "'*italic*' markup, no bullet/numbered lists, no backticks. Use ordinary "
    "sentences and paragraph breaks (a blank line between paragraphs) to "
    "organize the answer instead."
)


 




def _collect_go_ids_in_tree_order(annotations) -> list[str]:
    """Preserves the order GO ids appear in the protein's own annotation
    list (== UniProt's own ordering), for readability in the prompt."""
    return [a.go_id for a in annotations]


def _load_display_to_key_maps(csv_path: str | Path = BUCKET_ASSIGNMENT_PATH):
    """The rendered tree stores level4/level5 as their human display names
    (level4_bucket / level5_bucket columns), but bucket_definitions.json is
    indexed by the machine keys (level4_key / level5_key columns), which
    sometimes differ (e.g. display "Mitochondrion/plastid" -> key
    "Mitochondrion_Plastid"). Build the display->key bridge once from the
    same assignment table Layer 2 already uses."""
    import csv as csv_mod

    level4_key_of: dict[tuple[str, str], str] = {}
    level5_key_of: dict[tuple[str, str, str], str] = {}
    with open(csv_path, newline="", encoding="utf-8") as f:
        for row in csv_mod.DictReader(f):
            branch = row.get("native_branch", "").strip()
            l4_disp = row.get("level4_bucket", "").strip()
            l4_key = row.get("level4_key", "").strip()
            l5_disp = row.get("level5_bucket", "").strip()
            l5_key = row.get("level5_key", "").strip()
            if branch and l4_disp and l4_key:
                level4_key_of[(branch, l4_disp)] = l4_key
            if branch and l4_key and l5_disp and l5_key:
                level5_key_of[(branch, l4_key, l5_disp)] = l5_key
    return level4_key_of, level5_key_of


def _bucket_lookup_keys_in_tree(tree: dict, csv_path: str | Path = BUCKET_ASSIGNMENT_PATH):
    """Returns the set of composite lookup keys actually present in this
    protein's tree, in the exact string form bucket_definitions.json uses:
    branch codes as-is, "BRANCH::level4_key" for level4, and
    "BRANCH::level4_key::level5_key" for level5. Only definitions relevant
    to this protein are pulled -- not all 3 branches / 22 level4 / 108
    level5 definitions."""
    level4_key_of, level5_key_of = _load_display_to_key_maps(csv_path)

    branch_keys = set()
    level4_keys = set()
    level5_keys = set()
    for branch, l4_map in tree.items():
        branch_keys.add(branch)
        for level4_disp, val in l4_map.items():
            l4_key = level4_key_of.get((branch, level4_disp))
            if l4_key:
                level4_keys.add(f"{branch}::{l4_key}")
            if isinstance(val, dict) and l4_key:
                for level5_disp in val:
                    l5_key = level5_key_of.get((branch, l4_key, level5_disp))
                    if l5_key:
                        level5_keys.add(f"{branch}::{l4_key}::{l5_key}")
    return branch_keys, level4_keys, level5_keys


def build_prompt(protein_label: str, layer2_result, bucket_defs_path: str | Path = BUCKET_DEFS_PATH) -> tuple[str, str]:
    """Returns (system_prompt, user_prompt) ready to send to the LLM.

    layer2_result: a ProteinGOResult from layer2_tree_builder.GOCCIndex.build_tree().
    """
    tree = layer2_result.tree
    annotations = layer2_result.annotations
    unmapped = layer2_result.unmapped_go_ids

    go_ids_needed = {a.go_id for a in annotations if a.go_id not in unmapped}
    go_defs = load_go_definitions(go_ids_needed)

    with open(bucket_defs_path, encoding="utf-8") as f:
        bucket_defs = json.load(f)

    branch_keys, level4_keys, level5_keys = _bucket_lookup_keys_in_tree(tree)

    branch_lines = []
    for branch in sorted(branch_keys):
        entry = bucket_defs.get("branches", {}).get(branch)
        if entry:
            branch_lines.append(f"- {branch} ({entry.get('full_name', '')}): {entry.get('definition', '')}")

    level4_lines = []
    for key in sorted(level4_keys):
        entry = bucket_defs.get("level4", {}).get(key)
        if entry:
            branch = key.split("::", 1)[0]
            level4_lines.append(
                f"- [{branch}] {entry.get('display_name', key)}: {entry.get('definition', '')}"
            )

    level5_lines = []
    for key in sorted(level5_keys):
        entry = bucket_defs.get("level5", {}).get(key)
        if entry:
            branch, l4_key, l5_key = key.split("::", 2)
            level5_lines.append(
                f"- [{branch}/{l4_key}] {l5_key}: {entry.get('definition', '')} "
                f"(examples: {entry.get('examples', '')})"
            )

    go_term_lines = []
    for go_id in _collect_go_ids_in_tree_order(annotations):
        if go_id in unmapped:
            continue
        info = go_defs.get(go_id, {})
        go_term_lines.append(f"- {go_id} \"{info.get('name', '')}\": {info.get('def', '(no definition found)')}")

    unmapped_note = ""
    if unmapped:
        unmapped_note = (
            f"\nNote: {len(unmapped)} GO CC annotation(s) for this protein are not "
            f"currently classified in the location taxonomy and were excluded from "
            f"the tree below: {', '.join(unmapped)}.\n"
        )

    user_prompt = (
        f"PROTEIN: {protein_label}\n"
        f"TOTAL GO CC TERMS IN TREE: {layer2_result.total_count}\n"
        f"{unmapped_note}\n"
        f"RENDERED LOCATION TREE (branch -> level4 bucket -> level5 sub-bucket -> term count):\n"
        f"{json.dumps(tree, indent=2)}\n\n"
        f"GO TERM DEFINITIONS (each term contributing to the tree above):\n"
        + "\n".join(go_term_lines) + "\n\n"
        f"TAXONOMY BRANCH DEFINITIONS:\n" + "\n".join(branch_lines) + "\n\n"
        f"LEVEL-4 BUCKET DEFINITIONS:\n" + "\n".join(level4_lines) + "\n\n"
        f"LEVEL-5 SUB-BUCKET DEFINITIONS:\n" + "\n".join(level5_lines) + "\n\n"
        "Write the explanation now."
    )

    return SYSTEM_PROMPT, user_prompt


# ---------------------------------------------------------------------------
# Swappable LLM call
# ---------------------------------------------------------------------------

def _resolve_api_key() -> str:
    key = os.environ.get("ANTHROPIC_API_KEY")
    if key:
        return key.strip()
    if KEY_FILE_PATH.exists():
        return KEY_FILE_PATH.read_text().strip()
    raise RuntimeError(
        "No Anthropic API key found. Set the ANTHROPIC_API_KEY environment "
        f"variable, or create {KEY_FILE_PATH} containing the key on its own line."
    )


def _strip_markdown(text: str) -> str:
    """Safety net for terminal output: the system prompt already asks for
    plain prose, but strip common Markdown markup anyway in case the model
    slips a heading or bold/italic marker in regardless."""
    text = re.sub(r"(?m)^\s{0,3}#{1,6}\s*", "", text)  # leading #/##/### headers
    text = re.sub(r"\*\*(.+?)\*\*", r"\1", text)  # **bold**
    text = re.sub(r"(?<!\*)\*(?!\s)(.+?)(?<!\s)\*(?!\*)", r"\1", text)  # *italic*
    text = re.sub(r"(?m)^\s{0,3}[-*]\s+", "", text)  # leading bullet markers
    text = text.replace("`", "")
    return text


def call_llm(
    system_prompt: str,
    user_prompt: str,
    model: str = DEFAULT_MODEL,
    max_tokens: int = 3000,
    temperature: float | None = None,
) -> str:
    """Calls the Anthropic API. Swap providers by replacing this function's
    body -- build_prompt() above is provider-agnostic (plain system/user
    strings), so nothing else in this module needs to change.

    temperature defaults to None (omitted from the request) because current
    reasoning models (e.g. claude-opus-5) reject a fixed temperature outright
    (400: "`temperature` is deprecated for this model"). Pass an explicit
    value only if you swap in a non-reasoning model that still accepts it.
    """
    import anthropic

    client = anthropic.Anthropic(api_key=_resolve_api_key())
    kwargs: dict = dict(
        model=model,
        max_tokens=max_tokens,
        system=system_prompt,
        messages=[{"role": "user", "content": user_prompt}],
    )
    if temperature is not None:
        kwargs["temperature"] = temperature
    resp = client.messages.create(**kwargs)

    # Reasoning models (e.g. claude-opus-5) prepend a ThinkingBlock to
    # resp.content before the actual text block, so content[0] is not
    # reliably the answer. Collect every block that actually has text
    # (type == "text") instead of assuming position.
    text_parts = [
        block.text for block in resp.content if getattr(block, "type", None) == "text"
    ]
    if not text_parts:
        block_types = [getattr(b, "type", type(b).__name__) for b in resp.content]
        raise RuntimeError(f"No text block in Anthropic response (block types: {block_types})")
    return _strip_markdown("\n".join(text_parts).strip())


def explain_protein_location(protein_label: str, layer2_result, model: str = DEFAULT_MODEL) -> str:
    """End-to-end Layer 4: build the grounded prompt and call the LLM."""
    system_prompt, user_prompt = build_prompt(protein_label, layer2_result)
    return call_llm(system_prompt, user_prompt, model=model)


if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(PIPELINE_DIR))
    from layer2_tree_builder import GOCCIndex

    protein_label = sys.argv[1] if len(sys.argv) > 1 else "GRIN1 (Q05586)"
    accession = sys.argv[2] if len(sys.argv) > 2 else "Q05586"
    model = sys.argv[3] if len(sys.argv) > 3 else DEFAULT_MODEL

    idx = GOCCIndex()
    result = idx.build_tree(accession)
    system_prompt, user_prompt = build_prompt(protein_label, result)
    print("=" * 20, "SYSTEM PROMPT", "=" * 20)
    print(system_prompt)
    print("=" * 20, "USER PROMPT", "=" * 20)
    print(user_prompt)
    print("=" * 20, "END OF PROMPT (length: %d chars)" % (len(system_prompt) + len(user_prompt)), "=" * 20)
