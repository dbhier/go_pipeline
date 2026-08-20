"""
Generalized bracket-tree ("dendrogram-style") drawer for a single protein's
GO Cellular Component annotations, mapped onto the location directory
hierarchy (branch -> level4 bucket -> level5 sub-bucket -> term count).

Why not scipy.cluster.hierarchy.dendrogram: that function requires a
similarity/distance matrix (we have a categorical taxonomy, not a metric)
and only supports strictly binary merges. Our taxonomy branches n-ary at
every level (e.g. CAS splits into 6 level4 groups for some proteins), so a
hand-rolled matplotlib recursive layout is used instead. This module
generalizes the earlier single-protein test (nefl_dendrogram_test.py) to:
  - handle any number of branches (not just CAS) under the root
  - handle variable depth: some leaves stop at level4 (no level5 sub-bucket),
    others go one level deeper to level5 -- both render cleanly by dropping
    a straight connector down to a common leaf row regardless of the leaf's
    actual depth.

Input tree shape (nested dict): every dict value is either
  - another dict (this key is an internal node with children), or
  - an int (this key is a leaf, value = term count)

Only populated nodes should be included -- do not add empty placeholder
branches/buckets.
"""

import textwrap
import matplotlib.pyplot as plt

ROW_HEIGHT = 1.3
LEAF_LABEL_GAP = 0.55   # vertical gap reserved below the deepest label row
LEAF_ROW_PAD = 0.55     # gap between leaf label row and the dot row
WRAP_WIDTH = 14          # characters per line for wrapped leaf labels


def _wrap(text):
    # allow breaking at "/" (e.g. "membrane/organelle") without splitting mid-word
    breakable = text.replace("/", "/ ")
    return "\n".join(textwrap.wrap(breakable, WRAP_WIDTH, break_long_words=False))


def _collect_leaves(node, path):
    """Depth-first walk; returns list of (path_tuple, count)."""
    leaves = []
    if isinstance(node, dict):
        for key, val in node.items():
            leaves.extend(_collect_leaves(val, path + (key,)))
    else:
        leaves.append((path, node))
    return leaves


def _node_depth(node, depth=0):
    """Max depth (in dict levels) beneath this node."""
    if not isinstance(node, dict):
        return depth
    return max(_node_depth(v, depth + 1) for v in node.values())


def draw_protein_tree(
    protein_label,
    total_count,
    tree,
    out_path,
    leaf_spacing=1.55,
    branch_color="#4f7cac",
    pcc_color="#c08a3e",
    dot_color="#b33c30",
):
    """
    protein_label: e.g. "ATP1A1 (P05023)"
    total_count:   total GO CC terms for the header line
    tree:          {branch_name: {level4: {level5: n, ...} or leaf-int, ...}, ...}
    out_path:       PNG path to save
    """
    leaves = _collect_leaves(tree, ())
    n_leaves = len(leaves)
    max_depth = _node_depth(tree)  # depth counted in dict levels below root

    # x-position for each leaf, evenly spaced
    leaf_x = {path: i * leaf_spacing for i, (path, _) in enumerate(leaves)}

    # x-position for every internal node = mean of its descendant leaves' x
    node_x = {}

    def compute_x(node, path):
        if isinstance(node, dict):
            xs = []
            for key, val in node.items():
                xs.append(compute_x(val, path + (key,)))
            x = sum(xs) / len(xs)
            node_x[path] = x
            return x
        else:
            x = leaf_x[path]
            node_x[path] = x
            return x

    root_x = compute_x(tree, ())

    title_text = f"{protein_label} — GO CC location hierarchy (populated buckets only)"
    title_min_width = 0.105 * len(title_text) + 1.0
    fig_width = max(6.0, n_leaves * leaf_spacing * 1.05 + 1.8, title_min_width)
    fig_height = 2.3 + (max_depth + 1) * ROW_HEIGHT + 1.5
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    top_y = max_depth * ROW_HEIGHT + 2.0          # root row
    leaf_label_y = top_y - (max_depth + 1) * ROW_HEIGHT + LEAF_LABEL_GAP
    dot_y = leaf_label_y - LEAF_ROW_PAD - 0.6
    n_label_y = dot_y - 0.28

    def row_y(depth):
        """depth 0 = root, 1 = branch, 2 = level4, 3 = level5, ..."""
        return top_y - depth * ROW_HEIGHT

    # root label
    ax.text(
        root_x, row_y(0) + 0.15,
        f"{protein_label}\n{total_count} GO CC terms",
        ha="center", va="bottom", fontsize=15, fontweight="bold",
    )

    def color_for(path):
        return pcc_color if path and path[0] == "PCC" else branch_color
    def draw(node, path, depth, parent_x, parent_y, label_text):
        x = node_x[path]
        y = row_y(depth)
        col = color_for(path)

        # connector from parent down to this node's row
        ax.plot([parent_x, parent_x, x, x], [parent_y, y + 0.28, y + 0.28, y],
                 color=col, linewidth=1.6, solid_capstyle="round")

        if isinstance(node, dict):
            ax.text(x, y + 0.12, _wrap(label_text), ha="center", va="bottom",
                     fontsize=13, fontweight="bold", linespacing=1.3, color="#1a1a1a")
            for key, val in node.items():
                draw(val, path + (key,), depth + 1, x, y, key)
        else:
            # leaf: label at its natural row, then straight drop to common dot row
            dot_size = 7 + 4 * node

            ax.text(x, y + 0.12, _wrap(label_text), ha="center", va="bottom",
                     fontsize=11.5, linespacing=1.25, color="#1a1a1a")
            ax.plot([x, x], [y, dot_y + 0.12], color=col, linewidth=1.3)
            ax.plot([x], [dot_y], marker="o", markersize=dot_size, color=dot_color, zorder=5)
            ax.text(x, n_label_y, f"n={node}", ha="center", va="top",
                     fontsize=11, color="#444444", fontweight="bold")

    # draw top-level branches (children of the implicit root)
    for key, val in tree.items():
        draw(val, (key,), 1, root_x, row_y(0), key)

    ax.set_xlim(min(leaf_x.values()) - 1.0, max(leaf_x.values()) + 1.0)
    ax.set_ylim(n_label_y - 0.5, row_y(0) + 1.0)
    ax.axis("off")
    ax.set_title(title_text, fontsize=13, pad=14)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    # ATP1A1 / P05023 -- Na+/K+-ATPase alpha-1 subunit, 20 GO CC terms
    # Built by joining UniProt's GO CC list for P05023 against
    # output/location_primary_assignment.csv (only populated buckets kept).
    atp1a1_tree = {
        "CAS": {
            "Boundary": {
                "Plasma membrane polarity/sidedness region": 3,  # apical/basolateral/lateral PM
                "Cilium/photoreceptor membrane": 1,              # photoreceptor inner segment membrane
                "Plasma membrane (generic)": 3,                  # plasma membrane, sarcolemma, T-tubule
            },
            "Cell Projection": {
                "Axon": 1,
                "Protist flagellar apparatus": 1,                # sperm flagellum
            },
            "Intracellular": {
                "Endoplasmic reticulum": 1,
                "Golgi apparatus": 1,
                "Intracellular vesicle": 1,                      # melanosome
            },
            "Extracellular": {
                "Extracellular vesicle": 2,                      # exosome + extracellular vesicle
            },
            "Unresolved": {
                "Generic membrane/organelle term": 3,            # membrane, membrane raft, organelle membrane
            },
            "Cell Junction": {
                "Synapse": 1,                                    # postsynaptic density
            },
        },
        "PCC": {
            "(unclassified complex)": 1,                         # protein-containing complex -- no bucket
            "Plasma membrane": 1,                                # Na+/K+-ATPase complex itself
        },
    }
    draw_protein_tree(
        "ATP1A1 (P05023)", 20, atp1a1_tree,
        "atp1a1_dendrogram.png",
    )
