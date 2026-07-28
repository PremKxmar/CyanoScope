"""Distance-based phylogeny: neighbour joining, UPGMA and Newick output.

Neighbour joining is the default. UPGMA is offered too, but it assumes a molecular
clock -- equal substitution rates on every lineage -- which is badly violated in
this dataset: *Prochlorococcus* has undergone dramatic genome reduction and evolves
far faster than *Nostoc*. UPGMA will confidently place fast-evolving lineages too
close to the root. NJ makes no clock assumption and is the right default here.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import numpy.typing as npt


@dataclass(slots=True, eq=False)
class Clade:
    """A node in a phylogenetic tree. Leaves have a ``name`` and no children.

    ``eq=False`` so nodes compare and hash by identity. Two clades with the same
    name and branch length are still different nodes, and the traversal helpers
    key dictionaries on the node objects themselves.
    """

    name: str | None = None
    branch_length: float = 0.0
    children: list[Clade] = field(default_factory=list)
    support: float | None = None
    """Bootstrap support as a fraction, when the tree came from :func:`bootstrap`."""

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> list[Clade]:
        if self.is_leaf:
            return [self]
        return [leaf for child in self.children for leaf in child.leaves()]

    def leaf_names(self) -> list[str]:
        return [leaf.name for leaf in self.leaves() if leaf.name]

    def height(self) -> float:
        """Maximum root-to-tip distance below this node."""
        if self.is_leaf:
            return 0.0
        return max(child.branch_length + child.height() for child in self.children)

    def total_length(self) -> float:
        """Sum of all branch lengths in the subtree."""
        return sum(c.branch_length + c.total_length() for c in self.children)

    def to_newick(self, precision: int = 6) -> str:
        """Serialise to Newick, the format every tree viewer reads.

        >>> Clade(children=[Clade("a", 0.1), Clade("b", 0.2)]).to_newick(1)
        '(a:0.1,b:0.2);'
        """
        return self._newick(precision) + ";"

    def _newick(self, precision: int) -> str:
        if self.is_leaf:
            label = (self.name or "").replace(" ", "_").replace(":", "_").replace(",", "_")
            return f"{label}:{self.branch_length:.{precision}f}"
        inner = ",".join(c._newick(precision) for c in self.children)
        label = f"{self.support:.2f}" if self.support is not None else ""
        return f"({inner}){label}:{self.branch_length:.{precision}f}"

    def to_dict(self) -> dict[str, object]:
        """Nested dict for JSON transport to the web UI."""
        return {
            "name": self.name,
            "branch_length": round(self.branch_length, 6),
            "support": self.support,
            "children": [c.to_dict() for c in self.children],
        }

    def ascii_art(self) -> str:
        """Render the tree as text, for the CLI."""
        lines: list[str] = []
        self._ascii(lines, prefix="", is_last=True, is_root=True)
        return "\n".join(lines)

    def _ascii(self, lines: list[str], prefix: str, is_last: bool, is_root: bool) -> None:
        if is_root:
            lines.append(self.name or "root")
        else:
            connector = "└── " if is_last else "├── "
            label = self.name or ""
            dist = f"  [{self.branch_length:.4f}]" if self.branch_length else ""
            lines.append(f"{prefix}{connector}{label}{dist}")
            prefix += "    " if is_last else "│   "
        for i, child in enumerate(self.children):
            child._ascii(lines, prefix, i == len(self.children) - 1, is_root=False)


def _validate(matrix: npt.NDArray[np.float64], names: list[str]) -> npt.NDArray[np.float64]:
    d = np.asarray(matrix, dtype=np.float64)
    if d.ndim != 2 or d.shape[0] != d.shape[1]:
        raise ValueError(f"distance matrix must be square, got {d.shape}")
    if len(names) != d.shape[0]:
        raise ValueError(f"got {len(names)} names for a {d.shape[0]}x{d.shape[0]} matrix")
    if d.shape[0] < 2:
        raise ValueError("need at least two taxa to build a tree")
    if not np.allclose(d, d.T, atol=1e-8):
        raise ValueError("distance matrix is not symmetric")
    return d.copy()


def neighbor_joining(matrix: npt.NDArray[np.float64], names: list[str]) -> Clade:
    """Build an unrooted tree by neighbour joining (Saitou & Nei, 1987).

    At each step the pair minimising

    .. math:: Q_{ij} = (r-2)d_{ij} - \\sum_k d_{ik} - \\sum_k d_{jk}

    is joined. Subtracting the row sums is the crucial part: it corrects for how
    far each taxon sits from everything else, so a fast-evolving lineage on a long
    branch is not mistakenly paired with another long branch. That failure mode --
    long-branch attraction -- is exactly what naive closest-pair clustering does.

    The tree is returned rooted at the final join for convenience; use
    :func:`midpoint_root` for a more defensible root.
    """
    d = _validate(matrix, names)
    n = d.shape[0]
    nodes: list[Clade | None] = [Clade(name=name) for name in names]
    active = list(range(n))

    while len(active) > 2:
        r = len(active)
        sub = d[np.ix_(active, active)]
        row_sums = sub.sum(axis=1)
        q = (r - 2) * sub - row_sums[:, None] - row_sums[None, :]
        np.fill_diagonal(q, np.inf)
        flat = int(np.argmin(q))
        ai, bi = divmod(flat, r)
        i, j = active[ai], active[bi]

        # Branch lengths from the pair to their new common ancestor.
        delta = (row_sums[ai] - row_sums[bi]) / (r - 2)
        li = 0.5 * d[i, j] + 0.5 * delta
        lj = d[i, j] - li
        # Negative branches are a known NJ artefact when the data violate additivity;
        # clamp to zero rather than emitting a tree no downstream viewer accepts.
        li, lj = max(li, 0.0), max(lj, 0.0)

        node_i, node_j = nodes[i], nodes[j]
        assert node_i is not None and node_j is not None
        node_i.branch_length, node_j.branch_length = li, lj
        parent = Clade(children=[node_i, node_j])

        # Distances from the new node to everything still active.
        new_row = np.zeros(d.shape[0])
        for k in active:
            if k in (i, j):
                continue
            new_row[k] = 0.5 * (d[i, k] + d[j, k] - d[i, j])
        d[i, :] = new_row
        d[:, i] = new_row
        d[i, i] = 0.0
        nodes[i] = parent
        nodes[j] = None
        active.remove(j)

    i, j = active
    node_i, node_j = nodes[i], nodes[j]
    assert node_i is not None and node_j is not None
    node_i.branch_length = max(d[i, j], 0.0)
    node_j.branch_length = 0.0
    return Clade(children=[node_i, node_j])


def upgma(matrix: npt.NDArray[np.float64], names: list[str]) -> Clade:
    """Build a rooted, ultrametric tree by average linkage.

    Assumes a molecular clock. Fine as an MSA guide tree, where only the merge
    order matters; questionable as a published phylogeny for lineages evolving at
    different rates.
    """
    d = _validate(matrix, names)
    clusters: dict[int, Clade] = {i: Clade(name=name) for i, name in enumerate(names)}
    sizes: dict[int, int] = dict.fromkeys(range(len(names)), 1)
    heights: dict[int, float] = dict.fromkeys(range(len(names)), 0.0)
    active = list(range(len(names)))
    next_id = len(names)

    while len(active) > 1:
        sub = d[np.ix_(active, active)]
        np.fill_diagonal(sub, np.inf)
        flat = int(np.argmin(sub))
        ai, bi = divmod(flat, len(active))
        i, j = active[ai], active[bi]
        height = d[i, j] / 2.0

        left, right = clusters[i], clusters[j]
        left.branch_length = max(height - heights[i], 0.0)
        right.branch_length = max(height - heights[j], 0.0)
        parent = Clade(children=[left, right])

        # Average linkage, weighted by cluster size.
        new = np.zeros(d.shape[0])
        for k in active:
            if k in (i, j):
                continue
            new[k] = (d[i, k] * sizes[i] + d[j, k] * sizes[j]) / (sizes[i] + sizes[j])
        d[i, :] = new
        d[:, i] = new
        d[i, i] = 0.0
        clusters[i] = parent
        sizes[i] = sizes[i] + sizes[j]
        heights[i] = height
        active.remove(j)
        next_id += 1

    return clusters[active[0]]


def _adjacency(tree: Clade) -> dict[int, list[tuple[Clade, float]]]:
    """Undirected view of the tree, keyed by ``id()``. NJ trees are really unrooted."""
    adj: dict[int, list[tuple[Clade, float]]] = {}
    nodes: dict[int, Clade] = {}

    def walk(node: Clade) -> None:
        nodes[id(node)] = node
        adj.setdefault(id(node), [])
        for child in node.children:
            adj.setdefault(id(child), [])
            adj[id(node)].append((child, child.branch_length))
            adj[id(child)].append((node, child.branch_length))
            walk(child)

    walk(tree)
    return adj


def _farthest(
    start: Clade, adj: dict[int, list[tuple[Clade, float]]]
) -> tuple[Clade, float, list[tuple[Clade, float]]]:
    """Breadth-first search for the most distant node, returning the path to it."""
    best_node, best_dist, best_path = start, 0.0, []
    stack: list[tuple[Clade, Clade | None, float, list[tuple[Clade, float]]]] = [
        (start, None, 0.0, [])
    ]
    while stack:
        node, parent, dist, path = stack.pop()
        if dist > best_dist:
            best_node, best_dist, best_path = node, dist, path
        for neighbour, length in adj[id(node)]:
            if parent is not None and neighbour is parent:
                continue
            stack.append((neighbour, node, dist + length, [*path, (neighbour, length)]))
    return best_node, best_dist, best_path


def midpoint_root(tree: Clade) -> Clade:
    """Re-root at the midpoint of the longest leaf-to-leaf path.

    Neighbour joining produces an *unrooted* tree; where you place the root is a
    separate decision, and it changes which grouping looks basal. With no outgroup
    available, the midpoint is the standard choice: it sits halfway along the
    tree's diameter, which is the root position that best balances root-to-tip
    distances under an approximate clock.

    Returns a new tree; the input is left untouched.
    """
    import copy

    tree = copy.deepcopy(tree)
    if len(tree.leaves()) < 3:
        return tree

    adj = _adjacency(tree)
    # Double sweep: the farthest node from any start lies on the diameter, and the
    # farthest node from *that* is the other end of it.
    end_a, _, _ = _farthest(tree.leaves()[0], adj)
    _end_b, diameter, path = _farthest(end_a, adj)
    if diameter <= 0:
        return tree

    # Walk the diameter until half its length is behind us; the midpoint lies on
    # the edge we are standing on when that happens.
    target = diameter / 2.0
    travelled = 0.0
    previous = end_a
    for node, length in path:
        if travelled + length >= target:
            to_previous = target - travelled
            to_node = length - to_previous
            root = Clade()
            _hang(previous, node, to_previous, root, adj)
            _hang(node, previous, to_node, root, adj)
            return collapse_unifurcations(root)
        travelled += length
        previous = node
    return tree  # pragma: no cover - unreachable while diameter > 0


def collapse_unifurcations(node: Clade) -> Clade:
    """Splice out internal nodes that have exactly one child.

    Neighbour joining returns an unrooted tree, but it is stored rooted at the
    final join -- an artificial degree-2 node. Re-rooting elsewhere leaves that
    node behind with a single child, which is valid Newick but meaningless, and
    some viewers render it as a spurious extra branch. Merging its branch length
    into its child removes it without changing any distance.
    """
    node.children = [collapse_unifurcations(child) for child in node.children]
    while len(node.children) == 1 and node.name is None:
        only = node.children[0]
        only.branch_length += node.branch_length
        node = only
    return node


def _hang(
    node: Clade,
    exclude: Clade,
    branch_length: float,
    parent: Clade,
    adj: dict[int, list[tuple[Clade, float]]],
) -> None:
    """Rebuild the subtree rooted at ``node``, treating ``exclude`` as its parent."""
    rebuilt = Clade(name=node.name, branch_length=max(branch_length, 0.0), support=node.support)
    parent.children.append(rebuilt)
    for neighbour, length in adj[id(node)]:
        if neighbour is exclude:
            continue
        _hang(neighbour, node, length, rebuilt, adj)


def _leaf_paths(tree: Clade) -> dict[Clade, list[tuple[Clade, float]]]:
    paths: dict[Clade, list[tuple[Clade, float]]] = {}

    def walk(node: Clade, trail: list[tuple[Clade, float]]) -> None:
        if node.is_leaf:
            paths[node] = trail
            return
        for child in node.children:
            # Key each step by the node stepped *to*, not the parent. Keying by the
            # parent makes two siblings appear to share that step, and the shared
            # prefix then swallows the very branches that separate them.
            walk(child, [*trail, (child, child.branch_length)])

    walk(tree, [])
    return paths


def _path_distance(a: list[tuple[Clade, float]], b: list[tuple[Clade, float]]) -> float:
    """Patristic distance: branch lengths from the two paths' divergence point down."""
    shared = 0
    while shared < len(a) and shared < len(b) and a[shared][0] is b[shared][0]:
        shared += 1
    return sum(x[1] for x in a[shared:]) + sum(x[1] for x in b[shared:])


def robinson_foulds(a: Clade, b: Clade) -> int:
    """Robinson-Foulds distance: number of splits present in one tree but not the other.

    The standard way to ask "how much do these two trees disagree?" -- for example
    between a tree from 16S and one from whole-genome composition.
    """
    if set(a.leaf_names()) != set(b.leaf_names()):
        raise ValueError("trees must have identical leaf sets to compare")
    return len(_splits(a) ^ _splits(b))


def _canonical_split(names: set[str], all_leaves: set[str]) -> frozenset[str]:
    """Represent a bipartition by one canonical side.

    A split and its complement describe the same bipartition, so both must map to
    the same key or a tree compared against itself would appear to disagree.
    """
    complement = all_leaves - names
    smaller = min((names, complement), key=lambda side: (len(side), sorted(side)))
    return frozenset(smaller)


def _splits(tree: Clade) -> set[frozenset[str]]:
    all_leaves = set(tree.leaf_names())
    out: set[frozenset[str]] = set()

    def walk(node: Clade) -> None:
        if node.is_leaf:
            return
        for child in node.children:
            names = set(child.leaf_names())
            if 1 < len(names) < len(all_leaves) - 1:
                # Canonicalise so a split and its complement compare equal.
                out.add(_canonical_split(names, all_leaves))
            walk(child)

    walk(tree)
    return out


def bootstrap_support(
    replicate_trees: list[Clade],
    reference: Clade,
) -> Clade:
    """Annotate ``reference`` with the fraction of replicates recovering each split.

    Support below ~70% means the data do not really distinguish that grouping --
    worth showing in the UI so a weakly supported branch is not read as fact.
    """
    if not replicate_trees:
        return reference
    counts: dict[frozenset[str], int] = {}
    for tree in replicate_trees:
        for split in _splits(tree):
            counts[split] = counts.get(split, 0) + 1
    total = len(replicate_trees)
    all_leaves = set(reference.leaf_names())

    def annotate(node: Clade) -> None:
        if node.is_leaf:
            return
        names = set(node.leaf_names())
        # Use exactly the predicate _splits uses. A clade holding all but one leaf
        # describes the same bipartition as that single leaf, which is trivially
        # true in every tree and is therefore never recorded as a split -- looking
        # it up would report 0% support for a branch that is not in question.
        if 1 < len(names) < len(all_leaves) - 1:
            key = _canonical_split(names, all_leaves)
            node.support = counts.get(key, 0) / total
        for child in node.children:
            annotate(child)

    annotate(reference)
    return reference


def parse_newick(text: str) -> Clade:
    """Parse a Newick string. Supports branch lengths and internal labels."""
    text = text.strip().rstrip(";")
    pos = 0

    def parse_node() -> Clade:
        nonlocal pos
        node = Clade()
        if pos < len(text) and text[pos] == "(":
            pos += 1
            while True:
                node.children.append(parse_node())
                if pos < len(text) and text[pos] == ",":
                    pos += 1
                    continue
                break
            if pos < len(text) and text[pos] == ")":
                pos += 1
        start = pos
        while pos < len(text) and text[pos] not in ",():":
            pos += 1
        label = text[start:pos].strip()
        if label:
            if node.children:
                with_support = _maybe_float(label)
                node.support = with_support
                if with_support is None:
                    node.name = label
            else:
                node.name = label
        if pos < len(text) and text[pos] == ":":
            pos += 1
            start = pos
            while pos < len(text) and text[pos] not in ",()":
                pos += 1
            node.branch_length = float(text[start:pos])
        return node

    return parse_node()


def _maybe_float(text: str) -> float | None:
    try:
        return float(text)
    except ValueError:
        return None


def cophenetic_matrix(tree: Clade) -> tuple[npt.NDArray[np.float64], list[str]]:
    """Patristic (along-the-branches) distances between every pair of leaves.

    Comparing this against the input distance matrix shows how much the tree had
    to distort the data to fit -- a direct check on whether a tree is a reasonable
    summary at all.
    """
    paths = _leaf_paths(tree)
    leaves = list(paths)
    names = [leaf.name or "" for leaf in leaves]
    n = len(leaves)
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            out[i, j] = out[j, i] = _path_distance(paths[leaves[i]], paths[leaves[j]])
    return out, names


def tree_fit(observed: npt.NDArray[np.float64], tree: Clade, names: list[str]) -> float:
    """Fraction of variance in the distance matrix explained by the tree (R-squared)."""
    patristic, tree_names = cophenetic_matrix(tree)
    order = [tree_names.index(n) for n in names]
    patristic = patristic[np.ix_(order, order)]
    mask = ~np.eye(len(names), dtype=bool)
    obs, pred = observed[mask], patristic[mask]
    ss_res = float(((obs - pred) ** 2).sum())
    ss_tot = float(((obs - obs.mean()) ** 2).sum())
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else math.nan
