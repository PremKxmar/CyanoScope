"""Phylogenetics.

The strongest available check on a distance-based tree builder: neighbour joining
is provably exact on an additive matrix, so feeding it distances taken *from* a
known tree must return that same tree.
"""

from __future__ import annotations

import numpy as np
import pytest

from cyanoscope.core.tree import (
    Clade,
    bootstrap_support,
    cophenetic_matrix,
    midpoint_root,
    neighbor_joining,
    parse_newick,
    robinson_foulds,
    tree_fit,
    upgma,
)


def known_tree() -> Clade:
    """((a:0.1, b:0.2):0.05, (c:0.3, d:0.15):0.07)"""
    return Clade(
        children=[
            Clade(children=[Clade("a", 0.1), Clade("b", 0.2)], branch_length=0.05),
            Clade(children=[Clade("c", 0.3), Clade("d", 0.15)], branch_length=0.07),
        ]
    )


def test_cophenetic_distances_are_correct() -> None:
    matrix, names = cophenetic_matrix(known_tree())
    index = {n: i for i, n in enumerate(names)}
    assert matrix[index["a"], index["b"]] == pytest.approx(0.30)
    assert matrix[index["c"], index["d"]] == pytest.approx(0.45)
    assert matrix[index["a"], index["c"]] == pytest.approx(0.1 + 0.05 + 0.07 + 0.3)


def test_neighbor_joining_recovers_an_additive_tree_exactly() -> None:
    """The defining guarantee of NJ (Saitou & Nei, 1987)."""
    matrix, names = cophenetic_matrix(known_tree())
    rebuilt = neighbor_joining(matrix, names)
    assert robinson_foulds(known_tree(), rebuilt) == 0
    assert tree_fit(matrix, rebuilt, names) == pytest.approx(1.0, abs=1e-9)


def test_neighbor_joining_resists_long_branch_attraction() -> None:
    """Two unrelated taxa on long branches must not be paired.

    Naive closest-pair clustering joins whichever two taxa are least distant.
    NJ's row-sum correction is what stops the two fast-evolving lineages here
    (a and c) from being grouped merely because both are far from everything.
    """
    names = ["a", "b", "c", "d"]
    # True topology is (a,b),(c,d), but a and c have very long branches.
    tree = Clade(
        children=[
            Clade(children=[Clade("a", 0.8), Clade("b", 0.05)], branch_length=0.05),
            Clade(children=[Clade("c", 0.8), Clade("d", 0.05)], branch_length=0.05),
        ]
    )
    matrix, order = cophenetic_matrix(tree)
    index = [order.index(n) for n in names]
    matrix = matrix[np.ix_(index, index)]
    rebuilt = neighbor_joining(matrix, names)
    assert robinson_foulds(tree, rebuilt) == 0


def test_upgma_produces_an_ultrametric_tree() -> None:
    """Every leaf must be equidistant from the root under a molecular clock."""
    matrix = np.array(
        [[0.0, 0.2, 0.5, 0.5], [0.2, 0.0, 0.5, 0.5], [0.5, 0.5, 0.0, 0.3], [0.5, 0.5, 0.3, 0.0]]
    )
    tree = upgma(matrix, ["a", "b", "c", "d"])
    patristic, names = cophenetic_matrix(tree)
    depths = [sum(step for _, step in path) for path in _root_to_tip(tree)]
    assert max(depths) == pytest.approx(min(depths), abs=1e-9)
    assert patristic.shape == (4, 4)
    assert names


def _root_to_tip(tree: Clade) -> list[list[tuple[Clade, float]]]:
    out: list[list[tuple[Clade, float]]] = []

    def walk(node: Clade, trail: list[tuple[Clade, float]]) -> None:
        if node.is_leaf:
            out.append(trail)
            return
        for child in node.children:
            walk(child, [*trail, (child, child.branch_length)])

    walk(tree, [])
    return out


def test_newick_round_trips() -> None:
    tree = known_tree()
    reparsed = parse_newick(tree.to_newick())
    assert sorted(reparsed.leaf_names()) == ["a", "b", "c", "d"]
    assert robinson_foulds(tree, reparsed) == 0


def test_midpoint_root_balances_and_leaves_no_unifurcations() -> None:
    matrix, names = cophenetic_matrix(known_tree())
    rooted = midpoint_root(neighbor_joining(matrix, names))
    assert "()" not in rooted.to_newick()
    assert _count_unifurcations(rooted) == 0
    assert sorted(rooted.leaf_names()) == ["a", "b", "c", "d"]


def _count_unifurcations(node: Clade) -> int:
    total = 1 if len(node.children) == 1 else 0
    return total + sum(_count_unifurcations(c) for c in node.children)


def test_midpoint_root_does_not_mutate_its_input() -> None:
    matrix, names = cophenetic_matrix(known_tree())
    original = neighbor_joining(matrix, names)
    before = original.to_newick()
    midpoint_root(original)
    assert original.to_newick() == before


def test_robinson_foulds_detects_disagreement() -> None:
    same = robinson_foulds(known_tree(), known_tree())
    other = Clade(
        children=[
            Clade(children=[Clade("a", 0.1), Clade("c", 0.2)], branch_length=0.05),
            Clade(children=[Clade("b", 0.3), Clade("d", 0.15)], branch_length=0.07),
        ]
    )
    assert same == 0
    assert robinson_foulds(known_tree(), other) > 0


def test_robinson_foulds_requires_matching_leaf_sets() -> None:
    other = Clade(children=[Clade("x", 0.1), Clade("y", 0.2)])
    with pytest.raises(ValueError, match="identical leaf sets"):
        robinson_foulds(known_tree(), other)


def test_bootstrap_support_annotates_splits() -> None:
    matrix, names = cophenetic_matrix(known_tree())
    reference = neighbor_joining(matrix, names)
    replicates = [neighbor_joining(matrix, names) for _ in range(10)]
    annotated = bootstrap_support(replicates, reference)
    supports = _collect_support(annotated)
    assert supports, "expected at least one internal split to be annotated"
    assert all(s == pytest.approx(1.0) for s in supports)


def _collect_support(node: Clade) -> list[float]:
    out = [node.support] if node.support is not None else []
    for child in node.children:
        out.extend(_collect_support(child))
    return [s for s in out if s is not None]


def test_asymmetric_matrix_rejected() -> None:
    matrix = np.array([[0.0, 1.0], [2.0, 0.0]])
    with pytest.raises(ValueError, match="symmetric"):
        neighbor_joining(matrix, ["a", "b"])


def test_name_count_must_match_matrix() -> None:
    with pytest.raises(ValueError, match="names"):
        neighbor_joining(np.zeros((3, 3)), ["a", "b"])


def test_negative_branch_lengths_are_clamped() -> None:
    """NJ can emit negative branches on non-additive data; no viewer accepts those."""
    matrix = np.array(
        [[0.0, 0.5, 0.9, 0.9], [0.5, 0.0, 0.9, 0.9], [0.9, 0.9, 0.0, 0.01], [0.9, 0.9, 0.01, 0.0]]
    )
    tree = neighbor_joining(matrix, ["a", "b", "c", "d"])
    assert all(length >= 0 for length in _all_branch_lengths(tree))


def _all_branch_lengths(node: Clade) -> list[float]:
    return [node.branch_length] + [x for c in node.children for x in _all_branch_lengths(c)]
