"""2D molecular graph isomorphism tests and exact |V|! permutation oracle."""

import itertools
import random

from hypothesis import given
from hypothesis import strategies as st

from smiles_grammar.grammar import parse_smiles
from smiles_grammar.isomorphism import _atom_label, _bond_label, graphs_isomorphic_by_map
from smiles_grammar.linearize import serialize_dfs
from smiles_grammar.types import Atom, Bond, MolecularGraph
from strategies import coupled_labeled_graph_pairs, small_labeled_molecular_graphs


def _exact_multigraph_iso(g1: MolecularGraph, g2: MolecularGraph) -> bool:
    """Brute-force O(|V|!) labeled multigraph isomorphism oracle for small graphs."""
    if len(g1.atoms) != len(g2.atoms) or len(g1.bonds) != len(g2.bonds):
        return False
    a1 = {a.id: _atom_label(a) for a in g1.atoms}
    a2 = {a.id: _atom_label(a) for a in g2.atoms}
    ids1 = [a.id for a in g1.atoms]
    ids2 = [a.id for a in g2.atoms]

    def edge_multiset(g: MolecularGraph) -> dict[tuple[int, int], tuple[tuple[int, bool], ...]]:
        arom_nodes = {a.id for a in g.atoms if a.aromatic}
        arom_edges = [
            (min(b.u, b.v), max(b.u, b.v))
            for b in g.bonds
            if b.canonical_order is None and b.u in arom_nodes and b.v in arom_nodes and b.u != b.v
        ]

        def count_comps(excluded_idx: int) -> int:
            adj: dict[int, list[int]] = {v: [] for v in arom_nodes}
            for idx, (u, v) in enumerate(arom_edges):
                if idx == excluded_idx:
                    continue
                adj[u].append(v)
                adj[v].append(u)
            seen: set[int] = set()
            comps = 0
            for root in arom_nodes:
                if root in seen:
                    continue
                comps += 1
                stack = [root]
                seen.add(root)
                while stack:
                    cur = stack.pop()
                    for nxt in adj[cur]:
                        if nxt not in seen:
                            seen.add(nxt)
                            stack.append(nxt)
            return comps

        base = count_comps(-1) if arom_nodes else 0
        bridges = {ek for idx, ek in enumerate(arom_edges) if count_comps(idx) > base}

        buckets: dict[tuple[int, int], list[tuple[int, bool]]] = {}
        for b in g.bonds:
            ek = (min(b.u, b.v), max(b.u, b.v))
            demoted = b.symbol is None and b.aromatic and ek in bridges
            buckets.setdefault(ek, []).append(_bond_label(b, demoted=demoted))
        return {ek: tuple(sorted(bl)) for ek, bl in buckets.items()}

    e1 = edge_multiset(g1)
    e2 = edge_multiset(g2)
    for perm in itertools.permutations(ids2):
        mapping = dict(zip(ids1, perm, strict=True))
        if any(a1[u] != a2[mapping[u]] for u in ids1):
            continue
        remapped = {
            (min(mapping[u], mapping[v]), max(mapping[u], mapping[v])): bl
            for (u, v), bl in e1.items()
        }
        if remapped == e2:
            return True
    return False


class TestIsomorphismCore:
    def test_rejects_non_isomorphic_isomers_and_handles_ids(self) -> None:
        non_iso = [
            ("CC(C)CCC", "CCC(C)CC"),
            ("O=C(C)CN", "O=C(N)CC"),
            ("C1CCCCC1.C1CCCCC1", "C1CCCCCCCCCCC1"),
            ("[13C]CO", "C[13C]O"),
            ("[C:1]O", "C[O:1]"),
        ]
        for s1, s2 in non_iso:
            g1, g2 = parse_smiles(s1).graph, parse_smiles(s2).graph
            assert g1 is not None
            assert g2 is not None
            assert not graphs_isomorphic_by_map(g1, g2), f"False positive: {s1} vs {s2}"

        g_a = MolecularGraph(
            atoms=[Atom(id=20, symbol="O", raw="O"), Atom(id=10, symbol="C", raw="C")],
            bonds=[Bond(u=10, v=20)],
        )
        g_b = parse_smiles("CO").graph
        assert g_b is not None
        assert graphs_isomorphic_by_map(g_a, g_b)

    def test_large_graphs_multicomp_and_atom_class_zero(self) -> None:
        g1 = parse_smiles("CC(C)" + "C" * 62).graph
        g2 = parse_smiles("CCC(C)" + "C" * 61).graph
        assert g1 is not None
        assert g2 is not None
        assert not graphs_isomorphic_by_map(g1, g2)

        m1 = parse_smiles("C1CCC1." * 9 + "C1CCCCCCCCCCC1").graph
        m2 = parse_smiles("C1CCC1." * 8 + "C1CCCCCCC1.C1CCCCCCC1").graph
        assert m1 is not None
        assert m2 is not None
        assert not graphs_isomorphic_by_map(m1, m2)

        c0 = parse_smiles("[CH4:0]").graph
        cn = parse_smiles("[CH4]").graph
        assert c0 is not None
        assert cn is not None
        assert graphs_isomorphic_by_map(c0, cn)

    def test_regular_14_atom_cubic_cages_fast_and_exact(self) -> None:
        atoms1 = [Atom(id=i, symbol="C", raw="C") for i in range(14)]
        edges1 = {(min(i, (i + 1) % 14), max(i, (i + 1) % 14)) for i in range(14)}
        for k in range(7):
            u, v = 2 * k, (2 * k + 5) % 14
            edges1.add((min(u, v), max(u, v)))
        g1 = MolecularGraph(atoms=atoms1, bonds=[Bond(u=u, v=v) for u, v in sorted(edges1)])
        s2 = "C12C3C4C5C6C7C1C1C4C7C3C6C2C51"
        p2 = parse_smiles(s2)
        assert p2.all_ok
        assert p2.graph is not None
        g2 = p2.graph
        assert not graphs_isomorphic_by_map(g1, g2)
        for g in (g1, g2):
            mc = serialize_dfs(g, strategy="min_cutwidth")
            p_mc = parse_smiles(mc)
            assert p_mc.all_ok
            assert p_mc.graph is not None
            assert graphs_isomorphic_by_map(g, p_mc.graph)

    def test_60_atom_cubic_cages_isomorphism_fast_and_exact(self) -> None:
        s1 = (
            "C12C3C4C5C6C7C8C9C%10C%11C%12C%13C%14C%15C%16C%17C%18C%19C%20C%21C%22C%23C%24C%25"
            "C%26C%27C%28C%29C%30C1C1C8C%15C%22C%29C6C%13C%20C%27C4C%11C%18C%25C2C9C%16C%23C%30"
            "C7C%14C%21C%28C5C%12C%19C%26C3C%10C%17C%241"
        )
        s2 = (
            "C12C3C4C5C6C7C8C9C%10C%11C%12C%13C%14C%15C%16C%17C%18C%19C%20C%21C%22C%23C%24C%25"
            "C%26C%27C%28C%29C%30C1C1C%12C%23C4C%15C%26C7C%18C%29C%10C%21C2C%13C%24C5C%16C%27"
            "C8C%19C%30C%11C%22C3C%14C%25C6C%17C%28C9C%201"
        )
        p1, p2 = parse_smiles(s1), parse_smiles(s2)
        assert p1.all_ok
        assert p2.all_ok
        assert p1.graph is not None
        assert p2.graph is not None
        assert not graphs_isomorphic_by_map(p1.graph, p2.graph)
        for g in (p1.graph, p2.graph):
            mc = serialize_dfs(g, strategy="min_cutwidth")
            p_mc = parse_smiles(mc)
            assert p_mc.all_ok
            assert p_mc.graph is not None
            assert graphs_isomorphic_by_map(g, p_mc.graph)

    def test_programmatic_bracket_atom_isomorphism_roundtrip(self) -> None:
        for atom in (
            Atom(id=0, symbol="Na", charge=1, bracket=True),
            Atom(id=0, symbol="C", charge=-1, bracket=True),
            Atom(id=0, symbol="Fe"),
        ):
            g = MolecularGraph(atoms=[atom], bonds=[])
            out = serialize_dfs(g)
            p = parse_smiles(out)
            assert p.all_ok, f"{out}: {p.errors}"
            assert p.graph is not None, f"{out}: missing graph"
            assert graphs_isomorphic_by_map(g, p.graph), f"Lost isomorphism on {out}"

    def test_large_1050_atom_iterative_isomorphism_and_parse(self) -> None:
        p_chain = parse_smiles("c" * 1050)
        assert p_chain.syntax_ok
        assert not p_chain.kekulizable_ok
        p_ring = parse_smiles("c1" + "c" * 1049 + "1")
        assert p_ring.all_ok
        p_alk = parse_smiles("O" + "C" * 1049)
        assert p_alk.all_ok
        assert p_alk.graph is not None
        out = serialize_dfs(p_alk.graph, strategy="min_cutwidth")
        p_out = parse_smiles(out)
        assert p_out.all_ok
        assert p_out.graph is not None
        assert graphs_isomorphic_by_map(p_alk.graph, p_out.graph)

    def test_un_demoted_implicit_aromatic_bridge_matches_single_bond(self) -> None:
        g_arom_bridge = MolecularGraph(
            atoms=[Atom(id=0, symbol="c", aromatic=True), Atom(id=1, symbol="c", aromatic=True)],
            bonds=[Bond(u=0, v=1, symbol=None, aromatic=True)],
        )
        g_single = MolecularGraph(
            atoms=[Atom(id=0, symbol="c", aromatic=True), Atom(id=1, symbol="c", aromatic=True)],
            bonds=[Bond(u=0, v=1, symbol=None, aromatic=False)],
        )
        g_explicit_colon = MolecularGraph(
            atoms=[Atom(id=0, symbol="c", aromatic=True), Atom(id=1, symbol="c", aromatic=True)],
            bonds=[Bond(u=0, v=1, symbol=":", aromatic=True)],
        )
        assert graphs_isomorphic_by_map(g_arom_bridge, g_single) is True
        assert _exact_multigraph_iso(g_arom_bridge, g_single) is True
        assert graphs_isomorphic_by_map(g_explicit_colon, g_single) is False
        assert _exact_multigraph_iso(g_explicit_colon, g_single) is False


class TestIsomorphismOracles:
    @given(
        g=small_labeled_molecular_graphs(min_v=1, max_v=5, max_e=8),
        seed=st.integers(min_value=0, max_value=10_000),
    )
    def test_relabeled_permutation_is_always_isomorphic(self, g: MolecularGraph, seed: int) -> None:
        rng = random.Random(seed)
        ids = [a.id for a in g.atoms]
        shuffled = [i + 100 for i in ids]
        rng.shuffle(shuffled)
        mapping = dict(zip(ids, shuffled, strict=True))
        atoms2 = [
            Atom(
                id=mapping[a.id],
                symbol=a.symbol,
                aromatic=a.aromatic,
                charge=a.charge,
                explicit_h=a.explicit_h,
                isotope=a.isotope,
                atom_class=a.atom_class,
            )
            for a in g.atoms
        ]
        rng.shuffle(atoms2)
        bonds2 = [
            Bond(u=mapping[b.u], v=mapping[b.v], symbol=b.symbol, aromatic=b.aromatic)
            for b in g.bonds
        ]
        rng.shuffle(bonds2)
        g2 = MolecularGraph(atoms=atoms2, bonds=bonds2)
        assert graphs_isomorphic_by_map(g, g2)

    @given(
        g1=small_labeled_molecular_graphs(min_v=1, max_v=5, max_e=7),
        g2=small_labeled_molecular_graphs(min_v=1, max_v=5, max_e=7),
    )
    def test_matches_exact_permutation_oracle(self, g1: MolecularGraph, g2: MolecularGraph) -> None:
        assert graphs_isomorphic_by_map(g1, g2) is _exact_multigraph_iso(g1, g2)

    @given(pair=coupled_labeled_graph_pairs())
    def test_coupled_near_isomorphic_pairs_match_exact_permutation_oracle(
        self, pair: tuple[MolecularGraph, MolecularGraph]
    ) -> None:
        g1, g2 = pair
        assert graphs_isomorphic_by_map(g1, g2) is _exact_multigraph_iso(g1, g2)
