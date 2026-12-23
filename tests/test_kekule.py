"""Aromatic bridge demotion, Kekulé solver, and exact small-graph oracle tests."""

import pytest
from hypothesis import given
from hypothesis import strategies as st

from smiles_grammar.grammar import parse_smiles
from smiles_grammar.isomorphism import graphs_isomorphic_by_map
from smiles_grammar.kekule import (
    _has_perfect_matching,
    _KekuleSolver,
    aromatic_bridges,
    check_kekulizable,
    component_kekulizable,
)
from smiles_grammar.linearize import serialize_dfs
from smiles_grammar.types import Atom, Bond, MolecularGraph
from strategies import small_multigraphs


def _exact_bridges_by_deletion(
    nodes: list[int], edges: list[tuple[int, int]]
) -> set[tuple[int, int]]:
    """Brute-force bridge oracle counting connected components after deleting each edge."""

    def count_components(excluded_idx: int) -> int:
        adj: dict[int, list[int]] = {v: [] for v in nodes}
        for i, (u, v) in enumerate(edges):
            if i == excluded_idx or u == v:
                continue
            adj[u].append(v)
            adj[v].append(u)
        seen: set[int] = set()
        comps = 0
        for root in nodes:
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

    base = count_components(-1)
    bridges: set[tuple[int, int]] = set()
    for i, (u, v) in enumerate(edges):
        if u != v and count_components(i) > base:
            bridges.add((u, v))
    return bridges


def _exact_kekule_bitmask(
    nodes: list[int],
    simple_edges: list[tuple[int, int]],
    allowed: dict[int, set[int]],
) -> bool:
    """Exact O(2^|E|) subset oracle checking whether any double-bond assignment matches allowed."""
    deg = dict.fromkeys(nodes, 0)
    n_e = len(simple_edges)
    for mask in range(1 << n_e):
        for v in nodes:
            deg[v] = 0
        for i, (u, v) in enumerate(simple_edges):
            if mask & (1 << i):
                deg[u] += 1
                deg[v] += 1
        if all(deg[v] in allowed[v] for v in nodes):
            return True
    return False


class TestAromaticityAndKekule:
    @pytest.mark.parametrize(
        "smi",
        [
            "c1ccccc1",
            "c1ccc2ccccc2c1",
            "[nH]1cccc1",
            "n1ccccc1",
            "O=c1cccc[nH]1",
            "c1ccccc1c2ccccc2",
            "c1ccc1",
            "c1ccccccc1",
            "C1c2ccccc2c3ccccc13",
            "Cc1b[n+](C)cc(C)c1",
            "b1ccccc1",
            "[bH-]1ccccc1",
            "C[b-]1ccccc1",
            "O=[b-]1cc[nH]cc1",
            "Cs1ccccc1",
        ],
    )
    def test_valid_aromatics(self, smi: str) -> None:
        r = parse_smiles(smi)
        assert r.kekulizable_ok, f"{smi}: {r.errors}"
        assert r.all_ok, f"{smi}: {r.errors}"

    @pytest.mark.parametrize(
        "smi",
        [
            "c1cccc1",
            "c1cccccc1",
            "cccc",
            "c1cc2cc3cccc4cc5cccc6cc(c1)c2c(c34)c56",
            "c127c34c51c26c35c467",
            "O=[s]1(=O)ccc1",
            "O=s1(=O)ccc1",
            "O=[s+]1(=O)ccc1",
            "C:C",
            "c1(:C)(:C)ccccc1",
            "c12c12",
            "c1cccc1c2cccc2",
            "c1ccccc1:c2ccccc2",
            "[cH2]1[cH2][cH2]1",
            "[cH2]1[cH2][cH2][cH2][cH2][cH2]1",
            "c1(C)(C)c(C)(C)c1(C)C",
            "O=p1(C)ccccc1",
            "s12ccccc1ccccc2",
            "[p]1cccc1",
            "b1bb1",
            "[cH+4]1cccc1",
            "[cH+15]1cccc1",
            "[nH+15]1ccccc1",
            "[o+15]1ccccc1",
            "[nH2+]1[nH2+][nH2+]1",
            "[n+]12cccc1cccc2",
            "[bH2-]1[bH2-][bH2-]1",
            "[b-]12cccc1cccc2",
            "C[b-]1(C)cccc1",
        ],
    )
    def test_invalid_aromatics_rejected(self, smi: str) -> None:
        r = parse_smiles(smi)
        assert not r.all_ok, f"Expected failure on {smi}"
        if r.syntax_ok and r.ring_balance_ok:
            assert not r.kekulizable_ok or not r.valence_ok or not r.simple_graph_ok

    def test_non_aromatic_self_loop_on_aromatic_atom_rejected(self) -> None:
        p = parse_smiles("c1-2-2ccccc1")
        assert not p.simple_graph_ok
        assert not p.kekulizable_ok

    def test_aromatic_bridges_demotion_and_biphenyl_isomorphism(self) -> None:
        g1 = parse_smiles("c1ccccc1c2ccccc2").graph
        g2 = parse_smiles("c1ccccc1-c2ccccc2").graph
        assert g1 is not None
        assert g2 is not None
        assert graphs_isomorphic_by_map(g1, g2)

    def test_programmatic_pyrrole_kekulizable_parity(self) -> None:
        g_pyrrole = MolecularGraph(
            atoms=[
                Atom(id=0, symbol="n", aromatic=True, explicit_h=1),
                *(Atom(id=i, symbol="c", aromatic=True) for i in range(1, 5)),
            ],
            bonds=[Bond(u=i, v=(i + 1) % 5, aromatic=True) for i in range(5)],
        )
        ok_pyr, errs = check_kekulizable(g_pyrrole)
        assert ok_pyr, errs
        assert parse_smiles(serialize_dfs(g_pyrrole)).all_ok

    def test_standalone_check_kekulizable_counts_undemoted_implicit_bridges(self) -> None:
        # Un-demoted N-phenylpyrrole (valid: bridge acts as single bond on pyrrole n).
        g_npp = MolecularGraph(
            atoms=[
                Atom(id=0, symbol="n", aromatic=True),
                *(Atom(id=i, symbol="c", aromatic=True) for i in range(1, 11)),
            ],
            bonds=[
                *(Bond(u=i, v=(i + 1) % 5, aromatic=True) for i in range(5)),
                Bond(u=0, v=5, symbol=None, aromatic=True),
                *(Bond(u=5 + i, v=5 + (i + 1) % 6, aromatic=True) for i in range(6)),
            ],
        )
        ok_npp, errs_npp = check_kekulizable(g_npp)
        assert ok_npp, errs_npp
        p_npp = parse_smiles(serialize_dfs(g_npp))
        assert p_npp.all_ok
        assert p_npp.graph is not None
        assert graphs_isomorphic_by_map(g_npp, p_npp.graph)

        # Un-demoted biphenyl with saturated [cH] at bridgehead (invalid: pentavalent if double).
        g_bad = MolecularGraph(
            atoms=[
                Atom(id=0, symbol="c", aromatic=True, bracket=True, explicit_h=1),
                *(Atom(id=i, symbol="c", aromatic=True) for i in range(1, 12)),
            ],
            bonds=[
                *(Bond(u=i, v=(i + 1) % 6, aromatic=True) for i in range(6)),
                Bond(u=0, v=6, symbol=None, aromatic=True),
                *(Bond(u=6 + i, v=6 + (i + 1) % 6, aromatic=True) for i in range(6)),
            ],
        )
        ok_bad, _ = check_kekulizable(g_bad)
        assert not ok_bad

    def test_programmatic_bond_aromatic_flags_parity(self) -> None:
        # 2a: aromatic=True bond on a non-aromatic endpoint must be rejected (and emit ':').
        g_exo_arom = MolecularGraph(
            atoms=[
                Atom(id=0, symbol="c", aromatic=True, bracket=True, explicit_h=1),
                *(Atom(id=i, symbol="c", aromatic=True) for i in range(1, 6)),
                Atom(id=6, symbol="C", aromatic=False),
            ],
            bonds=[
                *(Bond(u=i, v=(i + 1) % 6, aromatic=True) for i in range(6)),
                Bond(u=0, v=6, symbol=None, aromatic=True),
            ],
        )
        ok_exo, _ = check_kekulizable(g_exo_arom)
        assert not ok_exo
        assert not parse_smiles(serialize_dfs(g_exo_arom)).kekulizable_ok

        g_cc_arom = MolecularGraph(
            atoms=[Atom(id=0, symbol="C"), Atom(id=1, symbol="C")],
            bonds=[Bond(u=0, v=1, symbol=None, aromatic=True)],
        )
        ok_cc, _ = check_kekulizable(g_cc_arom)
        assert not ok_cc
        assert not parse_smiles(serialize_dfs(g_cc_arom)).kekulizable_ok

        # 2b: symbol=':' with default aromatic=False still represents an aromatic bond.
        g_benz_colon = MolecularGraph(
            atoms=[Atom(id=i, symbol="c", aromatic=True) for i in range(6)],
            bonds=[Bond(u=i, v=(i + 1) % 6, symbol=":") for i in range(6)],
        )
        ok_benz, errs_benz = check_kekulizable(g_benz_colon)
        assert ok_benz, errs_benz
        rt_benz = parse_smiles(serialize_dfs(g_benz_colon))
        assert rt_benz.all_ok
        assert rt_benz.graph is not None
        assert graphs_isomorphic_by_map(g_benz_colon, rt_benz.graph)

        # 2c: explicit symbol=':' bridge between aromatic rings must fail Kekulé check.
        g_biph_colon = MolecularGraph(
            atoms=[Atom(id=i, symbol="c", aromatic=True) for i in range(12)],
            bonds=[
                *(Bond(u=i, v=(i + 1) % 6, aromatic=True) for i in range(6)),
                Bond(u=0, v=6, symbol=":"),
                *(Bond(u=6 + i, v=6 + (i + 1) % 6, aromatic=True) for i in range(6)),
            ],
        )
        ok_biph, _ = check_kekulizable(g_biph_colon)
        assert not ok_biph
        assert not parse_smiles(serialize_dfs(g_biph_colon)).kekulizable_ok

    def test_iterative_solver_handles_2x1052_aromatic_ladder(self) -> None:
        ladder = "c1c" + "c2c1c1c2" * 525 + "cc1"
        res = parse_smiles(ladder)
        assert res.all_ok, res.errors

    def test_pah_kekule_isomorphism_invariance(self) -> None:
        smi = "c1" + "c2cc(c3cc2cc3)c2cc(c3cc2cc3)" + "c2cc(c3ccc2cc3)c" * 13 + "c1"
        r1 = parse_smiles(smi)
        assert r1.all_ok, r1.errors
        assert r1.graph is not None
        alt = serialize_dfs(r1.graph, strategy="min_cutwidth")
        r2 = parse_smiles(alt)
        assert r2.all_ok, r2.errors
        assert r2.graph is not None
        assert graphs_isomorphic_by_map(r1.graph, r2.graph)

    def test_perfect_matching_non_bipartite_blossoms(self) -> None:
        def adj_from_edges(n: int, edges: list[tuple[int, int]]) -> dict[int, list[int]]:
            adj: dict[int, list[int]] = {i: [] for i in range(n)}
            for u, v in edges:
                adj[u].append(v)
                adj[v].append(u)
            return adj

        # Odd cycles: no perfect matching
        for k in (3, 5, 7):
            assert not _has_perfect_matching(
                list(range(k)), adj_from_edges(k, [(i, (i + 1) % k) for i in range(k)])
            )

        # Petersen graph (10 vertices, cubic, non-bipartite, has perfect matching)
        petersen_edges = [
            *((i, (i + 1) % 5) for i in range(5)),
            *((5 + i, 5 + (i + 2) % 5) for i in range(5)),
            *((i, 5 + i) for i in range(5)),
        ]
        assert _has_perfect_matching(list(range(10)), adj_from_edges(10, petersen_edges))

        # Barbell of two triangles connected by a bridge (6 vertices, matching exists)
        barbell = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (2, 3)]
        assert _has_perfect_matching(list(range(6)), adj_from_edges(6, barbell))

        # Three triangles attached to a single center vertex (10 vertices, Tutte violation)
        tutte_edges = [
            (0, 1), (1, 2), (2, 3), (3, 1),
            (0, 4), (4, 5), (5, 6), (6, 4),
            (0, 7), (7, 8), (8, 9), (9, 7),
        ]  # fmt: skip
        assert not _has_perfect_matching(list(range(10)), adj_from_edges(10, tutte_edges))

        # Nested blossom graph (8 vertices, has perfect matching)
        nested = [
            (0, 1), (1, 2), (2, 0),
            (2, 3), (3, 4), (4, 2),
            (4, 5), (5, 6), (6, 7), (7, 5), (6, 0), (3, 7),
        ]  # fmt: skip
        assert _has_perfect_matching(list(range(8)), adj_from_edges(8, nested))


class TestKekuleOracles:
    @given(mg=small_multigraphs(min_v=1, max_v=7, max_e=12))
    def test_aromatic_bridges_matches_exact_edge_deletion_oracle(
        self, mg: tuple[list[int], dict[int, list[int]], list[tuple[int, int]]]
    ) -> None:
        nodes, adj, edges = mg
        # Remove self-loops to match demote_implicit_aromatic_bridges' adjacency construction.
        simple_adj = {u: [v for v in nbrs if v != u] for u, nbrs in adj.items()}
        got = aromatic_bridges(set(nodes), simple_adj)
        expected = _exact_bridges_by_deletion(nodes, edges)
        assert got == expected

    @given(
        mg=small_multigraphs(min_v=2, max_v=6, max_e=10, allow_self_loops=False),
        data=st.data(),
    )
    def test_kekule_solver_matches_exact_bitmask_oracle(
        self,
        mg: tuple[list[int], dict[int, list[int]], list[tuple[int, int]]],
        data: st.DataObject,
    ) -> None:
        nodes, _adj, raw_edges = mg
        simple_edges = sorted(set(raw_edges))
        simple_adj: dict[int, list[int]] = {v: [] for v in nodes}
        for u, v in simple_edges:
            simple_adj[u].append(v)
            simple_adj[v].append(u)
        allowed = {v: data.draw(st.sampled_from([{0}, {1}, {0, 1}])) for v in nodes}
        expected = _exact_kekule_bitmask(nodes, simple_edges, allowed)
        got = component_kekulizable(nodes, simple_adj, allowed)
        assert got is expected

    @given(mg=small_multigraphs(min_v=2, max_v=8, max_e=10, allow_self_loops=False))
    def test_perfect_matching_matches_exact_bitmask_oracle(
        self, mg: tuple[list[int], dict[int, list[int]], list[tuple[int, int]]]
    ) -> None:
        nodes, _adj, raw_edges = mg
        simple_edges = sorted(set(raw_edges))
        simple_adj: dict[int, list[int]] = {v: [] for v in nodes}
        for u, v in simple_edges:
            simple_adj[u].append(v)
            simple_adj[v].append(u)
        allowed = {v: {1} for v in nodes}
        expected = _exact_kekule_bitmask(nodes, simple_edges, allowed)
        assert _has_perfect_matching(nodes, simple_adj) is expected

    @given(
        mg=small_multigraphs(min_v=2, max_v=6, max_e=9, allow_self_loops=False),
        depth_limit=st.integers(min_value=0, max_value=8),
        data=st.data(),
    )
    def test_kekule_solver_restores_state_on_backtrack_or_cutoff(
        self,
        mg: tuple[list[int], dict[int, list[int]], list[tuple[int, int]]],
        depth_limit: int,
        data: st.DataObject,
    ) -> None:
        nodes, _adj, raw_edges = mg
        simple_edges = sorted(set(raw_edges))
        simple_adj: dict[int, list[int]] = {v: [] for v in nodes}
        for u, v in simple_edges:
            simple_adj[u].append(v)
            simple_adj[v].append(u)
        allowed = {v: data.draw(st.sampled_from([{0}, {1}, {0, 1}])) for v in nodes}
        solver = _KekuleSolver(nodes, simple_adj, allowed, depth_limit=depth_limit)
        init_estate = list(solver.estate)
        init_assigned = dict(solver.assigned)
        init_rem = dict(solver.rem_deg)
        ok = solver.solve()
        if not ok:
            assert solver.estate == init_estate
            assert solver.assigned == init_assigned
            assert solver.rem_deg == init_rem
