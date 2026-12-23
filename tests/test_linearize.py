"""2D DFS linearizer, E/Z stereochemistry, cutwidth guard, and RDKit parity tests."""

import random
from typing import Any

import pytest
from hypothesis import given
from hypothesis import strategies as st

from smiles_grammar.grammar import fast_scan_smiles, parse_smiles
from smiles_grammar.isomorphism import graphs_isomorphic_by_map
from smiles_grammar.linearize import roundtrip_ok, serialize_dfs, serialize_min_cutwidth
from smiles_grammar.types import Atom, Bond, MolecularGraph
from strategies import (
    AROM_AND_BRACKET_FRAGMENTS,
    HARD_CHEMISTRY_RDKIT_SMILES,
    valid_simple_molecular_graphs,
)

_GUACAMOL_6RING_DRUG = (
    "CCN1CCC2(CCN(c3cncc(-c4cn(-c5cc(C(=O)N=c6cc(C(C)(C)C)o[nH]6)ccc5C)nn4)c3)C2)C1"
)

_CUTWIDTH_QUALITY_BATCH: tuple[str, ...] = (
    _GUACAMOL_6RING_DRUG,
    "CCCn1ncn(-c2ccc(N3CCN(c4ccc(OCC5COC(Cn6cncn6)(c6ccc(Cl)cc6Cl)O5)cc4)CC3)cc2)c1=O",
    "CC(C(C(C(C(C(C(C(C(C(C(C(C(C(C(C(C(COC(=O)CC=C)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O",
    "C(CSC(C(C(C(C(C(C(C(C(C(F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)N",
    "C(C(=O)S)C(C(C(C(C(C(C(C(C(C(F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F",
    "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61",
    "c1cc2ccc3cccc4ccc(c1)c2c34",
    "C12CC3CC(CC(C3)C1)C2",
    "C12C3C4C1C5C2C3C45",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "CC(=O)Oc1ccccc1C(=O)O",
    "c1ccc2c(c1)[nH]c1ccccc21",
    "c1ccc2c(c1)Nc1ccccc1S2",
    "C1CCC2(C1)CCCCC2",
    "C1CC2CCC1C2",
    "c1ccc2ncccc2c1",
    "O=c1ccc2ccccc2o1",
    "C1SCCSCC2=CC=C(S2)CSC1",
)


def _make_over_100_open_graph() -> MolecularGraph:
    atoms = [Atom(id=i, symbol="C", raw="C") for i in range(104)]
    bonds = [Bond(u=0, v=i, symbol=None) for i in range(1, 104)]
    for i in range(2, 103):
        bonds.append(Bond(u=103, v=i, symbol=None))
    return MolecularGraph(atoms=atoms, bonds=bonds)


class TestLinearizerCore:
    def test_empty_and_single_atom_graphs(self) -> None:
        empty = MolecularGraph()
        assert empty.num_components() == 0
        assert empty.adjacency() == {}
        for strat in ("canonical_order", "random", "min_cutwidth"):
            assert serialize_dfs(empty, strategy=strat) == ""
        assert serialize_min_cutwidth(empty) == ""

        g_no_raw = MolecularGraph(atoms=[Atom(id=0, symbol="C")], bonds=[])
        assert serialize_dfs(g_no_raw) == "C"

    @pytest.mark.parametrize(
        "smi",
        ["C", "Cl", "Br", "[H]", "[13CH4]", "[NH4+]", "[O-]", "*"],
    )
    def test_single_atom_roundtrip(self, smi: str) -> None:
        assert roundtrip_ok(smi, strategy="canonical_order")
        assert roundtrip_ok(smi, strategy="min_cutwidth")

    def test_multi_component_and_polycyclic_roundtrips(self) -> None:
        smi = "[Na+].[Cl-].CCO.c1ccccc1"
        p = parse_smiles(smi)
        assert p.all_ok, p.errors
        assert p.graph is not None
        assert p.graph.num_components() == 4
        rng = random.Random(11)
        for strat in ("canonical_order", "random", "min_cutwidth"):
            out = serialize_dfs(p.graph, strategy=strat, rng=rng)
            p2 = parse_smiles(out)
            assert p2.all_ok, f"{strat} -> {out}: {p2.errors}"
            assert p2.graph is not None
            assert p2.graph.num_components() == 4
            assert graphs_isomorphic_by_map(p.graph, p2.graph)

        for poly in (
            "c1ccc2ccccc2c1",
            "c1ccc2cc3ccccc3cc2c1",
            "c1cc2ccc3cccc4ccc(c1)c2c34",
            "C12CC3CC(CC(C3)C1)C2",
            "C12C3C4C1C5C2C3C45",
        ):
            for strat in ("canonical_order", "random", "min_cutwidth"):
                assert roundtrip_ok(poly, strategy=strat, rng=random.Random(3))

    @pytest.mark.parametrize(
        "smi",
        [
            "c1ccccc1",
            "c1ccc2ccccc2c1",
            "CC(=O)Oc1ccccc1C(=O)O",
            "C12CC3CC(CC(C3)C1)C2",
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
            "C1SCCSCC2=CC=C(S2)CSC1",
        ],
    )
    @pytest.mark.parametrize("strat", ["canonical_order", "random", "min_cutwidth"])
    def test_roundtrip_strategies(self, smi: str, strat: str) -> None:
        assert roundtrip_ok(smi, strategy=strat, rng=random.Random(7))

    def test_min_cutwidth_wrapper_and_cubane(self) -> None:
        smi = "C12C3C4C1C5C2C3C45"
        r1 = parse_smiles(smi)
        assert r1.graph is not None
        assert r1.metrics is not None
        out = serialize_min_cutwidth(r1.graph)
        assert out == serialize_dfs(r1.graph, strategy="min_cutwidth")
        r2 = parse_smiles(out)
        assert r2.graph is not None
        assert r2.metrics is not None
        assert graphs_isomorphic_by_map(r1.graph, r2.graph)
        assert r2.metrics.max_open_rings <= r1.metrics.max_open_rings

    def test_unknown_strategy_and_non_simple_raise(self) -> None:
        p = parse_smiles("CCO")
        assert p.graph is not None
        with pytest.raises(ValueError, match="Unknown serialization strategy"):
            serialize_dfs(p.graph, strategy="nonexistent")

        g_loop = MolecularGraph(atoms=[Atom(0, "C", raw="C")], bonds=[Bond(0, 0)])
        with pytest.raises(ValueError, match="simple graph"):
            serialize_dfs(g_loop)

        g_par = MolecularGraph(
            atoms=[Atom(0, "C", raw="C"), Atom(1, "C", raw="C")],
            bonds=[Bond(0, 1, None), Bond(0, 1, "=")],
        )
        with pytest.raises(ValueError, match="simple graph"):
            serialize_dfs(g_par)

    def test_exceeding_100_open_rings_and_roundtrip_ok_false(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        g = _make_over_100_open_graph()
        with pytest.raises(RuntimeError, match="100 concurrent ring-closure labels"):
            serialize_dfs(g, strategy="canonical_order")

        for bad in ("", "C=", "C1CC", "C11", "[Xx]"):
            assert roundtrip_ok(bad) is False

        def _raise_runtime(*_args: object, **_kwargs: object) -> str:
            raise RuntimeError("Exceeded OpenSMILES 100 concurrent ring-closure labels")

        def _raise_value(*_args: object, **_kwargs: object) -> str:
            raise ValueError("non-simple graph")

        monkeypatch.setattr("smiles_grammar.linearize.serialize_dfs", _raise_runtime)
        assert roundtrip_ok("CCO") is False
        monkeypatch.setattr("smiles_grammar.linearize.serialize_dfs", _raise_value)
        assert roundtrip_ok("CCO") is False

    def test_ez_directional_and_cyclic_ring_closure_rdkit_parity(self, rdkit_chem: Any) -> None:
        for smi in ("C1CC1/C(C)=C/F", r"C1CCCCC/C=C\1", r"C1CCCCC/C=C/1"):
            p = parse_smiles(smi)
            assert p.all_ok
            assert p.graph is not None
            can_in = rdkit_chem.MolToSmiles(rdkit_chem.MolFromSmiles(smi))
            for strat in ("canonical_order", "min_cutwidth"):
                out = serialize_dfs(p.graph, strategy=strat)
                assert rdkit_chem.MolToSmiles(rdkit_chem.MolFromSmiles(out)) == can_in

        p7 = parse_smiles(r"C1CCCC/C=C\1")
        assert p7.all_ok
        assert p7.graph is not None
        closure = next(b for b in p7.graph.bonds if b.is_ring_closure)
        assert closure.symbol == "/"

    def test_min_cutwidth_candidate_start_fallback_on_grid(self) -> None:
        rows, cols = 6, 102
        atoms = [
            Atom(id=r * cols + c, symbol="C", raw="C") for r in range(rows) for c in range(cols)
        ]
        bonds: list[Bond] = []
        for r in range(rows):
            for c in range(cols):
                u = r * cols + c
                if c + 1 < cols:
                    bonds.append(Bond(u=u, v=u + 1))
                if r + 1 < rows:
                    bonds.append(Bond(u=u, v=u + cols))
        center = (rows // 2) * cols + (cols // 2)
        remap = {a.id: a.id for a in atoms}
        remap[0], remap[center] = center, 0
        g = MolecularGraph(
            atoms=[Atom(id=remap[a.id], symbol="C", raw="C") for a in atoms],
            bonds=[Bond(u=remap[b.u], v=remap[b.v]) for b in bonds],
        )
        smi = serialize_dfs(g, strategy="min_cutwidth")
        p = parse_smiles(smi)
        assert p.syntax_ok
        assert p.ring_balance_ok
        assert p.simple_graph_ok
        assert p.metrics is not None
        assert p.metrics.max_open_rings <= 10

    def test_hard_chemistry_parse_serialize_and_rdkit_parity(self, rdkit_chem: Any) -> None:
        for smi in HARD_CHEMISTRY_RDKIT_SMILES:
            p = parse_smiles(smi)
            f = fast_scan_smiles(smi)
            assert p.all_ok, f"{smi}: {p.errors}"
            assert p.graph is not None
            assert p.metrics is not None
            assert f.syntax_ok == p.syntax_ok
            assert f.ring_balance_ok == p.ring_balance_ok
            assert f.max_open_rings == p.metrics.max_open_rings
            assert f.max_branch_depth == p.metrics.max_branch_depth
            assert f.max_ring_span_atoms == p.metrics.max_ring_span_atoms
            assert f.num_atoms == p.metrics.num_atoms
            assert f.num_rings == p.metrics.num_rings

            m_in = rdkit_chem.MolFromSmiles(smi)
            assert m_in is not None, f"RDKit rejected fixture {smi!r}"
            can_in = rdkit_chem.MolToSmiles(m_in)

            for strat in ("canonical_order", "min_cutwidth"):
                out = serialize_dfs(p.graph, strategy=strat)
                p2 = parse_smiles(out)
                assert p2.all_ok, f"{strat} on {smi!r} -> {out!r}: {p2.errors}"
                assert p2.graph is not None
                assert graphs_isomorphic_by_map(p.graph, p2.graph)
                if strat == "min_cutwidth":
                    m_out = rdkit_chem.MolFromSmiles(out)
                    assert m_out is not None
                    assert rdkit_chem.MolToSmiles(m_out) == can_in

    def test_min_cutwidth_quality_regression_guard(self) -> None:
        rng = random.Random(42)
        in_keff: list[int] = []
        rnd_keff: list[int] = []
        mc_keff: list[int] = []
        in_dmax: list[int] = []
        rnd_dmax: list[int] = []
        mc_dmax: list[int] = []

        for smi in _CUTWIDTH_QUALITY_BATCH:
            p_in = parse_smiles(smi)
            assert p_in.all_ok
            assert p_in.graph is not None
            assert p_in.metrics is not None

            s_rnd = serialize_dfs(p_in.graph, strategy="random", rng=rng)
            p_rnd = parse_smiles(s_rnd)
            assert p_rnd.all_ok
            assert p_rnd.metrics is not None

            s_mc = serialize_dfs(p_in.graph, strategy="min_cutwidth")
            p_mc = parse_smiles(s_mc)
            assert p_mc.all_ok
            assert p_mc.graph is not None
            assert p_mc.metrics is not None
            assert graphs_isomorphic_by_map(p_in.graph, p_mc.graph)

            in_keff.append(p_in.metrics.max_open_rings)
            rnd_keff.append(p_rnd.metrics.max_open_rings)
            mc_keff.append(p_mc.metrics.max_open_rings)
            in_dmax.append(p_in.metrics.max_branch_depth)
            rnd_dmax.append(p_rnd.metrics.max_branch_depth)
            mc_dmax.append(p_mc.metrics.max_branch_depth)

            if smi == _GUACAMOL_6RING_DRUG:
                assert p_in.metrics.max_open_rings == 6
                assert p_in.metrics.max_branch_depth == 7
                assert p_mc.metrics.max_open_rings <= 2
                assert p_mc.metrics.max_branch_depth <= 2

        n = len(_CUTWIDTH_QUALITY_BATCH)
        assert max(mc_dmax) <= 3
        assert sum(mc_dmax) / n < sum(in_dmax) / n
        assert sum(mc_dmax) / n < sum(rnd_dmax) / n
        assert sum(mc_keff) / n <= sum(in_keff) / n
        assert sum(mc_keff) / n < sum(rnd_keff) / n


class TestLinearizerProperties:
    @given(g=valid_simple_molecular_graphs(), seed=st.integers(min_value=0, max_value=10_000))
    def test_serializer_roundtrip_and_invariants_all_strategies(
        self, g: MolecularGraph, seed: int
    ) -> None:
        expected_v = len(g.atoms)
        expected_e = len(g.bonds)
        expected_c = g.num_components()
        expected_rings = expected_e - expected_v + expected_c

        for strat in ("canonical_order", "random", "min_cutwidth"):
            smi = serialize_dfs(g, strategy=strat, rng=random.Random(seed))
            p = parse_smiles(smi)
            f = fast_scan_smiles(smi)
            assert p.all_ok, f"{strat} produced invalid {smi!r}: {p.errors}"
            assert p.graph is not None
            assert p.metrics is not None
            assert graphs_isomorphic_by_map(g, p.graph)
            assert roundtrip_ok(smi, strategy=strat, rng=random.Random(seed))
            assert p.metrics.num_atoms == expected_v
            assert len(p.graph.bonds) == expected_e
            assert p.metrics.num_components == expected_c
            assert p.metrics.num_rings == expected_rings
            assert f.syntax_ok
            assert f.ring_balance_ok
            assert f.max_open_rings == p.metrics.max_open_rings
            assert f.max_branch_depth == p.metrics.max_branch_depth
            assert f.max_ring_span_atoms == p.metrics.max_ring_span_atoms

    @given(
        frags=st.lists(st.sampled_from(AROM_AND_BRACKET_FRAGMENTS), min_size=1, max_size=4),
        joiners=st.lists(st.sampled_from([".", "-"]), min_size=0, max_size=3),
    )
    def test_aromatic_and_bracket_roundtrip_and_rdkit_parity(
        self, frags: list[str], joiners: list[str], rdkit_chem: Any
    ) -> None:
        parts = [frags[0]]
        for idx, frag in enumerate(frags[1:]):
            j = joiners[idx] if idx < len(joiners) else "."
            parts.append(j)
            parts.append(frag)
        smi = "".join(parts)
        p = parse_smiles(smi)
        if not p.all_ok or p.graph is None:
            return
        m_in = rdkit_chem.MolFromSmiles(smi)
        if m_in is None:
            return
        can_in = rdkit_chem.MolToSmiles(m_in)
        for strat in ("canonical_order", "min_cutwidth"):
            out = serialize_dfs(p.graph, strategy=strat)
            p_out = parse_smiles(out)
            assert p_out.all_ok, f"{strat} on {smi!r} -> {out!r}: {p_out.errors}"
            assert p_out.graph is not None
            assert graphs_isomorphic_by_map(p.graph, p_out.graph)
            m_out = rdkit_chem.MolFromSmiles(out)
            assert m_out is not None
            assert rdkit_chem.MolToSmiles(m_out) == can_in

    @given(g=valid_simple_molecular_graphs())
    def test_rdkit_agrees_across_traversal_orders(self, g: MolecularGraph, rdkit_chem: Any) -> None:
        s_can = serialize_dfs(g, strategy="canonical_order")
        s_mc = serialize_dfs(g, strategy="min_cutwidth")
        m_can = rdkit_chem.MolFromSmiles(s_can)
        if m_can is None:
            return
        m_mc = rdkit_chem.MolFromSmiles(s_mc)
        assert m_mc is not None
        assert rdkit_chem.MolToSmiles(m_can) == rdkit_chem.MolToSmiles(m_mc)
