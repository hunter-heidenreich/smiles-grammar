"""OpenSMILES syntax, ring balance, simple-graph, and fast-scan parity tests."""

import pytest
from hypothesis import given

from smiles_grammar.grammar import fast_scan_smiles, parse_smiles
from smiles_grammar.mask import ALL_LAYERS, IncrementalSmilesMask, tokenize_smiles
from strategies import smiles_like_strings


def _fmt_rnum(label: int) -> str:
    return str(label) if 0 <= label <= 9 else f"%{label:02d}"


def _make_100_ring_smiles() -> str:
    labels = list(range(100))
    open_part = "C" + "".join(_fmt_rnum(lbl) for lbl in labels)
    close_part = "C" + "".join(f"C{_fmt_rnum(lbl)}" for lbl in labels)
    return open_part + close_part


class TestSyntaxAndZero:
    def test_empty_and_whitespace_smiles_rejected(self) -> None:
        for raw in ("", "   ", "\t\n"):
            p = parse_smiles(raw)
            f = fast_scan_smiles(raw)
            assert not p.syntax_ok
            assert not p.all_ok
            assert p.graph is None
            assert p.metrics is None
            assert not f.syntax_ok
            assert f.num_atoms == 0
            assert f.num_rings == 0

    def test_zero_ring_zero_branch_chains(self) -> None:
        for smi in ("C", "CC", "CCCCCC"):
            p = parse_smiles(smi)
            f = fast_scan_smiles(smi)
            assert p.all_ok, p.errors
            assert p.metrics is not None
            assert p.metrics.max_open_rings == 0
            assert p.metrics.max_branch_depth == 0
            assert p.metrics.max_ring_span_atoms == 0
            assert f.max_open_rings == 0
            assert f.max_branch_depth == 0
            assert f.max_ring_span_atoms == 0

    @pytest.mark.parametrize(
        "smi",
        ["CCO", "ClCCBr", "[NH4+]", "[13CH3][OH]", "[nH]1cccc1", "C1CCC%01"],
    )
    def test_valid_organic_and_bracket(self, smi: str) -> None:
        r = parse_smiles(smi)
        assert r.syntax_ok, r.errors

    def test_single_bonds_including_quadruple_syntax(self) -> None:
        for smi in ("CC", "C=C", "C#C"):
            p = parse_smiles(smi)
            assert p.all_ok, f"{smi}: {p.errors}"
            assert p.metrics is not None
            assert p.metrics.num_atoms == 2
        q = parse_smiles("C$C")
        assert q.syntax_ok
        assert q.ring_balance_ok
        assert q.simple_graph_ok

    @pytest.mark.parametrize(
        "bad",
        [
            "",
            "=C",
            "C=",
            "C==C",
            "C=()",
            "C=)",
            "C=.C",
            "C.=C",
            "C=(O)C",
            "C(O=)C",
            "C(=1)C",
            "(C)",
            "C()",
            "C(.O)",
            ".C",
            "C.",
            "C..C",
            "C(CC",
            "C)C",
            "C%",
            "C%1",
            "C%a1",
            "C1CC%1",
            "[C",
            "[CH3",
            "[]",
            "[Xx]",
            "[C:abc]",
            "[CHa]",
            "[CH10]",
            "C\u00b2",
            "C%\u00b21",
            "C\u0660CCC0",
            "[C\n]",
            "[CH3\n]",
            "[C+++++]",
            "[C-----]",
            "[C+9999999]",
            "[PH99]",
            "[" + "1" * 4301 + "C]",
            "[C:" + "1" * 4301 + "]",
        ],
    )
    def test_malformed_syntax_rejected_with_fast_scan_parity(self, bad: str) -> None:
        p = parse_smiles(bad)
        f = fast_scan_smiles(bad)
        assert not p.syntax_ok, f"Expected syntax failure on {bad!r}"
        assert not p.all_ok
        assert f.syntax_ok == p.syntax_ok
        assert f.ring_balance_ok == p.ring_balance_ok

    def test_parse_result_all_ok_contract(self) -> None:
        for smi in ("CCO", "C=", "C1CC", "C11", "C(C)(C)(C)(C)C", "c1cccc1", "c1ccccc1"):
            r = parse_smiles(smi)
            expected = (
                r.syntax_ok
                and r.ring_balance_ok
                and r.simple_graph_ok
                and r.valence_ok
                and r.kekulizable_ok
            )
            assert r.all_ok is expected

    @pytest.mark.parametrize(
        ("smi", "atoms", "rings", "comps"),
        [
            ("CCO", 3, 0, 1),
            ("c1ccccc1", 6, 1, 1),
            ("CC(=O)Oc1ccccc1C(=O)O", 13, 1, 1),
            ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 14, 2, 1),
            ("[Na+].[Cl-]", 2, 0, 2),
        ],
    )
    def test_golden_molecules(self, smi: str, atoms: int, rings: int, comps: int) -> None:
        p = parse_smiles(smi)
        assert p.all_ok, f"{smi}: {p.errors}"
        assert p.metrics is not None
        assert p.metrics.num_atoms == atoms
        assert p.metrics.num_rings == rings
        assert p.metrics.num_components == comps


class TestRingBalanceAndSimpleGraph:
    def test_percent_alias_reuse_and_dot_ring(self) -> None:
        for smi in ("C0CCC%00", "C1CCC%01", "C9CCC%09", "C%10CCC%10", "C%42CC%42", "C%99CC%99"):
            p = parse_smiles(smi)
            assert p.all_ok, f"{smi}: {p.errors}"
            assert p.metrics is not None
            assert p.metrics.num_rings == 1

        reuse = parse_smiles("C1CC1C1CC1")
        assert reuse.all_ok, reuse.errors
        assert reuse.metrics is not None
        assert reuse.metrics.max_open_rings == 1
        assert reuse.metrics.num_rings == 2

        r_dot = parse_smiles("C1.C1")
        assert r_dot.syntax_ok
        assert r_dot.ring_balance_ok
        assert r_dot.simple_graph_ok
        assert r_dot.graph is not None
        assert r_dot.graph.num_components() == 1

    def test_exact_100_concurrent_open_rings(self) -> None:
        smi = _make_100_ring_smiles()
        p = parse_smiles(smi)
        f = fast_scan_smiles(smi)
        assert p.syntax_ok, p.errors
        assert p.ring_balance_ok, p.errors
        assert p.simple_graph_ok, p.errors
        assert p.metrics is not None
        assert p.metrics.max_open_rings == 100
        assert p.metrics.num_rings == 100
        assert f.syntax_ok == p.syntax_ok
        assert f.ring_balance_ok == p.ring_balance_ok
        assert f.max_open_rings == 100
        assert f.num_rings == 100

    def test_ring_bond_matching_and_failures(self) -> None:
        assert parse_smiles("C=1CCC1").ring_balance_ok
        for bad in ("C1CC", "C=1CCC-1", "C#1CCC=1", r"C/1CCCC/C=C/1", r"C/1CCC-1"):
            p = parse_smiles(bad)
            f = fast_scan_smiles(bad)
            assert p.syntax_ok
            assert not p.ring_balance_ok
            assert f.ring_balance_ok == p.ring_balance_ok

    @pytest.mark.parametrize("smi", ["C11", "C12CC12", "C1C1", "C1(CCC)C1"])
    def test_simple_graph_violations(self, smi: str) -> None:
        r = parse_smiles(smi)
        assert r.syntax_ok
        assert r.ring_balance_ok
        assert not r.simple_graph_ok, f"Expected simple-graph failure on {smi}"

    def test_deep_nested_branches_depth_20(self) -> None:
        depth = 20
        smi = "C" + "(C" * depth + ")" * depth
        p = parse_smiles(smi)
        f = fast_scan_smiles(smi)
        assert p.all_ok, p.errors
        assert p.metrics is not None
        assert p.metrics.max_branch_depth == depth
        assert f.max_branch_depth == depth

    @pytest.mark.parametrize(
        "smi",
        [
            "",
            "CCO",
            "ClCCBr",
            "[NH4+]",
            "[13CH3][OH]",
            "[nH]1cccc1",
            "C1CCC%01",
            "C1.C1",
            "C=1CCC1",
            "C=1CCC-1",
            "C=1CCC-1(",
            "C1CC",
            "C11",
            "C12CC12",
            "C1(CCC)C1",
            "C=",
            "C=()",
            "C=(O)C",
            "C(=1)C",
            "C()C",
            "C(CC",
            "[CH3",
            "[Xx]",
            "c1ccccc1",
            "c1ccc2ccccc2c1",
            "c1cc2cc3cccc4cc5cccc6cc(c1)c2c(c34)c56",
            "CC(=O)Oc1ccccc1C(=O)O",
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
            "C1SCCSCC2=CC=C(S2)CSC1",
            "CCN1CCC2(CCN(c3cncc(-c4cn(-c5cc(C(=O)N=c6cc(C(C)(C)C)o[nH]6)ccc5C)nn4)c3)C2)C1",
            "CCCn1ncn(-c2ccc(N3CCN(c4ccc(OCC5COC(Cn6cncn6)(c6ccc(Cl)cc6Cl)O5)cc4)CC3)cc2)c1=O",
            "C1(O)C1",
        ],
    )
    def test_fast_scan_matches_parse_smiles(self, smi: str) -> None:
        f = fast_scan_smiles(smi)
        p = parse_smiles(smi)
        assert f.syntax_ok == p.syntax_ok
        assert f.ring_balance_ok == p.ring_balance_ok
        if p.metrics is not None:
            assert f.max_open_rings == p.metrics.max_open_rings
            assert f.max_branch_depth == p.metrics.max_branch_depth
            assert f.max_ring_span_atoms == p.metrics.max_ring_span_atoms
            assert f.num_atoms == p.metrics.num_atoms
            assert f.num_rings == p.metrics.num_rings


class TestGrammarProperties:
    @given(s=smiles_like_strings())
    def test_parser_crash_free_contract_and_fast_scan_parity(self, s: str) -> None:
        p = parse_smiles(s)
        f = fast_scan_smiles(s)
        assert p.all_ok is (
            p.syntax_ok
            and p.ring_balance_ok
            and p.simple_graph_ok
            and p.valence_ok
            and p.kekulizable_ok
        )
        assert f.syntax_ok == p.syntax_ok
        assert f.ring_balance_ok == p.ring_balance_ok
        if p.metrics is not None:
            assert f.max_open_rings == p.metrics.max_open_rings
            assert f.max_branch_depth == p.metrics.max_branch_depth
            assert f.max_ring_span_atoms == p.metrics.max_ring_span_atoms
            assert f.num_atoms == p.metrics.num_atoms
            assert f.num_rings == p.metrics.num_rings

    @given(s=smiles_like_strings())
    def test_tokenizer_is_lossless(self, s: str) -> None:
        assert "".join(tokenize_smiles(s)) == s

    @given(s=smiles_like_strings())
    def test_parser_and_mask_layer_parity_on_arbitrary_smiles(self, s: str) -> None:
        p = parse_smiles(s)
        toks = tokenize_smiles(s)
        layer_checks = [
            (frozenset({"syntax"}), p.syntax_ok),
            (frozenset({"syntax", "ring_balance"}), p.syntax_ok and p.ring_balance_ok),
            (
                frozenset({"syntax", "ring_balance", "simple_graph"}),
                p.syntax_ok and p.ring_balance_ok and p.simple_graph_ok,
            ),
            (
                frozenset({"syntax", "ring_balance", "valence"}),
                p.syntax_ok and p.ring_balance_ok and p.valence_ok,
            ),
            (
                frozenset({"syntax", "ring_balance", "simple_graph", "valence"}),
                p.syntax_ok and p.ring_balance_ok and p.simple_graph_ok and p.valence_ok,
            ),
        ]
        for layers, expected in layer_checks:
            m = IncrementalSmilesMask(vocab=(), layers=layers)
            got = bool(toks) and all(m.step(tok) for tok in toks) and m.can_accept()
            assert got is expected, f"Parity mismatch for layers={sorted(layers)} on {s!r}"

    @pytest.mark.parametrize("root_tok", ["*", "[Fe]"])
    def test_unbounded_valence_parity_at_high_degree(self, root_tok: str) -> None:
        smi = root_tok + "(C)" * 1000
        res = parse_smiles(smi)
        assert res.all_ok, res.errors
        m = IncrementalSmilesMask(vocab=(), layers=ALL_LAYERS)
        toks = tokenize_smiles(smi)
        assert all(m.step(tok) for tok in toks)
        assert m.can_accept()
