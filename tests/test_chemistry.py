"""Valence rules, bracket-atom parity, and programmatic Atom tests."""

import pytest
from hypothesis import given

from smiles_grammar.chemistry import check_valence
from smiles_grammar.grammar import parse_smiles
from smiles_grammar.isomorphism import graphs_isomorphic_by_map
from smiles_grammar.linearize import serialize_dfs
from smiles_grammar.mask import ALL_LAYERS, IncrementalSmilesMask
from smiles_grammar.types import Atom, Bond, MolecularGraph
from strategies import bracket_atom_strings, programmatic_atoms


class TestOrganicAndDialectValence:
    @pytest.mark.parametrize(
        ("ok_smi", "bad_smi"),
        [
            ("B(C)(C)C", "B(C)(C)(C)C"),
            ("C(C)(C)(C)C", "C(C)(C)(C)(C)C"),
            ("N(C)(C)(C)(=O)", "N(C)(C)(C)(=O)C"),
            ("O(C)C", "O(C)(C)C"),
            ("P(C)(C)(C)(=O)", "P(C)(C)(C)(=O)(C)C"),
            ("S(=O)(=O)(C)C", "S(=O)(=O)(=O)(C)C"),
            ("FC", "F(C)C"),
            ("ClC", "Cl(C)C"),
            ("BrC", "Br(C)C"),
            ("IC", "I(C)C"),
        ],
    )
    def test_organic_valence_exact_and_plus_one(self, ok_smi: str, bad_smi: str) -> None:
        assert parse_smiles(ok_smi).valence_ok, f"Expected valid valence for {ok_smi}"
        assert not parse_smiles(bad_smi).valence_ok, f"Expected invalid valence for {bad_smi}"

    def test_organic_and_bracket_valence_basics(self) -> None:
        assert parse_smiles("CS(=O)(=O)C").valence_ok
        assert parse_smiles("[CH2]1CCC-1").valence_ok
        assert not parse_smiles("C(C)(C)(C)(C)C").valence_ok
        assert not parse_smiles("[CH2]1CCC=1").valence_ok

    def test_hypervalent_iodine_dialect_flag(self) -> None:
        i3 = "O1CC2=C(I1C)C=CC=C2"
        i5 = "C1(=O)C2=C(I(=O)(O1)O)C=CC=C2"
        i6 = "I(F)(F)(F)(F)(F)F"
        assert not parse_smiles(i3).valence_ok
        assert parse_smiles(i3, allow_hypervalent_iodine=True).valence_ok
        assert parse_smiles(i5, allow_hypervalent_iodine=True).valence_ok
        assert not parse_smiles(i6, allow_hypervalent_iodine=True).valence_ok

    @pytest.mark.parametrize("bad", ["C1=FC2=C(NC=C2)C=C1", "C1=CC=C2C(=C1)=NC=C2"])
    def test_invalid_atoms_stay_rejected_with_iodine_flag(self, bad: str) -> None:
        assert not parse_smiles(bad, allow_hypervalent_iodine=True).valence_ok


class TestBracketValenceBoundaries:
    @pytest.mark.parametrize(
        "smi",
        [
            "F[P-](F)(F)(F)(F)F",
            "F[I-](F)F",
            "[Si-2](F)(F)(F)(F)(F)F",
            "[BH4-]",
            "[B+](C)(C)(C)C",
            "[Cl-]C=O",
            "[Br-][P+](C)(C)C",
            "[H-]",
            "[H+]",
            "[O-2]",
            "[NH4+]",
            "[S+](C)(C)C",
            "O=[S+](C)(C)C",
        ],
    )
    def test_valid_bracket_ions_and_anions(self, smi: str) -> None:
        p = parse_smiles(smi)
        assert p.all_ok, f"Expected valid {smi!r}: {p.errors}"

    @pytest.mark.parametrize(
        "bad",
        [
            "[Cl-](C)(C)(C)(C)C",
            "[F+](C)(C)(C)(C)C",
            "[B](C)(C)(C)(C)(C)(C)C",
            "[S+](C)(C)(C)(C)(C)(C)C",
            "[S+](=O)(=O)=O",
            "[S+](C)(C)(C)(C)(C)C",
            "[S+6](F)(F)(F)(F)(F)F",
            "[SH2-2]",
            "[S-2](C)(C)(C)(C)(C)C",
            "O=[s+]1(=O)ccc1",
            "[s-]1(C)(C)cccc1",
            "[F+15](C)(C)(C)(C)(C)C",
            "[P+5](F)(F)(F)F",
            "[Cl+7](F)(F)(F)(F)(F)(F)F",
            "[Si+4](F)(F)(F)F",
            "[Si-15](F)(F)(F)(F)(F)(F)F",
            "[H-]C",
            "[HH-]",
            "C[NH2+2][O-]",
            "[OH-2]",
        ],
    )
    def test_overvalent_and_extreme_charge_bracket_atoms_rejected(self, bad: str) -> None:
        p = parse_smiles(bad)
        assert not p.valence_ok, f"Expected valence failure on {bad!r}"

    def test_programmatic_needs_bracket_valence_parity(self) -> None:
        g_ch3 = MolecularGraph(
            atoms=[
                Atom(id=0, symbol="C", explicit_h=3),
                Atom(id=1, symbol="C"),
                Atom(id=2, symbol="C"),
            ],
            bonds=[Bond(u=0, v=1), Bond(u=0, v=2)],
        )
        ok_ch3, _ = check_valence(g_ch3)
        assert not ok_ch3
        assert not parse_smiles(serialize_dfs(g_ch3)).valence_ok

        g_cp = MolecularGraph(
            atoms=[
                Atom(id=0, symbol="C", charge=1),
                *(Atom(id=i, symbol="C") for i in range(1, 5)),
            ],
            bonds=[Bond(u=0, v=i) for i in range(1, 5)],
        )
        ok_cp, _ = check_valence(g_cp)
        assert not ok_cp
        assert not parse_smiles(serialize_dfs(g_cp)).valence_ok


class TestChemistryProperties:
    @given(tok=bracket_atom_strings())
    def test_bracket_atom_parser_mask_valence_parity(self, tok: str) -> None:
        p = parse_smiles(tok)
        assert p.syntax_ok
        m0 = IncrementalSmilesMask(vocab=(tok,), layers=ALL_LAYERS)
        mask_ok_0 = m0.step(tok) and m0.can_accept()
        assert mask_ok_0 == p.valence_ok, f"Parity mismatch at start on {tok!r}"

        smi_dot = f"C.{tok}"
        p_dot = parse_smiles(smi_dot)
        m_dot = IncrementalSmilesMask(vocab=("C", ".", tok), layers=ALL_LAYERS)
        mask_ok_dot = m_dot.step_subword(smi_dot) and m_dot.can_accept()
        assert mask_ok_dot == p_dot.valence_ok, f"Parity mismatch after dot on {smi_dot!r}"

    @given(atom=programmatic_atoms())
    def test_programmatic_atom_roundtrip_parity(self, atom: Atom) -> None:
        g = MolecularGraph(atoms=[atom], bonds=[])
        ok_g, _ = check_valence(g)
        smi = serialize_dfs(g)
        p = parse_smiles(smi)
        assert p.syntax_ok, f"Invalid serialization {smi!r} for {atom!r}"
        assert p.graph is not None
        assert ok_g == p.valence_ok, f"Valence desync for {atom!r} -> {smi!r}"
        assert graphs_isomorphic_by_map(g, p.graph), f"Isomorphism lost for {atom!r} -> {smi!r}"
