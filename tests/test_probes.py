"""Corpus loader, dialect helper, and generated SVG figure tests."""

import gzip
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

import probe_cutwidth
import probe_dialects
import probe_mask
from smiles_grammar.grammar import parse_smiles


class TestCorpusReaders:
    def test_tsv_gz_column_index(self, tmp_path: Path) -> None:
        p = tmp_path / "cid_smiles.tsv.gz"
        with gzip.open(p, "wt", encoding="utf-8") as f:
            f.write("1\tCCO\n2\tc1ccccc1\n3\t\n")
        assert probe_cutwidth.load_smiles(p, limit=None, smiles_col="1") == ["CCO", "c1ccccc1"]

    def test_csv_named_column_with_quotes(self, tmp_path: Path) -> None:
        p = tmp_path / "corpus.csv"
        p.write_text(
            'id,name,canonical_smiles\n1,"alpha, beta",CC(=O)O\n2,"empty",\n3,"ring",c1ccccc1\n',
            encoding="utf-8",
        )
        chunks = list(
            probe_cutwidth.iter_smiles_chunks(
                [p], limit=None, chunk_size=10, smiles_col="canonical_smiles"
            )
        )
        assert chunks == [(0, ["CC(=O)O", "c1ccccc1"])]

    def test_tsv_numeric_col_preserves_spaces_and_empty_fields(self, tmp_path: Path) -> None:
        tsv = tmp_path / "mols.tsv"
        tsv.write_text(
            "1\tVitamin C\tOC[C@H](O)[C@@H]1OC(=O)C(O)=C1O\n2\t\tc1ccccc1\n",
            encoding="utf-8",
        )
        assert probe_cutwidth.load_smiles(tsv, limit=None, smiles_col="2") == [
            "OC[C@H](O)[C@@H]1OC(=O)C(O)=C1O",
            "c1ccccc1",
        ]

    def test_smi_gz_limit_zero_skip_header_and_error_handling(self, tmp_path: Path) -> None:
        sgz = tmp_path / "mols.smi.gz"
        with gzip.open(sgz, "wt", encoding="utf-8") as f:
            f.write("SMILES\tMOL_ID\nCCO\tid_01\nc1ccccc1\tid_02\n")
        assert probe_cutwidth.load_smiles(sgz, limit=None, smiles_col="SMILES") == [
            "CCO",
            "c1ccccc1",
        ]
        assert probe_cutwidth.load_smiles(sgz, limit=0, smiles_col="SMILES") == []
        assert (
            list(
                probe_cutwidth.iter_smiles_chunks(
                    [sgz], limit=0, chunk_size=10, smiles_col="SMILES"
                )
            )
            == []
        )

        csv_p = tmp_path / "mols.csv"
        csv_p.write_text("SMILES,ID\nCCO,1\n", encoding="utf-8")
        got = probe_dialects._load_corpus_cases([csv_p], "0", None, 42, False, skip_header=True)
        assert [c.smiles for c in got] == ["CCO"]
        assert probe_dialects._load_corpus_cases([csv_p], "0", 0, 42, False) == []

        tsv = tmp_path / "tab.txt"
        tsv.write_text("1\tCCO\n2\tc1ccccc1\n", encoding="utf-8")
        assert probe_cutwidth.load_smiles(tsv, limit=None, smiles_col="1", delimiter="\\t") == [
            "CCO",
            "c1ccccc1",
        ]

        upper_gz = tmp_path / "MOLS.SMI.GZ"
        with gzip.open(upper_gz, "wt", encoding="utf-8") as f:
            f.write("SMILES\tID\nCCO\t1\nc1ccccc1\t2\n")
        assert probe_cutwidth.load_smiles(upper_gz, limit=None, smiles_col="SMILES") == [
            "CCO",
            "c1ccccc1",
        ]
        got_u = probe_dialects._load_corpus_cases([upper_gz], "SMILES", None, 42, False)
        assert [c.smiles for c in got_u] == ["CCO", "c1ccccc1"]

        missing = tmp_path / "does_not_exist.smi"
        with pytest.raises(FileNotFoundError):
            probe_cutwidth.load_smiles(missing, limit=None)
        with pytest.raises(FileNotFoundError):
            list(probe_cutwidth.iter_smiles_chunks([missing], limit=None, chunk_size=10))
        with pytest.raises(ValueError, match="chunk_size must be >= 1"):
            list(probe_cutwidth.iter_smiles_chunks(None, limit=None, chunk_size=0))

        sup_csv = tmp_path / "sup.csv"
        sup_csv.write_text("id,²\n1,CCO\n", encoding="utf-8")
        assert probe_cutwidth.load_smiles(sup_csv, limit=None, smiles_col="²") == ["CCO"]

    def test_utf8_bom_stripped(self, tmp_path: Path) -> None:
        bom_csv = tmp_path / "bom.csv"
        bom_csv.write_bytes(b"\xef\xbb\xbfSMILES,ID\nCCO,1\n")
        assert probe_cutwidth.load_smiles(bom_csv, limit=None, smiles_col="SMILES") == ["CCO"]
        got_csv = probe_dialects._load_corpus_cases([bom_csv], "SMILES", None, 42, False)
        assert [c.smiles for c in got_csv] == ["CCO"]

        bom_smi = tmp_path / "bom.smi"
        bom_smi.write_bytes(b"\xef\xbb\xbfCCO\nc1ccccc1\n")
        assert probe_cutwidth.load_smiles(bom_smi, limit=None) == ["CCO", "c1ccccc1"]
        got_smi = probe_dialects._load_corpus_cases([bom_smi], "0", None, 42, False)
        assert [c.smiles for c in got_smi] == ["CCO", "c1ccccc1"]


class TestDialectHelpers:
    def test_hill_formula_isotope_wildcard_and_inchi_diff(self, tmp_path: Path) -> None:
        assert probe_dialects._hill_formula({"O": 1, "H": 6, "C": 2}) == "C2H6O"
        assert probe_dialects._hill_formula({"O": 3, "N": 1}) == "NO3"
        assert probe_dialects._normalize_formula_string("C2H5O-") == "C2H5O"
        assert probe_dialects._normalize_formula_string("SO4--") == "O4S"
        assert probe_dialects._normalize_formula_string("Ca++") == "Ca"
        assert probe_dialects._normalize_formula_string("ClH.Na") == "ClHNa"
        assert probe_dialects._normalize_formula_string("2CH4") == "C2H8"
        assert probe_dialects._normalize_formula_string("NH4+.Cl-") == "ClH4N"
        assert probe_dialects._normalize_formula_string("[13C]H4") == "CH4"
        assert probe_dialects._normalize_formula_string("[13C]H4O") == "CH4O"
        assert probe_dialects._normalize_formula_string("C*H3O-") == "CH3*O"
        assert probe_dialects._normalize_formula_string("*C[O-]") is not None

        assert (
            probe_dialects._inchi_layer_diff(
                ["InChI=1S/C4H6/c1-2-4-3-1/h1-2H,3-4H2", "InChI=1S/C4H8/c1-2-4-3-1/h1-4H2"]
            )
            == "formula"
        )
        assert (
            probe_dialects._inchi_layer_diff(
                ["InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "InChI=1S/C2H6O/c1-3-2/h1-2H3"]
            )
            == "connectivity(/c)"
        )
        assert (
            probe_dialects._inchi_layer_diff(["InChI=1S/H2O/h1H2/i/hD", "InChI=1S/H2O/h1H2"])
            == "isotope(/i)"
        )
        fuzz_20 = probe_dialects.generate_fuzz_cases(20, seed=7)
        assert len(fuzz_20) == 20
        assert len({c.smiles for c in fuzz_20}) == 20

        fuzz_1000 = probe_dialects.generate_fuzz_cases(1000, seed=42)
        assert len(fuzz_1000) == 1000
        assert len({c.smiles for c in fuzz_1000}) == 1000
        alias_cases = [c for c in fuzz_1000 if c.category == "aliasing_reuse"]
        balanced_alias = sum(1 for c in alias_cases if parse_smiles(c.smiles).ring_balance_ok)
        assert balanced_alias > len(alias_cases) * 0.5
        assert any("-0" in c.smiles for c in probe_dialects.CURATED_CASES)
        assert any("@" in c.smiles for c in probe_dialects.CURATED_CASES)
        assert len(probe_dialects.CURATED_CASES) == 105
        assert len({c.name for c in probe_dialects.CURATED_CASES}) == 105
        assert len({c.smiles for c in probe_dialects.CURATED_CASES}) == 105
        assert any("-0" in c.smiles for c in fuzz_1000)
        assert any("@" in c.smiles for c in fuzz_1000)

        tsv = tmp_path / "sample.tsv"
        tsv.write_text("id\tsmiles\n1\tCCO\n2\tc1ccccc1\n", encoding="utf-8")
        got = probe_dialects._load_corpus_cases([tsv], "smiles", None, 42, False)
        assert [c.smiles for c in got] == ["CCO", "c1ccccc1"]

        smi_f = tmp_path / "sample.smi"
        smi_f.write_text("CCO\n", encoding="utf-8")
        with pytest.raises(ValueError, match="not found in header"):
            probe_dialects._load_corpus_cases([smi_f], "smiles", None, 42, False)

        dat_f = tmp_path / "sample.dat"
        dat_f.write_text("CCO\n", encoding="utf-8")
        with pytest.raises(ValueError, match="delimited file"):
            probe_dialects._load_corpus_cases([dat_f], "smiles", None, 42, False)

        semi_f = tmp_path / "sample.psv"
        semi_f.write_text("id;smiles\n1;CCO\n2;c1ccccc1\n", encoding="utf-8")
        got_semi = probe_dialects._load_corpus_cases(
            [semi_f], "smiles", None, 42, False, delimiter=";"
        )
        assert [c.smiles for c in got_semi] == ["CCO", "c1ccccc1"]

    def test_probe_dialects_cli_delimiter_and_probe_mask_empty_slice(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        monkeypatch.setattr(sys, "argv", ["probe_mask.py", "--limit", "0", "--rollouts", "0"])
        probe_mask.main()
        mask_out = capsys.readouterr().out
        assert "0.00%" in mask_out
        assert "100.00%" not in mask_out

        semi_f = tmp_path / "cli.txt"
        semi_f.write_text("id;smiles\n1;CCO\n2;C[C@H](F)Cl\n", encoding="utf-8")
        json_out = tmp_path / "out" / "summary.json"
        monkeypatch.setattr(
            sys,
            "argv",
            [
                "probe_dialects.py",
                "--input",
                str(semi_f),
                "--smiles-col",
                "smiles",
                "--delimiter",
                ";",
                "--toolkits",
                "rdkit",
                "--json-out",
                str(json_out),
            ],
        )
        probe_dialects.main()
        dialects_out = capsys.readouterr().out
        assert "n=2" in dialects_out
        if "Molecules with '@'/'@@'" in dialects_out:
            assert "1 / 2" in dialects_out
        payload = json.loads(json_out.read_text(encoding="utf-8"))
        assert payload["n"] == 2
        assert payload["chiral_total"] == 1
        assert "formula_div_records" in payload
        assert "inchi_div_records" in payload
        assert "pairwise_disagree" in payload


class TestFigures:
    @pytest.mark.parametrize(
        "name",
        [
            "chomsky_smiles_map.svg",
            "treewidth_and_theta.svg",
            "toolkit_divergences.svg",
            "working_memory_corpora.svg",
            "mask_rollouts.svg",
            "traversal_2d_comparison.svg",
        ],
    )
    def test_generated_svgs_are_well_formed_xml(self, name: str) -> None:
        fig_dir = Path(__file__).resolve().parent.parent / "docs" / "figures"
        path = fig_dir / name
        assert path.exists(), f"Missing figure: {path}"
        root = ET.parse(path).getroot()
        assert root.tag.endswith("svg")
