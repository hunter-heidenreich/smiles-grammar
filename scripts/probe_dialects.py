"""Differential SMILES probe across the reference OpenSMILES parser and independent toolkits.

Supports curated edge cases (default), template-generated unique fuzzing (--fuzz N),
and real-corpus auditing (--input PATH ...). Detects:
  - accept/reject disagreements across toolkits
  - silent formula divergences (two toolkits both accept the same SMILES with different Hill formulas)
  - silent InChI divergences (among InChI-capable toolkits: RDKit, OpenBabel, Indigo, Chython)
"""

import argparse
import csv
import json
import logging
import random
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from probe_cutwidth import iter_smiles_from_file
from smiles_grammar.grammar import parse_smiles

csv.field_size_limit(10_000_000)

REPO_ROOT = Path(__file__).resolve().parent.parent
OCL_SCRIPT = REPO_ROOT / "tools" / "ocl" / "probe_ocl.mjs"
FORMULA_RE = re.compile(r"(\*|[A-Z][a-z]?)(\d*)")
INCHI_TOOLKITS = frozenset({"rdkit", "openbabel", "indigo", "chython"})
FORMULA_TOOLKITS = frozenset({"rdkit", "openbabel", "indigo", "chython", "pysmiles", "openchemlib"})


@dataclass(frozen=True, slots=True)
class EdgeCase:
    name: str
    smiles: str
    category: str


@dataclass(frozen=True, slots=True)
class ToolkitResult:
    ok: bool
    inchi: str | None = None
    formula: str | None = None
    canonical: str | None = None


CURATED_CASES: list[EdgeCase] = [
    # Label aliasing & dots
    EdgeCase("alias_percent01", "C1CCC%01", "aliasing"),
    EdgeCase("alias_percent00", "C0CCC%00", "aliasing"),
    EdgeCase("percent10_ring", "C%10CCC%10", "aliasing"),
    EdgeCase("ring_label_reuse_spiro", "C1CCCC11CCCC1", "aliasing"),
    EdgeCase("dot_ring_closure", "C1.C1", "dot_ring"),
    EdgeCase("dot_double_ring", "C=1.C1", "dot_ring"),
    EdgeCase("dot_parallel_ring", "C12.C12", "dot_ring"),
    EdgeCase("double_dot", "C..C", "dot_syntax"),
    EdgeCase("leading_dot", ".C", "dot_syntax"),
    EdgeCase("trailing_dot", "C.", "dot_syntax"),
    # Ring bond order matching & reversed mismatches
    EdgeCase("implicit_explicit_match", "C=1CCC1", "bond_match"),
    EdgeCase("explicit_single_double_mismatch", "C=1CCC-1", "bond_mismatch"),
    EdgeCase("double_single_reversed", "C-1CCC=1", "bond_mismatch"),
    EdgeCase("double_triple_mismatch", "C=1CCC#1", "bond_mismatch"),
    EdgeCase("triple_double_reversed", "C#1CCC=1", "bond_mismatch"),
    EdgeCase("double_aromatic_mismatch", "C=1CCC:1", "bond_mismatch"),
    EdgeCase("arom_double_single_mismatch", "c=1ccccc-1", "bond_mismatch"),
    # Simple-graph constraints
    EdgeCase("self_loop", "C11", "simple_graph"),
    EdgeCase("self_loop_double", "C1=C1", "simple_graph"),
    EdgeCase("parallel_ring_bonds", "C12CC12", "simple_graph"),
    EdgeCase("ring_parallel_to_chain", "C1C1", "simple_graph"),
    EdgeCase("ring_parallel_to_branch_chain", "C1(CCC)C1", "simple_graph"),
    # Unclosed / unmatched syntax & left-factoring
    EdgeCase("trailing_bond", "C=", "left_factoring"),
    EdgeCase("bond_before_empty_paren", "C=()", "left_factoring"),
    EdgeCase("bond_before_paren_atom", "C=(O)C", "left_factoring"),
    EdgeCase("bond_before_ring_only", "C=1(O)C", "left_factoring"),
    EdgeCase("unclosed_ring", "C1CC", "ring_balance"),
    EdgeCase("unclosed_paren", "C(CC", "syntax"),
    EdgeCase("empty_branch", "C()C", "syntax"),
    # Valence edge cases (including real-corpus hypervalent halogens)
    EdgeCase("pentavalent_carbon", "C(C)(C)(C)(C)C", "valence"),
    EdgeCase("hypervalent_sulfur", "CS(=O)(=O)C", "valence"),
    EdgeCase("implicit_ring_valence_overflow", "[CH2]1CCC=1", "valence"),
    EdgeCase("ring_valence_single_ok", "[CH2]1CCC-1", "valence"),
    EdgeCase("hypervalent_i3", "O1CC2=C(I1C)C=CC=C2", "valence_dialect"),
    EdgeCase("hypervalent_i5", "O=I(=O)c1ccccc1", "valence_dialect"),
    EdgeCase("perchlorate_cl7", "[O-]Cl(=O)(=O)=O", "valence_dialect"),
    EdgeCase("neutral_nitro", "CN(=O)=O", "valence_dialect"),
    EdgeCase("charged_nitro", "C[N+](=O)[O-]", "valence_dialect"),
    EdgeCase("invalid_f3", "C1=FC2=C(NC=C2)C=C1", "valence"),
    EdgeCase("invalid_nh2_pp", "C[NH2+2]([O-])[O-]", "valence"),
    # Aromaticity & kekulizability
    EdgeCase("benzene", "c1ccccc1", "aromatic"),
    EdgeCase("naphthalene", "c1ccc2ccccc2c1", "aromatic"),
    EdgeCase("pyrrole", "[nH]1cccc1", "aromatic"),
    EdgeCase("pyrrole_no_h", "n1cccc1", "aromatic"),
    EdgeCase("pyridine", "n1ccccc1", "aromatic"),
    EdgeCase("pyridone", "O=c1cccc[nH]1", "aromatic"),
    EdgeCase("biphenyl_implicit_bridge", "c1ccccc1c2ccccc2", "aromatic"),
    EdgeCase("cyclobutadiene_aromatic", "c1ccc1", "aromatic"),
    EdgeCase("cot_aromatic", "c1ccccccc1", "aromatic"),
    EdgeCase("odd_aromatic_5ring", "c1cccc1", "aromatic"),
    EdgeCase("odd_aromatic_7ring", "c1cccccc1", "aromatic"),
    EdgeCase("acyclic_aromatic_chain", "cccc", "aromatic"),
    EdgeCase("triangulene", "c1cc2cc3cccc4cc5cccc6cc(c1)c2c(c34)c56", "aromatic"),
    EdgeCase("arom_si", "c1cc[siH]c1", "aromatic_hetero"),
    EdgeCase("arom_te", "c1cc[te]c1", "aromatic_hetero"),
    EdgeCase("arom_se", "c1cc[se]c1", "aromatic_hetero"),
    EdgeCase("arom_as", "c1cc[as]c1", "aromatic_hetero"),
    EdgeCase("arom_b", "c1cc[bH]c1", "aromatic_hetero"),
    EdgeCase("arom_p", "c1cc[p]c1", "aromatic_hetero"),
    EdgeCase("arom_triple_imidazole", "c1nc#cn1", "aromatic_hetero"),
    # Bracket / syntax / dative / wildcard edge cases
    EdgeCase("charge_double_plus_sym", "[C++]", "bracket"),
    EdgeCase("charge_plus_2", "[C+2]", "bracket"),
    EdgeCase("charge_plus_0", "[C+0]", "bracket"),
    EdgeCase("charge_minus_0", "[C-0]", "bracket"),
    EdgeCase("bracket_ch0", "[CH0]", "bracket"),
    EdgeCase("isotope_zero", "[0C]", "bracket"),
    EdgeCase("h2_molecule", "[H][H]", "bracket"),
    EdgeCase("dative_bond", "C->[Fe]", "dative"),
    EdgeCase("wildcard_organic", "*C", "wildcard"),
    EdgeCase("wildcard_bracket", "[*]C", "wildcard"),
    # Tetrahedral stereochemistry
    EdgeCase("stereo_tetrahedral_simple", "C[C@H](F)Cl", "stereo"),
    EdgeCase("stereo_tetrahedral_ring", "C[C@@H]1CCCC[C@H]1O", "stereo"),
    EdgeCase(
        "stereo_bridgehead_chython",
        "C=C1C[C@@]23CC[C@H]1[C@@]2(C)CCC[C@@]3(C)CO",
        "stereo",
    ),
    # Branch-ring & dot-branch grammar
    EdgeCase("post_branch_ring_closure", "C(O)1CCC1", "branch_ring"),
    EdgeCase("dot_at_branch_start", "C(.O)C", "dot_syntax"),
    EdgeCase("dot_mid_branch", "C(C.O)C", "dot_syntax"),
    EdgeCase("percent100_lexer_collision", "C%10CC0CCC%100", "aliasing"),
    EdgeCase("parenthesized_rnum_ext", "C%(100)CCC%(100)", "aliasing"),
    # E/Z directional double-bond stereo
    EdgeCase("ez_ring_closure_valid", r"C/1CCCCCCC/C=C\1", "stereo_ez"),
    EdgeCase("ez_ring_closure_conflict", "C/1CCCCCCC/C=C/1", "stereo_ez"),
    EdgeCase("ez_branch_slash_conflict", r"F/C(\Cl)=C/Br", "stereo_ez"),
    # Chiral neighbor-order & extended stereo
    EdgeCase("chiral_post_branch_ring", "F[C@](Cl)1CCCO1", "stereo"),
    EdgeCase("stereo_leading_implicit_h", "[C@H](F)(Cl)Br", "stereo"),
    EdgeCase("stereo_explicit_bracket_h", "[H][C@](C)(F)Cl", "stereo"),
    EdgeCase("stereo_allene_al1", "CC=[C@AL1]=CC", "stereo"),
    EdgeCase("stereo_square_planar_sp1", "N[Pt@SP1](N)(Cl)Cl", "stereo"),
    # Charged, non-benzenoid, & explicit-colon aromaticity
    EdgeCase("cyclopropenone_exo_aromatic", "O=c1cc1", "aromatic"),
    EdgeCase("azulene_envelope_aromatic", "c1ccc2cccccc12", "aromatic"),
    EdgeCase("cyclopentadienyl_anion", "[cH-]1cccc1", "aromatic"),
    EdgeCase("cyclopentadienyl_no_h", "[c-]1cccc1", "aromatic"),
    EdgeCase("aliphatic_colon_bond", "C:C", "aromatic"),
    EdgeCase("biphenyl_colon_bridge", "c1ccccc1:c2ccccc2", "aromatic"),
    # Rare bonds, charges, atom maps, dative, & wildcards
    EdgeCase("quadruple_bond_dollar", "C$C", "bond"),
    EdgeCase("quadruple_bond_mo", "[Mo]$[Mo]", "bond"),
    EdgeCase("charge_triple_plus_deprecated", "[Fe+++]", "bracket"),
    EdgeCase("atom_class_zero_and_one", "[CH3:1][OH:0]", "bracket"),
    EdgeCase("atom_class_bare_bracket", "[C:1]C", "bracket"),
    EdgeCase("left_dative_bond", "C<-O", "dative"),
    EdgeCase("aromatic_wildcard", "c1cc*cc1", "wildcard"),
    # Isotopes & non-standard hydrogens
    EdgeCase("deuterium_heavy_water", "[2H]O[2H]", "isotope"),
    EdgeCase("deuterium_legacy_d", "[D]O[D]", "isotope"),
    EdgeCase("proton_chloride_pair", "[H+].[Cl-]", "bracket"),
    EdgeCase("diborane_bridging_h", "[BH2]1[H][BH2][H]1", "valence"),
    # RDKit 2026.03.5 aromaticity-drift minimal pair
    EdgeCase("drift_pair_a", "C1SCCSCC2=CC=C(S2)CSC1", "drift"),
    EdgeCase("drift_pair_b", "C12=CC=C(S1)CSCCSCCSC2", "drift"),
]


def _hill_formula(counts: dict[str, int]) -> str:
    """Format an element-count mapping as a normalized Hill-system molecular formula."""
    nonzero = {el: n for el, n in counts.items() if n > 0 and el}
    if not nonzero:
        return ""
    parts: list[str] = []
    if "C" in nonzero:
        for el in ("C", "H"):
            n = nonzero.get(el, 0)
            if n:
                parts.append(el if n == 1 else f"{el}{n}")
        rest = sorted(el for el in nonzero if el not in ("C", "H"))
    else:
        rest = sorted(nonzero)
    for el in rest:
        n = nonzero[el]
        parts.append(el if n == 1 else f"{el}{n}")
    return "".join(parts)


def _normalize_formula_string(raw: str | None) -> str | None:
    if not raw:
        return None
    s = raw.strip()
    if not s:
        return None
    counts: Counter[str] = Counter()
    for part in s.split("."):
        # Strip trailing net charge suffix per component (e.g. "NH4+.Cl-", "SO4--", "Ca++", "SO4-2").
        p = re.sub(r"(?:[+-]\d*|[+-]+)$", "", part.strip())
        # Unwrap RDKit isotope brackets such as "[13C]H4" -> "CH4".
        p = re.sub(r"\[\d*([A-Z][a-z]?|\*)\]", r"\1", p)
        if not p:
            return s
        mult_m = re.match(r"^(\d+)(.+)$", p)
        if mult_m:
            mult = int(mult_m.group(1))
            body = mult_m.group(2)
        else:
            mult = 1
            body = p
        matches = FORMULA_RE.findall(body)
        if not matches or "".join(f"{el}{cnt}" for el, cnt in matches) != body:
            return s
        for el, cnt in matches:
            counts[el] += mult * (int(cnt) if cnt else 1)
    return _hill_formula(dict(counts))


def _inchi_formula(inchi: str | None) -> str | None:
    if not inchi or not inchi.startswith("InChI="):
        return None
    parts = inchi.split("/")
    if len(parts) < 2:
        return None
    return _normalize_formula_string(parts[1])


def _inchi_layer_diff(inchis: list[str]) -> str:
    """Classify the earliest InChI layer where two or more Standard InChI strings differ."""
    if len(set(inchis)) <= 1:
        return "none"
    parsed: list[dict[str, str]] = []
    for s in inchis:
        parts = s.split("/")
        layers: dict[str, str] = {"formula": parts[1] if len(parts) > 1 else ""}
        for idx, seg in enumerate(parts[2:], start=2):
            if not seg:
                continue
            if seg[0] == "i":
                # Stop main-layer parsing so isotopic /i.../h... sublayers never overwrite /h or /t.
                layers["i"] = "/".join(parts[idx:])
                break
            layers[seg[0]] = seg
        parsed.append(layers)
    if len({d["formula"] for d in parsed}) > 1:
        return "formula"
    for key, label in (
        ("c", "connectivity(/c)"),
        ("h", "hydrogens(/h)"),
        ("q", "charge(/q)"),
        ("p", "proton(/p)"),
        ("b", "stereo_db(/b)"),
        ("t", "stereo_tet(/t)"),
        ("m", "stereo_m(/m)"),
        ("s", "stereo_s(/s)"),
        ("i", "isotope(/i)"),
    ):
        if len({d.get(key, "") for d in parsed}) > 1:
            return label
    return "other"


def _probe_rdkit_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdMolDescriptors

    RDLogger.DisableLog("rdApp.*")
    out: list[ToolkitResult] = []
    for smi in smiles_list:
        try:
            mol = Chem.MolFromSmiles(smi)
            if mol is None or mol.GetNumAtoms() == 0:
                out.append(ToolkitResult(False))
                continue
            try:
                inchi = Chem.MolToInchi(mol) or None
            except Exception:
                inchi = None
            try:
                formula = _normalize_formula_string(rdMolDescriptors.CalcMolFormula(mol))
            except Exception:
                formula = _inchi_formula(inchi)
            try:
                can = Chem.MolToSmiles(mol)
            except Exception:
                can = None
            out.append(ToolkitResult(True, inchi=inchi, formula=formula, canonical=can))
        except Exception:
            out.append(ToolkitResult(False))
    return out


def _probe_openbabel_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    from openbabel import openbabel as ob

    ob.obErrorLog.SetOutputLevel(0)
    conv_inchi = ob.OBConversion()
    conv_inchi.SetInAndOutFormats("smi", "inchi")
    conv_can = ob.OBConversion()
    conv_can.SetInAndOutFormats("smi", "can")

    out: list[ToolkitResult] = []
    for smi in smiles_list:
        try:
            mol = ob.OBMol()
            if not conv_inchi.ReadString(mol, smi) or mol.NumAtoms() == 0:
                out.append(ToolkitResult(False))
                continue
            counts: Counter[str] = Counter()
            for atom in ob.OBMolAtomIter(mol):
                sym = ob.GetSymbol(atom.GetAtomicNum())
                counts[sym] += 1
                h = atom.GetImplicitHCount()
                if h:
                    counts["H"] += h
            formula = _hill_formula(dict(counts))
            try:
                inchi = conv_inchi.WriteString(mol).strip() or None
            except Exception:
                inchi = None
            try:
                can_raw = conv_can.WriteString(mol).strip()
                can = can_raw.split()[0] if can_raw else None
            except Exception:
                can = None
            out.append(ToolkitResult(True, inchi=inchi, formula=formula, canonical=can))
        except Exception:
            out.append(ToolkitResult(False))
    return out


def _probe_indigo_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    from indigo import Indigo
    from indigo.inchi import IndigoInchi

    indigo = Indigo()
    indigo_inchi = IndigoInchi(indigo)
    out: list[ToolkitResult] = []
    for smi in smiles_list:
        try:
            mol = indigo.loadMolecule(smi)
            if mol is None or mol.countAtoms() == 0:
                out.append(ToolkitResult(False))
                continue
            counts: Counter[str] = Counter()
            for atom in mol.iterateAtoms():
                counts[atom.symbol()] += 1
                h = atom.countImplicitHydrogens()
                if h:
                    counts["H"] += h
            formula = _hill_formula(dict(counts))
            try:
                inchi = indigo_inchi.getInchi(mol) or None
            except Exception:
                inchi = None
            try:
                can = mol.canonicalSmiles()
            except Exception:
                can = None
            out.append(ToolkitResult(True, inchi=inchi, formula=formula, canonical=can))
        except Exception:
            out.append(ToolkitResult(False))
    return out


def _probe_chython_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    import chython

    out: list[ToolkitResult] = []
    for smi in smiles_list:
        try:
            mol = chython.smiles(smi)
            if len(mol) == 0:
                out.append(ToolkitResult(False))
                continue
            try:
                inchi = chython.molecule_to_inchi(mol) or None
            except Exception:
                inchi = None
            try:
                formula = _normalize_formula_string(str(mol.brutto_formula))
            except Exception:
                formula = _inchi_formula(inchi)
            try:
                can = str(mol)
            except Exception:
                can = None
            out.append(ToolkitResult(True, inchi=inchi, formula=formula, canonical=can))
        except Exception:
            out.append(ToolkitResult(False))
    return out


def _probe_pysmiles_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    import pysmiles

    logging.getLogger("pysmiles").setLevel(logging.CRITICAL)
    out: list[ToolkitResult] = []
    for smi in smiles_list:
        try:
            g = pysmiles.read_smiles(smi, explicit_hydrogen=False)
            if g.number_of_nodes() == 0:
                out.append(ToolkitResult(False))
                continue
            counts: Counter[str] = Counter()
            for _, data in g.nodes(data=True):
                el = data.get("element", "*")
                counts[el] += 1
                h = data.get("hcount", 0) or 0
                if h:
                    counts["H"] += h
            formula = _hill_formula(dict(counts))
            out.append(ToolkitResult(True, formula=formula))
        except Exception:
            out.append(ToolkitResult(False))
    return out


def _probe_selfies_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    import selfies as sf

    out: list[ToolkitResult] = []
    for smi in smiles_list:
        try:
            enc = sf.encoder(smi, strict=False)
            if not enc:
                out.append(ToolkitResult(False))
                continue
            dec = sf.decoder(enc)
            out.append(ToolkitResult(True, canonical=dec))
        except Exception:
            out.append(ToolkitResult(False))
    return out


def _probe_openchemlib_batch(smiles_list: list[str]) -> list[ToolkitResult]:
    proc = subprocess.run(
        ["node", str(OCL_SCRIPT)],
        input=json.dumps(smiles_list),
        text=True,
        capture_output=True,
        check=True,
    )
    rows = json.loads(proc.stdout)
    return [
        ToolkitResult(
            bool(r.get("ok")),
            formula=_normalize_formula_string(r.get("formula")),
            canonical=r.get("canonical"),
        )
        for r in rows
    ]


def available_toolkits() -> dict[str, Callable[[list[str]], list[ToolkitResult]]]:
    found: dict[str, Callable[[list[str]], list[ToolkitResult]]] = {}
    candidates: list[tuple[str, Callable[[list[str]], list[ToolkitResult]]]] = [
        ("rdkit", _probe_rdkit_batch),
        ("openbabel", _probe_openbabel_batch),
        ("indigo", _probe_indigo_batch),
        ("chython", _probe_chython_batch),
        ("pysmiles", _probe_pysmiles_batch),
        ("selfies", _probe_selfies_batch),
    ]
    for name, fn in candidates:
        try:
            __import__(name)
            found[name] = fn
        except ImportError:
            continue
    if (
        shutil.which("node")
        and OCL_SCRIPT.exists()
        and (OCL_SCRIPT.parent / "node_modules").exists()
    ):
        found["openchemlib"] = _probe_openchemlib_batch
    return found


def generate_fuzz_cases(n: int, seed: int) -> list[EdgeCase]:
    """Generate deduplicated template-based SMILES targeting parser dialect boundaries."""
    rng = random.Random(seed)
    cases: list[EdgeCase] = []
    seen: set[str] = set()
    bonds = ["", "-", "=", "#", ":"]
    atoms = ["C", "N", "O", "S", "P", "F", "Cl", "I"]
    chain_atoms = ["C", "N", "O"]
    arom_atoms = ["c", "n", "o", "s", "[nH]", "[siH]", "[se]", "[te]", "[bH]", "[as]", "[p]"]
    alias_pairs = [("0", "%00"), ("1", "%01"), ("2", "%02"), ("9", "%09")]
    simple_labels = ["0", "1", "2", "3", "4", "9"]
    chiral_subs = ["C", "N", "O", "F", "Cl", "Br", "I", "S", "CF", "CC", "CO"]
    categories = (
        "ring_bond_mismatch",
        "aliasing_reuse",
        "dot_ring",
        "simple_graph",
        "valence_boundary",
        "aromatic_hetero",
        "bracket_weird",
        "syntax_edge",
        "stereo_ring",
    )

    def _sample_category(cat: str) -> str:
        if cat == "ring_bond_mismatch":
            b1, b2 = rng.choice(bonds), rng.choice(bonds)
            mid_len = rng.randint(2, 5)
            mid = "".join(rng.choice(["C", "N", "O", "c"]) for _ in range(mid_len))
            return f"{rng.choice(['C', 'c', 'N'])}{b1}1{mid}{b2}1"
        if cat == "aliasing_reuse":
            mode = rng.choice(("alias_pair", "spiro_reuse", "seq_reuse"))
            if mode == "alias_pair":
                a, b = rng.choice(alias_pairs)
                if rng.random() < 0.5:
                    a, b = b, a
                b1 = rng.choice(["", "-", "="])
                b2 = rng.choice(["", "-", "="])
                mid = "".join(rng.choice(chain_atoms) for _ in range(rng.randint(2, 5)))
                head = rng.choice(chain_atoms)
                return f"{head}{b1}{a}{mid}{b2}{b}"
            l1 = rng.choice(simple_labels)
            l3 = rng.choice(simple_labels)
            if rng.random() < 0.5:
                l2 = l1
                l4 = l3
            else:
                pair_map = dict(alias_pairs)
                l2 = pair_map.get(l1, l1) if l1 in pair_map and rng.random() < 0.5 else l1
                l4 = pair_map.get(l3, l3) if l3 in pair_map and rng.random() < 0.5 else l3
            mid1 = "".join(rng.choice(["C", "N", "O"]) for _ in range(rng.randint(2, 4)))
            mid2 = "".join(rng.choice(["C", "N", "O"]) for _ in range(rng.randint(2, 4)))
            if mode == "spiro_reuse":
                return f"{rng.choice(['C', 'N'])}{l1}{mid1}{l2}{l3}{mid2}{l4}"
            return f"{rng.choice(['C', 'N'])}{l1}{mid1}{l2}{rng.choice(chain_atoms)}{l3}{mid2}{l4}"
        if cat == "dot_ring":
            b1, b2 = rng.choice(bonds), rng.choice(bonds)
            l1 = rng.choice(["1", "2", "%01"])
            prefix = "".join(
                rng.choice(["C", "N", "O", "[CH2]", "[NH]"]) for _ in range(rng.randint(1, 2))
            )
            suffix = "".join(rng.choice(["C", "N", "O"]) for _ in range(rng.randint(1, 2)))
            sep = rng.choice([".", ".."])
            return f"{prefix}{b1}{l1}{sep}{suffix}{b2}{l1}"
        if cat == "simple_graph":
            a1 = rng.choice(["C", "N", "O", "S", "P"])
            a2 = rng.choice(["C", "N", "O", "S"])
            l1 = rng.choice(["1", "2", "3"])
            l2 = rng.choice([lbl for lbl in ("1", "2", "3", "4") if lbl != l1])
            kind = rng.choice(
                ("self_loop", "two_cycle", "two_cycle_branch", "parallel", "parallel_bond")
            )
            if kind == "self_loop":
                b = rng.choice(["", "-", "=", "#"])
                return f"{a1}{l1}{b}{l1}"
            if kind == "two_cycle":
                b = rng.choice(["", "-", "="])
                return f"{a1}{l1}{b}{a2}{l1}"
            if kind == "two_cycle_branch":
                br = "".join(rng.choice(atoms) for _ in range(rng.randint(1, 3)))
                return f"{a1}{l1}({br}){a2}{l1}"
            mid = "".join(rng.choice(atoms) for _ in range(rng.randint(0, 3)))
            if kind == "parallel":
                return f"{a1}{l1}{l2}{mid}{l1}{l2}"
            b1, b2 = rng.choice(["", "-", "="]), rng.choice(["", "-", "="])
            return f"{a1}{b1}{l1}{b2}{l2}{mid}{l1}{l2}"
        if cat == "valence_boundary":
            center = rng.choice(
                ["C", "N", "O", "F", "Cl", "I", "S", "P", "[CH2]", "[CH3]", "[NH2+2]"]
            )
            deg = rng.randint(2, 6)
            branches = "".join(
                f"({rng.choice(['', '=', '#'])}{rng.choice(['C', 'O', 'F', '[O-]'])})"
                for _ in range(deg - 1)
            )
            return f"{center}{branches}{rng.choice(['C', 'O', '[O-]'])}"
        if cat == "aromatic_hetero":
            ring_len = rng.randint(4, 8)
            core = [rng.choice(arom_atoms) for _ in range(ring_len)]
            b_mid = rng.choice(["", "", "", "#", "=", "-"])
            return f"{core[0]}1{''.join(core[1 : ring_len // 2])}{b_mid}{''.join(core[ring_len // 2 :])}1"
        if cat == "bracket_weird":
            iso = rng.choice(["", "0", "13"])
            el = rng.choice(["C", "N", "O", "B", "P", "S", "Fe", "Si", "H", "*"])
            h = rng.choice(["", "H", "H0", "H1", "H2", "H3", "H4"])
            chg = rng.choice(["", "+", "-", "++", "--", "+0", "-0", "+2", "-2"])
            tail = rng.choice(["C", "=O", "->[Fe]", "<-O", ""])
            return f"[{iso}{el}{h}{chg}]{tail}"
        if cat == "syntax_edge":
            lead = rng.choice([*chain_atoms, "c", "S"])
            tail = rng.choice(["", "C", "O", "N", "F", "1", "CC"])
            br = rng.choice(["C", "O", "N", "Cl", "=O", "CC"])
            bond = rng.choice(["", "-", "=", "#"])
            digit = rng.choice(["1", "2", "%1", "%0"])
            return rng.choice(
                (
                    f"{lead}{bond if bond else '='}",
                    f"{lead}{bond}()",
                    f"{lead}{bond or '='}({br}){tail}",
                    f"{lead}{bond or '='}{digit}({br}){tail}",
                    f"{lead}{digit}C{tail}",
                    f"{lead}(C{br}{tail}",
                    f".{lead}{tail}",
                    f"{lead}{tail}.",
                    f"{lead}%{rng.choice(['', '1', 'a'])}{tail}",
                    f"{lead}->{rng.choice(chain_atoms)}{tail}",
                    f"{lead}<-{rng.choice(chain_atoms)}{tail}",
                    f"{lead}()({br}){tail}",
                )
            )
        # stereo_ring: mix E/Z ring-closure stereo and tetrahedral @/@@ centers
        if rng.random() < 0.5:
            b_s1, b_s2 = rng.choice(["/", "\\", ""]), rng.choice(["/", "\\", ""])
            r_len = rng.randint(2, 5)
            mid = "".join(rng.choice(["C", "N", "O"]) for _ in range(r_len))
            end_a = rng.choice(["C", "N"])
            return f"{rng.choice(['C', 'N'])}{b_s1}1={end_a}{b_s2}{mid}{b_s1}{end_a}={end_a}{b_s2}1"
        chir = rng.choice(["@", "@@"])
        if rng.random() < 0.5:
            s1, s2, s3, s4 = rng.sample(chiral_subs, 4)
            return f"{s1}[C{chir}]({s2})({s3}){s4}"
        chir2 = rng.choice(["@", "@@"])
        s1, s2 = rng.sample(chiral_subs, 2)
        ring_mid = "".join(rng.choice(["C", "N", "O"]) for _ in range(rng.randint(2, 4)))
        return f"{s1}[C{chir}H]1{ring_mid}[C{chir2}H]1{s2}"

    max_attempts = max(n * 50, 5000)
    attempts = 0
    while len(cases) < n and attempts < max_attempts:
        attempts += 1
        cat = categories[len(cases) % len(categories)]
        smi = _sample_category(cat)
        if smi in seen:
            continue
        seen.add(smi)
        cases.append(EdgeCase(f"fuzz_{len(cases):04d}", smi, cat))
    return cases


def _load_corpus_cases(
    paths: list[Path],
    smiles_col: str,
    limit: int | None,
    seed: int,
    sample_random: bool,
    *,
    delimiter: str | None = None,
    skip_header: bool = False,
) -> list[EdgeCase]:
    if limit is not None and limit <= 0:
        return []
    all_smiles: list[str] = []
    rng = random.Random(seed)
    seen = 0

    def _emit(smi: str) -> bool:
        nonlocal seen
        seen += 1
        if sample_random and limit is not None:
            if len(all_smiles) < limit:
                all_smiles.append(smi)
            else:
                j = rng.randrange(seen)
                if j < limit:
                    all_smiles[j] = smi
            return False
        all_smiles.append(smi)
        return limit is not None and len(all_smiles) >= limit

    for path in paths:
        for smi in iter_smiles_from_file(
            path, smiles_col=smiles_col, delimiter=delimiter, skip_header=skip_header
        ):
            if _emit(smi):
                break
        if limit is not None and not sample_random and len(all_smiles) >= limit:
            break

    return [EdgeCase(f"row_{i:04d}", s, "corpus") for i, s in enumerate(all_smiles)]


def _evaluate_cases(
    cases: list[EdgeCase],
    toolkits: dict[str, Callable[[list[str]], list[ToolkitResult]]],
    print_matrix: bool,
    max_examples: int,
    label: str,
) -> dict[str, object]:
    tk_names = sorted(toolkits)
    smiles_list = [c.smiles for c in cases]
    ref_results = [parse_smiles(s) for s in smiles_list]

    tk_matrix: dict[str, list[ToolkitResult]] = {}
    for tk in tk_names:
        tk_matrix[tk] = toolkits[tk](smiles_list)

    print(f"=== {label} (n={len(cases)}) ===")
    print(f"Installed toolkits ({len(tk_names)}): {', '.join(tk_names) if tk_names else 'none'}")
    print()

    if print_matrix:
        short = {
            "rdkit": "rdk",
            "openbabel": "ob",
            "indigo": "ind",
            "chython": "chy",
            "pysmiles": "pysm",
            "openchemlib": "ocl",
            "selfies": "sf",
        }
        header = (
            f"{'Case':<32} {'SMILES':<28} {'syn':>3} {'bal':>3} {'smp':>3} {'val':>3} {'kek':>3}"
        )
        for tk in tk_names:
            header += f" {short.get(tk, tk[:4]):>4}"
        print(header)
        print("-" * len(header))

    accept_disagree = 0
    tk_only_disagree = 0
    pairwise_disagree: Counter[tuple[str, str]] = Counter()
    formula_divs: list[tuple[str, str, str, dict[str, str]]] = []
    inchi_divs: list[tuple[str, str, str, str, dict[str, str]]] = []
    formula_cats: Counter[str] = Counter()
    inchi_layers: Counter[str] = Counter()
    accept_counts: Counter[str] = Counter()

    for i, case in enumerate(cases):
        res = ref_results[i]
        if res.all_ok:
            accept_counts["ref"] += 1
        flags = [
            res.syntax_ok,
            res.ring_balance_ok,
            res.simple_graph_ok,
            res.valence_ok,
            res.kekulizable_ok,
        ]
        line = f"{case.name:<32} {case.smiles[:28]:<28} " + " ".join(
            "  Y" if f else "  ." for f in flags
        )

        accepts: dict[str, bool] = {}
        formulas: dict[str, str] = {}
        inchis: dict[str, str] = {}

        for tk in tk_names:
            tr = tk_matrix[tk][i]
            accepts[tk] = tr.ok
            if tr.ok:
                accept_counts[tk] += 1
                if tk in FORMULA_TOOLKITS and tr.formula:
                    formulas[tk] = tr.formula
                if tk in INCHI_TOOLKITS and tr.inchi:
                    inchis[tk] = tr.inchi
            line += f" {'Y' if tr.ok else '.':>4}"

        if print_matrix:
            print(line)

        if tk_names:
            if len(set(accepts.values())) > 1:
                tk_only_disagree += 1
            if len(set(accepts.values())) > 1 or any(v != res.all_ok for v in accepts.values()):
                accept_disagree += 1
            all_acc = {"ref": res.all_ok, **accepts}
            keys = sorted(all_acc)
            for a_idx in range(len(keys)):
                for b_idx in range(a_idx + 1, len(keys)):
                    ka, kb = keys[a_idx], keys[b_idx]
                    if all_acc[ka] != all_acc[kb]:
                        pairwise_disagree[(ka, kb)] += 1
            if len(set(formulas.values())) > 1:
                formula_divs.append((case.name, case.category, case.smiles, formulas))
                formula_cats[case.category] += 1
            if len(set(inchis.values())) > 1:
                layer = _inchi_layer_diff(list(inchis.values()))
                inchi_divs.append((case.name, case.category, layer, case.smiles, inchis))
                inchi_layers[layer] += 1

    if print_matrix:
        print()

    print("Accept counts:")
    for name in ["ref", *tk_names]:
        c = accept_counts[name]
        print(f"  {name:<14} {c:5d} / {len(cases)} ({100.0 * c / max(1, len(cases)):5.1f}%)")
    print()

    if tk_names:
        print(f"Accept/reject disagreements (incl. ref): {accept_disagree} / {len(cases)}")
        print(f"Accept/reject disagreements (toolkits only): {tk_only_disagree} / {len(cases)}")
        if pairwise_disagree:
            print("Pairwise accept/reject disagreements (top 12):")
            for (ka, kb), cnt in pairwise_disagree.most_common(12):
                print(f"  {ka:<12} vs {kb:<12} {cnt:5d}")
        print()

        print(
            f"Silent FORMULA divergences (same SMILES accepted, different Hill formula): {len(formula_divs)}"
        )
        if formula_cats:
            print("  By category:", dict(formula_cats.most_common()))
        seen_patterns: set[tuple[str, tuple[tuple[str, str], ...]]] = set()
        shown = 0
        for name, cat, smi, fdict in formula_divs:
            sig = (cat, tuple(sorted(fdict.items())))
            if sig in seen_patterns and not print_matrix:
                continue
            seen_patterns.add(sig)
            if shown >= max_examples:
                break
            print(f"  [{name} | {cat}] {smi[:100]}")
            print(f"      {fdict}")
            shown += 1
        print()

        print(f"Silent InChI divergences (RDKit/OpenBabel/Indigo/Chython): {len(inchi_divs)}")
        if inchi_layers:
            print("  Earliest differing layer:", dict(inchi_layers.most_common()))
        seen_inchi: set[tuple[str, str, tuple[tuple[tuple[str, ...], str], ...]]] = set()
        shown = 0
        for name, cat, layer, smi, idict in inchi_divs:
            by_val: dict[str, list[str]] = defaultdict(list)
            for tk, val in sorted(idict.items()):
                by_val[val].append(tk)
            sig = (
                cat,
                layer,
                tuple(
                    sorted(
                        (tuple(v), k.split("/")[1] if "/" in k else k) for k, v in by_val.items()
                    )
                ),
            )
            if sig in seen_inchi and not print_matrix:
                continue
            seen_inchi.add(sig)
            if shown >= max_examples:
                break
            print(f"  [{name} | {cat} | {layer}] {smi[:100]}")
            for val, tks in by_val.items():
                print(f"      {','.join(tks)}: {val[:110]}")
            shown += 1
        print()

    chiral_total = sum(1 for s in smiles_list if "@" in s)
    chiral_t_divs = sum(
        1 for _, _, layer, smi, _ in inchi_divs if layer == "stereo_tet(/t)" and "@" in smi
    )
    if tk_names and (chiral_total > 0 or inchi_layers.get("stereo_tet(/t)", 0) > 0):
        print(
            f"Molecules with '@'/'@@': {chiral_total} / {len(cases)} "
            f"({100.0 * chiral_total / max(1, len(cases)):.1f}%)"
        )
        if chiral_total > 0 and inchi_layers.get("stereo_tet(/t)", 0) > 0:
            print(
                f"Stereo (/t) divergences on '@'/'@@' molecules: "
                f"{chiral_t_divs} / {chiral_total} ({100.0 * chiral_t_divs / chiral_total:.1f}%)"
            )
        print()

    return {
        "n": len(cases),
        "tk_names": tk_names,
        "accept_counts": dict(accept_counts),
        "accept_disagree": accept_disagree,
        "tk_only_disagree": tk_only_disagree,
        "formula_divs": len(formula_divs),
        "inchi_divs": len(inchi_divs),
        "inchi_layers": dict(inchi_layers),
        "chiral_total": chiral_total,
        "chiral_t_divs": chiral_t_divs,
        "pairwise_disagree": {
            f"{ka}|{kb}": cnt for (ka, kb), cnt in pairwise_disagree.most_common()
        },
        "formula_div_records": [
            {"name": name, "category": cat, "smiles": smi, "formulas": fdict}
            for name, cat, smi, fdict in formula_divs
        ],
        "inchi_div_records": [
            {"name": name, "category": cat, "layer": layer, "smiles": smi, "inchis": idict}
            for name, cat, layer, smi, idict in inchi_divs
        ],
    }


def _write_json_out(path: Path | None, summary: dict[str, object]) -> None:
    if path is None:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fuzz", type=int, default=0, help="Run N unique template-generated fuzz inputs."
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--input", type=Path, nargs="+", default=None, help="Audit real corpus file(s)."
    )
    parser.add_argument("--smiles-col", type=str, default="0")
    parser.add_argument("--delimiter", type=str, default=None)
    parser.add_argument(
        "--skip-header", action="store_true", help="Skip header row with numeric --smiles-col."
    )
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument(
        "--sample", action="store_true", help="Randomly sample --limit rows from --input."
    )
    parser.add_argument("--max-examples", type=int, default=15)
    parser.add_argument("--label", type=str, default=None)
    parser.add_argument(
        "--toolkits", type=str, default=None, help="Comma-separated subset of toolkits."
    )
    parser.add_argument(
        "--json-out", type=Path, default=None, help="Write structured JSON summary to PATH."
    )
    args = parser.parse_args()

    toolkits = available_toolkits()
    if args.toolkits:
        wanted = {t.strip() for t in args.toolkits.split(",") if t.strip()}
        toolkits = {k: v for k, v in toolkits.items() if k in wanted}

    if args.input:
        cases = _load_corpus_cases(
            args.input,
            args.smiles_col,
            args.limit,
            args.seed,
            args.sample,
            delimiter=args.delimiter,
            skip_header=args.skip_header,
        )
        label = args.label or f"Corpus audit ({', '.join(str(p) for p in args.input)})"
        summary = _evaluate_cases(
            cases, toolkits, print_matrix=False, max_examples=args.max_examples, label=label
        )
        _write_json_out(args.json_out, summary)
        return

    if args.fuzz > 0:
        cases = generate_fuzz_cases(args.fuzz, args.seed)
        label = args.label or f"Template fuzz (unique, seed={args.seed})"
        summary = _evaluate_cases(
            cases, toolkits, print_matrix=False, max_examples=args.max_examples, label=label
        )
        _write_json_out(args.json_out, summary)
        return

    label = args.label or "Curated edge-case matrix"
    summary = _evaluate_cases(
        CURATED_CASES, toolkits, print_matrix=True, max_examples=len(CURATED_CASES), label=label
    )
    _write_json_out(args.json_out, summary)


if __name__ == "__main__":
    main()
