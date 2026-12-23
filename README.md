# smiles-grammar

[![CI](https://github.com/hunter-heidenreich/smiles-grammar/actions/workflows/ci.yml/badge.svg)](https://github.com/hunter-heidenreich/smiles-grammar/actions/workflows/ci.yml)
[![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Dependencies: zero runtime](https://img.shields.io/badge/dependencies-zero%20runtime-brightgreen.svg)](pyproject.toml)
[![Blog post](https://img.shields.io/badge/blog-Is%20SMILES%20Context--Free%3F-0f766e.svg)](https://hunterheidenreich.com/posts/is-smiles-context-free/)

Executable OpenSMILES parser, greedy low-cutwidth DFS linearizer, factorized incremental token mask, and cross-toolkit differential probe. Zero runtime dependencies (Python 3.12+), built as the companion codebase for [**Is SMILES Context-Free? SMILES in the Chomsky Hierarchy**](https://hunterheidenreich.com/posts/is-smiles-context-free/).

With fixed $k = 100$ ring-closure slots, OpenSMILES sits inside **DCFL**, but flattening all 100 slots into one grammar or automaton blows up as $2^{\Omega(k)}$ ($\approx 8^{100}$ states). This repository implements the compact factorized alternative and tests three empirical questions across **177.6M molecules** and **seven independent SMILES parsers**.

<p align="center">
  <img src="docs/figures/chomsky_smiles_map.svg" alt="Chomsky memory ladder mapped to the 3-tier OpenSMILES validity boundary" width="820">
</p>

## Quick Python Usage

```python
from smiles_grammar import (
    KEKULE_VOCAB,
    IncrementalSmilesMask,
    parse_smiles,
    serialize_min_cutwidth,
    working_memory_metrics,
)

smi = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"  # caffeine
res = parse_smiles(smi)
wm = working_memory_metrics(smi)
print(res.all_ok, wm.max_open_rings, wm.max_branch_depth, wm.max_ring_span_atoms)
# True 2 2 7

low_cut = serialize_min_cutwidth(res.graph)
print(low_cut, working_memory_metrics(low_cut).max_branch_depth)
# CN1C=NC2=C1C(=O)N(C)C(=O)N2C 1

mask = IncrementalSmilesMask(vocab=KEKULE_VOCAB)
for tok in ("C", "N", "1", "C", "=", "N", "C", "2"):
    assert mask.step(tok)
allowed = mask.valid_next_tokens(max_remaining_tokens=4)
print(f"{len(allowed)} of {len(KEKULE_VOCAB)} tokens allowed")
# 16 of 45 tokens allowed
```

## Key Findings

Complete tables, histograms, and witness SMILES live in [`docs/results.md`](docs/results.md). Additional standalone figures: [`treewidth_and_theta.svg`](docs/figures/treewidth_and_theta.svg) and [`traversal_2d_comparison.svg`](docs/figures/traversal_2d_comparison.svg).

### 1. Seven-toolkit dialect & differential audit (`scripts/probe_dialects.py`)

Compares the baseline OpenSMILES validator (`ref`) against `rdkit`, `openbabel-wheel`, `epam-indigo`, `chython`, `pysmiles`, `selfies` (`strict=False`), and Node.js `openchemlib` on `n = 105` curated edge cases, `n = 1,000` unique template fuzz inputs, full `CycPeptMPDB` (`n = 7,451`), and five real-corpus random samples (`n = 10,000` each).

- **Chython `3.9` (3D stereo policy split):** differs from drawn-parity InChI `/t` (`/m`-normalized) on **3.88%** solo of chiral COCONUT natural products (`296/7,629`; total `/t` div `299/7,629 = 3.92%` across all four InChI toolkits), **10.76%** (`182/1,691`) of chiral PubChem `k_eff >= 8` cages, and **3.18%** (`68/2,139`) of chiral PubChem stride-100K entries. Root-cause audit shows this is intentional 3D coupled-bridgehead realizability validation (`284/285` COCONUT, `53/53` PubChem stride, `192/193` PubChem tail diffs; logged in `mol.log` as `stereo:bridgehead-unrealisable`). The featured COCONUT witness fails RDKit 3D ETKDG embedding (`EmbedMolecule == -1`).
- **Indigo `1.49.0` (corrected harness):** using Indigo's `checkBadValence()` + `grossFormula()` API instead of calling `countImplicitHydrogens()` on aromatized molecules, CycPeptMPDB (`n = 7,451`) drops from `239` errors to **`0/7,451`** (`100.0%` accept; only PySMILES rejects `9`). GDB-17 retains `1/10,000` (`Cc1ccc2nc(ncc2=N)ncc[nH]c1O`) under default `dearomatize-verification=True` (passes when set to `False`).
- **Valid-input silent bugs:** **RDKit `2026.9.3`** inverts 3-coordinate lone-pair stereocenters (`[S@@+]`/`[O-]`, `[N@@]`, sulfoniums, phosphines) when a ring-closure digit sits on the stereocenter; **OpenBabel `3.1.1.23`** parses `[C+0]`, `[N+0]`, `[O+0]`, `[P+0]`, and `[CH3+0]` as `+1`, and `[C-0]` as `-1`; **OpenChemLib `9.26.0`** drops H on `[HH]`/`[2HH]` and adds H on `[Al]`/`[AlH0]` (note: `+0`/`-0` H-drop is intentional SMARTS query-feature mode); **PySMILES `2.1.1`** adds a spurious H to heterofullerene `C59S` (`C59HS`).
- **Mismatched ring closures** (`C-1CCC=1`) split silently (`C4H8` vs `C4H6` vs reject); `C/1CCCCCCC/C=C/1` splits 3 ways on `/b` (`/b2-1-`, `/b2-1+`, dropped).
- **`tmQMg` (`n = 10,000`, naive `->`/`<-` to `-` substitution):** toolkits disagree on accept/reject for `9,876/10,000` (`98.8%`), formula for `3,652/10,000` (`36.5%`), and InChI for `6,770/10,000` (`67.7%`). Naive string replacement preserves 2D coordination-graph topology for `probe_cutwidth.py` without adjusting L-type donor covalent valence or charges, which drives part of the downstream dialect split (RDKit rejects `62.1%`).

<p align="center">
  <img src="docs/figures/toolkit_divergences.svg" alt="Accept rates and silent formula or InChI divergences across seven SMILES parsers" width="820">
</p>

### 2. Working-memory spectrum (`scripts/probe_cutwidth.py`)

Measures peak open ring labels (`k_eff`), max parenthesis nesting (`d_max`), and ring-closure atom span across **177.6M scanned molecules** and **2.68M full re-serializations** (`0` `min_cutwidth` failures, syntax and ring-balance verified).

- **PubChem (`n = 125,092,067`):** `fast-scan` parses `100.0000%` in `84.72s` (`1.48M mol/s` on 12 cores). `99.9%` use `<= 5` open rings; global maxima are `k_eff = 68`, `d_max = 132`, `span = 543`.
- **GDB-17 50M (`n = 50,000,000`, ChemAxon JChem canonical):** `fast-scan` parses `100.0000%` in `21.24s` (`2.35M mol/s`). On stride-100K (`n = 100,000`), `input` averages `k_eff = 1.81` (vs `1.88` random DFS, `1.69` `min_cutwidth`) despite `mean k_eff / num_atoms = 0.1107` (nearly 2x PubChem's `0.0564`).
- **Canonicalizers differ:** GuacaMol v1 (`n = 1,591,378`, RDKit canonical) averages `k_eff = 2.58` and `span = 18.87` (looser than random DFS at `2.14` / `15.43`), whereas OpenEye OEChem (PubChem) and ChemAxon JChem (GDB-17) start tighter than random DFS. `min_cutwidth` cuts `k_eff >= 5` by **95.9%** on GuacaMol, **94.9%** on GDB-17 stride-100K, **86.9%** on COCONUT, and **58.7%** on PubChem stride-100K, capping `d_max` at `2` to `5`.
- **Extreme tail:** on PubChem `k_eff >= 8` (`n = 21,847`), random DFS exhausts all 100 labels on `35` to `38` molecules; `min_cutwidth` records `0` failures (`k_eff` mean `11.89 -> 8.22`, improved on `86.57%`).

<p align="center">
  <img src="docs/figures/working_memory_corpora.svg" alt="Effective working memory by traversal order across seven real corpora" width="820">
</p>

### 3. Factorized incremental masking (`scripts/probe_mask.py`)

Replaces the flattened $8^{100}$ automaton with compact factorized state (`syntax`, `ring_balance`, `simple_graph`, `valence`, and an admissible closing-budget lower bound).

- Naive `O(|V|)` replay over a **53-token atom-level vocabulary** (`45` tokens in Kekulé mode) runs at **`0.0167 ms/token`** (~60k tok/s) with `0` constraint-layer rejections across `232,637` GuacaMol steps (`+valence`, `14.11%` pruned).
- On `10,000` strictly uniform random rollouts (`max_len = 30`, `p_stop = 0.25`), switching from aromatic lowercase tokens (**`2.3%`** `all_ok`) to **Kekulé mode** reaches **`98.9%` `all_ok`** (vs **`0.0%`** unconstrained).

<p align="center">
  <img src="docs/figures/mask_rollouts.svg" alt="Uniform random rollout validity across incremental mask layers in aromatic vs Kekule mode" width="820">
</p>

## Quickstart

Requires [`uv`](https://docs.astral.sh/uv/) and Python 3.12+. When no input file is supplied, `probe_cutwidth.py` and `probe_mask.py` run on a built-in 15-molecule sample.

```bash
# Install core (add --extra dev, --extra toolkits, or --all-extras as needed)
uv sync

# Run unit, property, stateful, and exact-oracle tests (295 tests)
uv run --extra dev pytest -n auto
uv run --extra dev pytest -n auto --hypothesis-profile=deep

# Lint and format check
uv run --extra dev ruff check . && uv run --extra dev ruff format --check .

# Smoke-test all three probes and regenerate SVGs into docs/figures/
uv run python scripts/probe_cutwidth.py
uv run python scripts/probe_mask.py --limit 5000 --rollouts 10000
uv run --extra toolkits python scripts/probe_dialects.py
uv run --extra toolkits python scripts/probe_dialects.py --fuzz 1000 --seed 42
uv run python scripts/make_figures.py
```

<details>
<summary><b>Reproducing full multi-corpus runs and data sources</b></summary>

Downloaded datasets are gitignored under `data/`. Public sources:

- **PubChem (`CID-SMILES.gz`):** `https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-SMILES.gz` (2026-12-18 dump, 125,092,067 compounds, tab-separated column 1).
- **GDB-17 50M subset:** `https://zenodo.org/records/5172018` (`GDB17.50000000.smi.gz`, 50,000,000 constitutional small molecules, ChemAxon JChem canonical; Ruddigkeit et al. 2012, `https://doi.org/10.1021/ci300415d`).
- **COCONUT:** `https://coconut.naturalproducts.net/download` (2026-12 lite CSV, 738,793 entries, `canonical_smiles`).
- **CycPeptMPDB:** `https://doi.org/10.1021/acs.jcim.2c01573` (`CycPeptMPDB_Peptide_All.csv`, 7,451 cyclic peptides, `SMILES`).
- **tmQMg:** `https://github.com/uiocompcat/tmQMg` (`data/tmQMg_properties_and_targets.csv`, 73,443 non-empty SMILES, `smiles`).
- **GuacaMol v1:** `https://github.com/BenevolentAI/guacamol` (train + test + valid splits, 1,591,378 drug-like molecules).
- **ChEMBL:** `https://www.ebi.ac.uk/chembl/` (47,464 extracted ring systems, one SMILES per line).

Optional Node.js OpenChemLib helper (uses the pinned lockfile `tools/ocl/package-lock.json`):

```bash
npm --prefix tools/ocl ci --no-audit --no-fund
```

Full-corpus commands:

```bash
# PubChem 125.1M census + k_eff >= 8 tail (n=21,847)
# (use --tail-k 8 --tail-d 8 to dump the 850,789 union of k_eff >= 8 or d_max >= 8)
uv run python scripts/probe_cutwidth.py --mode fast-scan --workers 0 --chunk-size 16384 \
  --smiles-col 1 --dump-tail data/pubchem_tail_k8.smi --tail-k 8 --tail-d 9999 \
  --input data/CID-SMILES.gz

# Stride-100K slices: PubChem `awk 'NR % 1200 == 1'` (n=104,244), GDB-17 `awk 'NR % 500 == 1'` (n=100,000)
uv run python scripts/probe_cutwidth.py --mode full --workers 0 \
  --smiles-col canonical_smiles --input data/coconut/coconut_csv_lite-12-2026.csv
uv run python scripts/probe_cutwidth.py --mode full --workers 0 \
  --smiles-col SMILES --input data/CycPeptMPDB_Peptide_All.csv

# Build data/tmqmg_nodative.smi from raw tmQMg CSV (replaces -> and <- with -)
python3 -c "import csv; r = csv.DictReader(open('data/tmQMg_properties_and_targets.csv')); open('data/tmqmg_nodative.smi', 'w').write('\n'.join(row['smiles'].strip().replace('->', '-').replace('<-', '-') for row in r if row['smiles'].strip()) + '\n')"
uv run python scripts/probe_cutwidth.py --mode fast-scan --workers 0 \
  --smiles-col smiles --input data/tmQMg_properties_and_targets.csv

# GuacaMol mask replay + uniform rollout demo
uv run python scripts/probe_mask.py --input data/guacamol_v1_train.smiles --limit 5000 --rollouts 10000

# Real-corpus differential audit (n=10,000 random sample)
uv run --extra toolkits python scripts/probe_dialects.py \
  --input data/coconut/coconut_csv_lite-12-2026.csv \
  --smiles-col canonical_smiles --limit 10000 --sample --seed 42
```

</details>

## Repository Layout

| Path | Contents |
|---|---|
| `src/smiles_grammar/types.py` | `Atom`, `Bond`, `MolecularGraph`, `WorkingMemoryMetrics`, `FastScanResult`, `ParseResult` |
| `src/smiles_grammar/chemistry.py` | Elements, bond helpers, charge-aware valence caps, `check_valence()` |
| `src/smiles_grammar/kekule.py` | Tarjan aromatic bridge demotion, allowed Kekulé degrees, exact backtracking solver |
| `src/smiles_grammar/grammar.py` | Apodaca-style LL(1) OpenSMILES parser and zero-allocation `fast_scan_smiles()` |
| `src/smiles_grammar/isomorphism.py` | 1-WL color refinement and connected-frontier isomorphism (`graphs_isomorphic_by_map()`) |
| `src/smiles_grammar/linearize.py` | 2D-graph DFS serializers (`canonical_order`, `random`, greedy `min_cutwidth`) and `roundtrip_ok()` |
| `src/smiles_grammar/budget.py` | Admissible closing-budget lower bounds for `IncrementalSmilesMask` |
| `src/smiles_grammar/mask.py` | Factorized left-to-right `IncrementalSmilesMask`, tokenizer, Kekulé mode, atomic subword API |
| `scripts/` | `probe_cutwidth.py`, `probe_mask.py`, `probe_dialects.py`, `make_figures.py` |
| `tools/ocl/` | Optional Node.js batch wrapper for OpenChemLib |
| `docs/` | [`results.md`](docs/results.md) (recorded outputs) and `figures/` (6 standalone SVGs) |
| `tests/` | Module-aligned `pytest` + Hypothesis suite (295 tests; `fast`/`default`/`deep` profiles + exact oracles) |

*Scope note: the core library operates on 2D molecular graphs and atom-level vocabularies. It checks `@`/`@@` and `/`/`\` syntactically without 3D stereochemical recomputation; large BPE vocabularies (4K to 32K tokens) would benefit from trie or mask caching on top of `allows_subword` / `step_subword`.*

## Citation

GitHub's **Cite this repository** button reads [`CITATION.cff`](CITATION.cff). If you reference the post or codebase:

```bibtex
@misc{heidenreich2026smilesgrammarpost,
  title  = {Is {SMILES} Context-Free? {SMILES} in the {Chomsky} Hierarchy},
  author = {Heidenreich, Hunter},
  year   = {2026},
  month  = dec,
  url    = {https://hunterheidenreich.com/posts/is-smiles-context-free/}
}

@software{heidenreich2026smilesgrammarcode,
  title   = {smiles-grammar: Executable {OpenSMILES} Grammar, Low-Cutwidth
             Linearizer, Factorized Incremental Mask, and Empirical Probes},
  author  = {Heidenreich, Hunter},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/hunter-heidenreich/smiles-grammar},
  license = {MIT}
}
```

## License

[MIT](LICENSE)
