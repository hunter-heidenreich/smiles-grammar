# smiles-grammar

Executable OpenSMILES parser, low-cutwidth DFS linearizer, factorized incremental token mask, and cross-toolkit differential probe. Companion repository for [Is SMILES Context-Free? SMILES in the Chomsky Hierarchy](https://hunterheidenreich.com/posts/is-smiles-context-free/).

A SMILES string flattens a 2D molecular graph into 1D text. This repository runs three empirical probes on that flattening using a zero-dependency Python 3.12+ core (plus optional cheminformatics toolkits for differential auditing):

1. **Dialect and differential fuzzing (`scripts/probe_dialects.py`):** Compares a baseline OpenSMILES validator (`ref`) against seven independent parsers (`rdkit`, `openbabel-wheel`, `epam-indigo`, `chython`, `pysmiles`, `selfies`, and Node.js `openchemlib`) on curated edge cases, unique template-generated fuzz inputs, and real corpora.
2. **Working-memory spectrum (`scripts/probe_cutwidth.py`):** Measures peak simultaneous open ring labels (`k_eff`), maximum branch depth (`d_max`), and ring-closure atom-index span across input order, random DFS, and a greedy `min_cutwidth` DFS heuristic. Includes a zero-graph-allocation `--mode fast-scan` census scanner (~1.48M mol/s on 12 cores).
3. **Factorized incremental masking (`scripts/probe_mask.py`):** Benchmarks a left-to-right token mask (`syntax`, `ring_balance`, `simple_graph`, `valence`, closing-budget lookahead, and Kekulé mode) on replay latency, pruning rate, and strictly uniform random rollouts without materializing the flattened $8^{100}$-state automaton.

## Quickstart

Everything runs through [`uv`](https://docs.astral.sh/uv/) (Python 3.12+, zero runtime dependencies for the core library, probes, and SVG figure generator). When no input file is present at `data/sample.smi`, `probe_cutwidth.py` and `probe_mask.py` fall back to a built-in 15-molecule sample.

```bash
# 0. Setup (core only; add --extra dev, --extra toolkits, or --all-extras as needed)
uv sync

# 1. Unit, property, stateful, and exact-oracle tests (use --hypothesis-profile=deep for heavy fuzzing)
uv run --extra dev pytest -n auto
uv run --extra dev pytest -n auto --hypothesis-profile=deep

# 2. Lint and format check
uv run --extra dev ruff check . && uv run --extra dev ruff format --check .

# 3. Working-memory spectrum (supports --workers, --mode fast-scan|full, CSV/TSV via --smiles-col, .gz, --dump-tail)
uv run python scripts/probe_cutwidth.py
#    (--dump-tail with --tail-k 8 --tail-d 9999 reproduces the 21,847 k_eff >= 8 tail;
#     --tail-k 8 --tail-d 8 dumps the 850,789 union of k_eff >= 8 or d_max >= 8)
uv run python scripts/probe_cutwidth.py --mode fast-scan --workers 0 --chunk-size 16384 \
  --smiles-col 1 --dump-tail data/pubchem_tail_k8.smi --tail-k 8 --tail-d 9999 \
  --input data/CID-SMILES.gz
# Stride-100K slices: PubChem `awk 'NR % 1200 == 1'` (n=104,244), GDB-17 `awk 'NR % 500 == 1'` (n=100,000)
# ChEMBL ring systems (n=47,464): extracted ring-system SMILES (one per line)
uv run python scripts/probe_cutwidth.py --mode full --workers 0 \
  --smiles-col canonical_smiles --input data/coconut/coconut_csv_lite-12-2026.csv
uv run python scripts/probe_cutwidth.py --mode full --workers 0 \
  --smiles-col SMILES --input data/CycPeptMPDB_Peptide_All.csv
# Build data/tmqmg_nodative.smi from raw tmQMg CSV (replaces -> and <- with -):
python3 -c "import csv; r = csv.DictReader(open('data/tmQMg_properties_and_targets.csv')); open('data/tmqmg_nodative.smi', 'w').write('\n'.join(row['smiles'].strip().replace('->', '-').replace('<-', '-') for row in r if row['smiles'].strip()) + '\n')"
uv run python scripts/probe_cutwidth.py --mode fast-scan --workers 0 \
  --smiles-col smiles --input data/tmQMg_properties_and_targets.csv

# 4. Mask speed benchmark and strictly uniform random rollout demo
#    (omit --input to fall back to the built-in 15-molecule sample)
uv run python scripts/probe_mask.py --input data/guacamol_v1_train.smiles --limit 5000 --rollouts 10000

# 5. Cross-toolkit dialect matrix, unique template fuzzing, and real-corpus audit
#    (--extra toolkits installs rdkit, openbabel-wheel, epam.indigo, chython, pysmiles, selfies;
#     optional Node.js openchemlib lives under tools/ocl/)
uv run python scripts/probe_dialects.py
uv run --extra toolkits python scripts/probe_dialects.py
uv run --extra toolkits python scripts/probe_dialects.py --fuzz 1000 --seed 42
uv run --extra toolkits python scripts/probe_dialects.py \
  --input data/coconut/coconut_csv_lite-12-2026.csv \
  --smiles-col canonical_smiles --limit 10000 --sample --seed 42

# 6. Regenerate standalone SVG figures into docs/figures/
uv run python scripts/make_figures.py
```

## Optional OpenChemLib helper

To include OpenChemLib alongside the six Python toolkits in `probe_dialects.py`:

```bash
npm --prefix tools/ocl ci --no-audit --no-fund
```

## Data sources

Downloaded datasets are gitignored under `data/`. Reproducing the multi-corpus numbers in [`docs/results.md`](docs/results.md) uses these public sources:

- **PubChem (`CID-SMILES.gz`):** `https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-SMILES.gz` (2026-12-18 dump, 125,092,067 compounds, SMILES in tab-separated column 1).
- **GDB-17 50M subset:** `https://zenodo.org/records/5172018` (`GDB17.50000000.smi.gz`, 50,000,000 constitutional small molecules, ChemAxon JChem canonical; Ruddigkeit et al. 2012, `https://doi.org/10.1021/ci300415d`).
- **COCONUT:** `https://coconut.naturalproducts.net/download` (2026-12 lite CSV, 738,793 entries, `canonical_smiles`).
- **CycPeptMPDB:** `https://doi.org/10.1021/acs.jcim.2c01573` (`CycPeptMPDB_Peptide_All.csv`, 7,451 cyclic peptides, `SMILES`).
- **tmQMg:** `https://github.com/uiocompcat/tmQMg` (`data/tmQMg_properties_and_targets.csv`, 73,443 non-empty SMILES, `smiles`).
- **GuacaMol v1:** `https://github.com/BenevolentAI/guacamol` (train + test + valid splits, 1,591,378 drug-like molecules).
- **ChEMBL:** `https://www.ebi.ac.uk/chembl/` (47,464 extracted ring systems).

## Key results

Complete tables, percentile histograms, and witness SMILES live in [`docs/results.md`](docs/results.md); figures live in [`docs/figures/`](docs/figures/).

- **PubChem census (`n = 125,092,067`):** `fast-scan` parsed 100.0000% on syntax and ring balance in 84.72s (1.48M mol/s on 12 cores). 99.9% of molecules use at most 5 simultaneous open rings; overall maxima are `k_eff=68`, `d_max=132`, `span=543`, and `num_atoms=910`.
- **GDB-17 50M subset (`n = 50,000,000`, ChemAxon JChem canonical):** `fast-scan` parsed 100.0000% in 21.24s (2.35M mol/s); on stride-100K (`n=100,000`), `input` averages `k_eff=1.81` (vs. `1.88` random DFS, `1.69` `min_cutwidth`) despite `mean k_eff / num_atoms = 0.1107` (nearly 2x PubChem's `0.0564`), and `min_cutwidth` cuts `k_eff >= 5` by 94.9% (`277 -> 14`) and caps `d_max` at 2.
- **Multi-corpus `min_cutwidth` DFS (0 failures across ~2.68M re-serializations, syntax and ring-balance verified):** On GuacaMol v1 (`n=1,591,378`, RDKit canonical), `input` averages `k_eff=2.58` and `span=18.87` (looser than random DFS at `2.14` and `15.43`); `min_cutwidth` cuts `k_eff >= 5` by 95.9% (`61,782 -> 2,539`) and caps `d_max` at 3. On PubChem's standardized Compound stride-100K sample (OpenEye OEChem canonical), input already averages `k_eff=1.44` (vs. `1.41` for `min_cutwidth`), while `min_cutwidth` cuts `k_eff >= 5` by 58.7% and caps `d_max` at 5. On the PubChem `k_eff >= 8` tail (`n=21,847`), random DFS exhausts OpenSMILES's 100 concurrent ring labels on 35 to 38 molecules, while `min_cutwidth` records zero failures across all 21,847 entries (`k_eff` mean `11.89 -> 8.22`, improved on 86.57%).
- **Cross-toolkit differential audit (`n=105` curated, `n=1,000` unique template fuzz, full CycPeptMPDB `n=7,451`, five real corpora at `n=10,000` each):**
  - OpenBabel `3.1.1.23` parses `[C+0]`, `[N+0]`, `[O+0]`, `[P+0]`, and `[CH3+0]` as `+1`, and `[C-0]` as `-1`.
  - On mismatched ring closures (`C-1CCC=1`), RDKit, Chython, and OpenChemLib keep the opening bond (`C4H8`); OpenBabel keeps the closing bond (`C4H6`); Indigo, PySMILES, and SELFIES reject. On `C/1CCCCCCC/C=C/1`, Chython emits `/b2-1-`, RDKit emits `/b2-1+`, and OpenBabel drops `/b`.
  - Chython `3.9` silently drops, fabricates, or inverts tetrahedral stereochemistry (`/t`, `/m`-normalized) on **296** solo COCONUT entries (total `/t` div `299/7,629 = 3.92%` of chiral molecules, plus 1 RDKit sulfoxide inversion and 2 3-way aziridine `[N@@]` splits), **182/1,691 (10.76%)** of chiral PubChem `k_eff >= 8` cages, and **68/2,139 (3.18%)** of chiral PubChem stride-100K molecules.
  - Indigo `1.49.0` raises an implicit-H error on **239/7,451 (3.21%)** full CycPeptMPDB cyclic peptides (`200` aromatic N, `39` aromatic S) and `1/10,000` GDB-17 (`Cc1ccc2nc(ncc2=N)ncc[nH]c1O`).
  - On `tmQMg` (`n=10,000`, naive `->`/`<-` to `-` substitution), toolkits disagree on accept/reject for 9,882/10,000 (98.8%), formula for 3,632/10,000 (36.3%), and InChI for 6,715/10,000 (67.2%). Naive string replacement preserves 2D coordination-graph topology for `probe_cutwidth.py` without adjusting L-type donor covalent valence or charges, which drives part of the downstream dialect split (RDKit rejects 62.1%).
- **Incremental mask (`probe_mask.py`):** Naive `O(|V|)` replay over a 53-token atom-level vocabulary (45 tokens in Kekulé mode) runs at `0.0167 ms/token` (~60k tok/s) with zero constraint-layer rejections across 232,637 GuacaMol steps (`+valence`, 14.11% pruned; `step()` validates arbitrary OpenSMILES tokens, while `valid_next_tokens()` scores the 53-token vocabulary). On 10,000 strictly uniform random rollouts (`max_len=30`, identical `p_stop=0.25`), `kekule+val+budget` reaches 98.9% `all_ok` (vs. 2.3% with aromatic lowercase tokens and 0.0% unconstrained).

## Repository layout

- `src/smiles_grammar/`:
  - `types.py`: `Atom`, `Bond`, `MolecularGraph`, `WorkingMemoryMetrics`, `FastScanResult`, `ParseResult`.
  - `chemistry.py`: single source of truth for elements, bond helpers, charge-aware valence caps, and `check_valence()`.
  - `kekule.py`: Tarjan aromatic bridge demotion, allowed Kekulé degrees, and exact backtracking solver.
  - `grammar.py`: Apodaca-style LL(1) OpenSMILES parser and zero-allocation `fast_scan_smiles()`.
  - `isomorphism.py`: 1-WL color refinement with root individualization and connected-frontier matching (`graphs_isomorphic_by_map()`).
  - `linearize.py`: 2D-graph DFS serializers (`canonical_order`, `random`, greedy `min_cutwidth`) and `roundtrip_ok()`.
  - `budget.py`: admissible closing-budget lower bounds for `IncrementalSmilesMask`.
  - `mask.py`: factorized left-to-right `IncrementalSmilesMask`, tokenizer, Kekulé mode, and atomic subword API.
- `scripts/`: `probe_cutwidth.py`, `probe_mask.py`, `probe_dialects.py`, `make_figures.py`.
- `tools/ocl/`: optional Node.js batch wrapper for OpenChemLib.
- `docs/`: `results.md` (recorded outputs) and `figures/` (6 standalone SVGs).
- `tests/`: module-aligned `pytest` + Hypothesis suite (295 tests total) with `conftest.py` (`fast`/`default`/`deep` profiles + optional RDKit fixture), `strategies.py` (shared generators and all 16 layer subsets), `test_chemistry.py` (valence + bracket-atom/programmatic-`Atom` parity), `test_kekule.py` (aromatics, iterative ladder, exact edge-deletion bridge & $2^{|E|}$ Kekulé oracles), `test_grammar.py` (syntax, ring balance, simple graph, `fast_scan_smiles` & mask layer parity), `test_isomorphism.py` (cubic cages, 1,050-atom iterative safety, exact $|V|!$ multigraph oracle), `test_linearize.py` (*E*/*Z*, `min_cutwidth` guard, RDKit parity), `test_mask_and_budget.py` (stateful `RuleBasedStateMachine`, exact deduplicated bounded-BFS closing-budget oracle, latency/termination guards), and `test_probes.py` (loaders, BOM/gz/CLI, formula/InChI normalizers, SVG XML).

The core library operates on 2D molecular graphs and atom-level vocabularies; it checks `@`/`@@` and `/`/`\` syntactically without 3D stereochemical recomputation, and large BPE vocabularies (4K to 32K tokens) would benefit from trie or mask caching on top of the `allows_subword` / `step_subword` API.

## License

[MIT](LICENSE)
