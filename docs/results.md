# Recorded Probe Results

Captured December 2026 from the pure-Python core (Python 3.12+, zero runtime dependencies) plus optional `rdkit==2026.9.3` dialect comparison across seven corpora (**~177.6M molecules scanned**, **~2.68M re-serializations**, syntax and ring-balance verified):
- **PubChem `CID-SMILES.gz` (2026-12-18):** **125,092,067** standardized Compound entries (OpenEye OEChem canonical; full `fast-scan` census, `104,244` unbiased stride-100K full pass, and all `21,847` `k_eff >= 8` extreme-tail compounds)
- **GDB-17 50M random subset (Zenodo `5172018`):** **50,000,000** constitutional small molecules (ChemAxon JChem canonical; full `fast-scan` census and `100,000` stride full pass)
- **GuacaMol v1 (`train` + `test` + `valid`):** **1,591,378** full drug-like molecules
- **COCONUT (2026-12 lite CSV):** **738,793** natural products
- **tmQMg (`tmQMg_properties_and_targets.csv`):** **73,443** transition-metal complexes (raw and dative-stripped)
- **ChEMBL ring-system subset:** **47,464** ring systems
- **CycPeptMPDB (`CycPeptMPDB_Peptide_All.csv`):** **7,451** cyclic peptides

## Multi-corpus working-memory overview

| Corpus | `n` | Mode | Syntax% | Input `k_eff` (mean / max) | `min_cutwidth` `k_eff` (mean / max) | Input `d_max` (mean / max) | `min_cutwidth` `d_max` (mean / max) | Input `span` (mean / max) | `min_cutwidth` `span` (mean / max) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| PubChem (2026-12-18) | 125,092,067 | `fast-scan` | 100.0000% | 1.44 / 68 | — | 2.15 / 132 | — | 7.20 / 543 | — |
| PubChem stride-100K | 104,244 | `full` | 100.0000% | 1.44 / 28 | 1.41 / 15 | 2.15 / 33 | 1.23 / 5 | 7.18 / 299 | 7.06 / 286 |
| PubChem `k_eff >= 8` tail | 21,847 | `full` | 100.0000% | 11.89 / 68 | 8.22 / 66 | 5.45 / 78 | 1.73 / 4 | 69.89 / 543 | 49.41 / 567 |
| GDB-17 50M (Zenodo) | 50,000,000 | `fast-scan` | 100.0000% | 1.81 / 8 | — | 1.32 / 4 | — | 9.50 / 16 | — |
| GDB-17 stride-100K | 100,000 | `full` | 100.0000% | 1.81 / 6 | 1.69 / 6 | 1.32 / 4 | 1.04 / 2 | 9.49 / 16 | 7.77 / 16 |
| GuacaMol v1 (all splits) | 1,591,378 | `full` | 100.0000% | 2.58 / 12 | 1.61 / 8 | 2.19 / 11 | 1.24 / 3 | 18.87 / 74 | 7.67 / 60 |
| COCONUT (2026-12) | 738,793 | `full` | 100.0000% | 2.75 / 38 | 1.86 / 17 | 2.12 / 38 | 1.46 / 4 | 22.33 / 544 | 11.02 / 368 |
| tmQMg (raw) | 73,443 | `fast-scan` | 0.0109% | 2.00 / 6 | — | 0.88 / 2 | — | 13.50 / 46 | — |
| tmQMg (dative -> single) | 73,443 | `full` | 99.9551% | 3.66 / 16 | 2.96 / 14 | 1.89 / 7 | 1.44 / 3 | 19.27 / 70 | 12.32 / 51 |
| ChEMBL ring systems | 47,464 | `full` | 100.0000% | 2.51 / 24 | 2.16 / 20 | 1.36 / 10 | 0.58 / 3 | 13.08 / 215 | 10.54 / 186 |
| CycPeptMPDB | 7,451 | `full` | 100.0000% | 2.03 / 4 | 1.97 / 3 | 1.99 / 5 | 1.94 / 3 | 57.50 / 120 | 51.82 / 113 |

Key structural takeaway across corpora:
- **Zero `min_cutwidth` reserialization failures** across all ~2.68M re-serializations (syntax and ring-balance verified), whereas **random DFS literally exhausts OpenSMILES's 100 concurrent ring-closure labels** on 35–38 real PubChem molecules in the `k_eff >= 8` tail (35 with seed 42; 38 across chunk-shifted seeds).
- **Canonical dialect matters:** three major canonicalizers appear in these corpora: PubChem's OpenEye OEChem (`k_eff = 1.44`, tighter than random DFS `1.89`), GDB-17's ChemAxon JChem (`k_eff = 1.81`, tighter than random DFS `1.88`, even at `mean k_eff / N = 0.1107` — nearly 2x PubChem's `0.0564`), and GuacaMol's RDKit (`k_eff = 2.58`, *looser than random DFS* `2.14`). Yet `min_cutwidth` still flattens branch depth (`d_max` capped at `2–5` across every corpus) and cuts the high-`k_eff` tail sharply across all corpora (`-95.9%` on GuacaMol, `-94.9%` on GDB-17 stride-100K, `-86.9%` on COCONUT, `-58.7%` on PubChem stride-100K, `-37.2%` on tmQMg).
- **Non-OpenSMILES dialects in real chemistry:** raw tmQMg fails OpenSMILES syntax at **99.989% (73,435 / 73,443)** due to RDKit's dative-bond extension (`->`/`<-`). Upstream OpenSMILES tokenization pipelines derive conformant encodings for `tmQM` (Wadell, Bhutani, & Viswanathan 2026, `https://doi.org/10.1021/acs.jcim.5c01856`; Heidenreich 2026, `arXiv:2607.05691` §A.1, which converted dative bonds to single bonds with RDKit valence recomputation). Here, naive `->`/`<-` to `-` string substitution preserves graph topology for `probe_cutwidth.py` without L-type donor valence or charge adjustment, leaving **33** aromatic-silicon (`[si]`/`[siH-]`) syntax failures.

---

## 1. Working-memory spectrum (`probe_cutwidth.py`)

### 1a. Full drug-like molecules: all GuacaMol v1 splits (`n=1,591,378`)

**Pass 1 (`--mode fast-scan --workers 12`):**

```bash
uv run python scripts/probe_cutwidth.py --mode fast-scan --workers 12 \
  --input data/guacamol_v1_train.smiles \
          data/guacamol_v1_test.smiles \
          data/guacamol_v1_valid.smiles
```

- **Throughput:** **1,591,378 / 1,591,378 (100.0000%)** in **1.21s** (**1,320,217 mol/s**).
- **Layer failures:** `syntax=0`, `ring_balance=0`.
- **`num_atoms`:** mean `27.89`, p50 `27`, p95 `42`, p99 `51`, p99.9 `58`, max `88`.
- **Tail counts:** `k>=5: 61,782`, `k>=6: 10,407`.

**Pass 2 (`--mode full --workers 12`):**

```bash
uv run python scripts/probe_cutwidth.py --mode full --workers 12 \
  --input data/guacamol_v1_train.smiles \
          data/guacamol_v1_test.smiles \
          data/guacamol_v1_valid.smiles
```

- **Parsed:** **1,591,378 / 1,591,378 (100.0000%)** in **88.25s** (**18,032 mol/s**).
- **Layer failures:** `syntax=0`, `ring_balance=0`, `simple_graph=0`, `valence=12`, `kekulizable=3` (recorded before organic-`b` aromatic double-bond support; current code yields `kekulizable=2`; see Section 1i), `reserialize=0`.

| Metric | Traversal | Mean | p50 | p95 | p99 | p99.9 | Max |
|---|---|---:|---:|---:|---:|---:|---:|
| Peak open rings (`k_eff`) | `input` | 2.58 | 2 | 4 | 5 | 7 | 12 |
| Peak open rings (`k_eff`) | `random` | 2.14 | 2 | 4 | 5 | 6 | 11 |
| Peak open rings (`k_eff`) | `min_cutwidth` | 1.61 | 2 | 3 | 3 | 5 | 8 |
| Max branch depth (`d_max`) | `input` | 2.19 | 2 | 4 | 4 | 5 | 11 |
| Max branch depth (`d_max`) | `random` | 2.94 | 3 | 5 | 6 | 8 | 15 |
| Max branch depth (`d_max`) | `min_cutwidth` | 1.24 | 1 | 2 | 2 | 3 | 3 |
| Max ring span (atoms) | `input` | 18.87 | 18 | 34 | 42 | 51 | 74 |
| Max ring span (atoms) | `random` | 15.43 | 14 | 32 | 41 | 51 | 85 |
| Max ring span (atoms) | `min_cutwidth` | 7.67 | 7 | 14 | 22 | 36 | 60 |

**`k_eff` distribution (`n=1,591,378`):**

| Traversal | `k=0` | `k=1` | `k=2` | `k=3` | `k=4` | `k>=5` |
|---|---:|---:|---:|---:|---:|---:|
| `input` | 15,710 | 188,941 | 594,633 | 522,260 | 208,052 | 61,782 |
| `random` | 15,710 | 364,260 | 729,927 | 366,913 | 93,633 | 20,935 |
| `min_cutwidth` | 15,710 | 680,392 | 811,494 | 73,124 | 8,119 | 2,539 |

**`min_cutwidth` vs. `input` (`n=1,591,378`):**
- `k_eff`: improved **1,067,762 (67.10%)**, worsened **3,588 (0.23%)** (`k >= 5` cut by **95.9%** vs. input, **87.9%** vs. random).
- `d_max`: improved **1,082,788 (68.04%)**, worsened **17,358 (1.09%)** (max depth capped at **3** across all 1.59M molecules).
- Mean ring span dropped **59.4%** (`18.87 -> 7.67` atoms).

Top 3 before/after examples across 1.59M molecules (ranked by `d_max` then `k_eff` reduction):

```text
[1] input:        C=CCC(CC(CC(CC(CC(CC(CC(CC(CC(CC(CC(OC)C(C)=CCCCCC)OC)OC)OC)OC)OC)OC)OC)OC)OC)OC
    (k_eff=0, d_max=11, span=0)
    min_cutwidth: C=CCC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)C(C)=CCCCCC
    (k_eff=0, d_max=1, span=0)

[2] input:        C=CCC(CC(CC(CC(CC(CC(CC(CC(CC(CC(CCCCC)OC)OC)OC)OC)OC)OC)OC)OC)OC)OC
    (k_eff=0, d_max=10, span=0)
    min_cutwidth: C=CCC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CCCCC
    (k_eff=0, d_max=1, span=0)

[3] input:        C=CCC(CC(CC(CC(CC(CC(CC(CC(CC(CC(OC)C(C)=CCCCCC)OC)OC)OC)OC)OC)OC)OC)OC)OC
    (k_eff=0, d_max=10, span=0)
    min_cutwidth: C=CCC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)CC(OC)C(C)=CCCCCC
    (k_eff=0, d_max=1, span=0)
```

Representative ring-heavy example from the `valid` split (`n=79,568`):

```text
input:        CCN1CCC2(CCN(c3cncc(-c4cn(-c5cc(C(=O)N=c6cc(C(C)(C)C)o[nH]6)ccc5C)nn4)c3)C2)C1
              (k_eff=6, d_max=7, span=38)
min_cutwidth: CCN1CCC2(C1)CCN(C2)c1cncc(c1)-c1cn(nn1)-c1cc(ccc1C)C(=O)N=c1cc(o[nH]1)C(C)(C)C
              (k_eff=2, d_max=1, span=5)
```

Notice the striking baseline pattern on full drug-like molecules: **`input` SMILES is worse than even `random` DFS on both `k_eff` (2.58 vs. 2.14) and ring span (18.87 vs. 15.43)**, because canonical DFS frequently wraps entire multi-ring tails inside a single open ring and nested parentheses.

### 1b. Ring systems only: ChEMBL (`n=47,464`)

- **Parsed:** **47,464 / 47,464 (100.00%)** in 11.69s (multi-start `min_cutwidth`).
- **Layer failures:** `syntax=0`, `ring_balance=0`, `simple_graph=0`, `valence=15`, `kekulizable=0`, `reserialize=0`.

| Metric | Traversal | Mean | p50 | p95 | p99 | Max |
|---|---|---:|---:|---:|---:|---:|
| Peak open rings (`k_eff`) | `input` | 2.51 | 2 | 4 | 5 | 24 |
| Peak open rings (`k_eff`) | `random` | 2.64 | 2 | 5 | 6 | 29 |
| Peak open rings (`k_eff`) | `min_cutwidth` | 2.16 | 2 | 3 | 4 | 20 |
| Max branch depth (`d_max`) | `input` | 1.36 | 1 | 3 | 4 | 10 |
| Max branch depth (`d_max`) | `random` | 1.63 | 1 | 4 | 6 | 26 |
| Max branch depth (`d_max`) | `min_cutwidth` | 0.58 | 1 | 1 | 2 | 3 |
| Max ring span (atoms) | `input` | 13.08 | 11 | 28 | 49 | 215 |
| Max ring span (atoms) | `random` | 13.66 | 12 | 27 | 47 | 222 |
| Max ring span (atoms) | `min_cutwidth` | 10.54 | 9 | 26 | 47 | 186 |

**`k_eff` distribution:**

| Traversal | `k=0` | `k=1` | `k=2` | `k=3` | `k=4` | `k>=5` |
|---|---:|---:|---:|---:|---:|---:|
| `input` | 0 | 4,837 | 22,066 | 14,802 | 4,299 | 1,460 |
| `random` | 0 | 4,890 | 19,316 | 15,284 | 5,515 | 2,459 |
| `min_cutwidth` | 0 | 5,439 | 31,222 | 9,145 | 1,325 | 333 |

**`min_cutwidth` vs. `input` (`n=47,464`):**
- `k_eff`: improved **14,473 (30.49%)**, worsened **984 (2.07%)** (`k >= 5` cut by **77.2%** vs. input, **86.5%** vs. random).
- `d_max`: improved **29,924 (63.05%)**, worsened **143 (0.30%)**.

Top 3 before/after examples:

```text
[1] input:        C1(=O)N(CC(=O)N(CC(=O)N(CC(=O)NCCCC(=O)N(CC(=O)N(CC(=O)N(CC(=O)NCCC1)C)C)C)C)C)C
    (k_eff=1, d_max=7, span=35)
    min_cutwidth: O=C1CCCNC(=O)CN(C)C(=O)CN(C)C(=O)CN(C)C(=O)CCCNC(=O)CN(C)C(=O)CN(C)C(=O)CN1C
    (k_eff=1, d_max=1, span=39)

[2] input:        C1N(CCNCC(=O)N(CCNCC(=O)NCC(=O)N(CCN(CCN(CC(=O)N(CC(=O)NCCN(C1)C)C)C)C)C)C)C
    (k_eff=1, d_max=7, span=37)
    min_cutwidth: O=C1CNCCN(C)CCN(C)CCNC(=O)CN(C)C(=O)CN(C)CCN(C)CCN(C)C(=O)CNC(=O)CNCCN1C
    (k_eff=1, d_max=1, span=42)

[3] input:        P1(CCP(CC2=CC=C(CP(CCP(CC3=CC=C(C1)C=C3)(C)C)(C)C)C=C2)(C)C)(C)C
    (k_eff=3, d_max=6, span=22)
    min_cutwidth: CP1(C)CCP(C)(C)CC2=CC=C(C=C2)CP(C)(C)CCP(C)(C)CC2=CC=C(C1)C=C2
    (k_eff=2, d_max=1, span=28)
```

### 1c. Breakdown of the 15 ChEMBL ring-system valence flags

Strict OpenSMILES rejects 15 of 47,464 entries:
- **10 hypervalent organic-subset iodine entries (`I(III)` / `I(V)`):** accepted when `parse_smiles(..., allow_hypervalent_iodine=True)` is enabled (e.g., `O1CC2=C(I1C)C=CC=C2`, `C1(=O)C2=C(I(=O)(O1)O)C=CC=C2`).
- **5 genuinely non-standard / invalid entries:**
  - `N1[CH](=S)N(C=N1)C` (pentavalent `[CH]`)
  - `[Te+4]1[O-]CC[O-]1` (divalent `[O-]`)
  - `C1=CC=C2C(=C1)=NC=C2` (pentavalent `C`)
  - `C1=FC2=C(NC=C2)C=C1` (trivalent `F`)
  - `C1=C2=CC=NC2=CC=C1` (pentavalent `C`)

### 1d. PubChem `CID-SMILES.gz` (2026-12-18 dump, `n=125,092,067`)

**Pass 1 — Full 125.1M census (`--mode fast-scan --workers 12 --chunk-size 16384 --smiles-col 1`):**

```bash
uv run python scripts/probe_cutwidth.py --mode fast-scan --workers 12 --chunk-size 16384 \
  --smiles-col 1 --dump-tail data/pubchem_tail.smi --tail-k 8 --tail-d 8 \
  --input data/CID-SMILES.gz
```

- **Throughput:** **125,092,067 / 125,092,067 (100.0000%)** in **84.72s** (**1,476,450 mol/s**).
- **Layer failures:** `syntax=0`, `ring_balance=0`.
- **Exact histograms:**
  - `k_eff`: mean `1.44`, p50 `1`, p95 `3`, p99 `4`, p99.9 `5`, max `68`.
  - `d_max`: mean `2.15`, p50 `2`, p95 `4`, p99 `7`, p99.9 `13`, max `132`.
  - `span`: mean `7.20`, p50 `5`, p95 `18`, p99 `35`, p99.9 `72`, max `543`.
  - `num_atoms`: mean `29.88`, p50 `25`, p95 `60`, p99 `147`, p99.9 `315`, max `910`.
- **`k_eff` distribution:** `k=0: 5,917,860`, `k=1: 69,163,031`, `k=2: 41,968,292`, `k=3: 6,209,844`, `k=4: 1,370,819`, `k=5: 337,720`, `k=6: 76,599`, `k>=5: 462,221`, `k>=6: 124,501`, `k>=7: 47,902`, `k>=8: 21,847`.
- **Extreme tail dumped:** `850,789` SMILES (`k_eff >= 8` or `d_max >= 8`).
- **Tail records:**
  - Max `k_eff = 68` (`d=0`, `span=223`, `n=348`, length `1,660`): fused cage/nanotube framework.
  - Max `d_max = 132` (`k=0`, `span=0`, `n=518`, length `1,064`): linear PEG-siloxane written inside-out with 132 nested parens.
  - Max `span = 543` (`k=27`, `d=55`, `n=593`, length `1,250`): oligonucleotide chain.

**Pass 2a — Unbiased cross-CID stride-100K (`n=104,244`, every 1,200th line):**
- **Parsed:** **104,244 / 104,244 (100.0000%)** in **5.76s** (`18,085 mol/s`); `syntax=0`, `ring_balance=0`, `simple_graph=0`, `valence=67`, `kekulizable=0`, `reserialize=0`.
- **`k_eff`:** `input` mean `1.44` / max `28` (`k>=5: 392`) -> `random` mean `1.89` / max `27` (`k>=5: 2,689`) -> `min_cutwidth` mean **`1.41`** / max **`15`** (`k>=5: 162`, **-58.7%**; improved `4.09%`, worsened `2.23%`).
- **`d_max`:** `input` mean `2.15` / max `33` -> `random` mean `2.90` / max `58` -> `min_cutwidth` mean **`1.23`** / max **`5`** (improved **61.41%**, worsened `0.67%`).
- **`span`:** `input` mean `7.18` / max `299` -> `random` mean `14.30` / max `334` -> `min_cutwidth` mean **`7.06`** / max **`286`**.
- **67 valence flags audited vs. `rdkit==2026.9.3`:** **33** hypervalent `I(III)`/`I(V)` (RDKit accepts, `allow_hypervalent_iodine=True` accepts), **23** hypervalent organic-subset `Cl` (e.g. perchlorate `[O-]Cl(=O)(=O)=O`, RDKit accepts), **11** genuinely invalid (e.g. `SCl(=O)=O`, RDKit rejects).

**Pass 2b — Entire `k_eff >= 8` extreme tail (`n=21,847`, dumped via `data/pubchem_tail_k8.smi` with `--tail-k 8 --tail-d 9999`):**
- **Parsed:** **21,847 / 21,847 (100.0000%)** in **8.68s** (`2,518 mol/s`); `syntax=0`, `ring_balance=0`, `simple_graph=0`, `valence=11`, `kekulizable=0`, **`reserialize=38 (random=38, min_cutwidth=0)`**.
- **`k_eff`:** `input` mean `11.89` / p95 `26` / p99 `27` / p99.9 `46` / max `68` -> `random` mean `13.15` / p99.9 `91` / **max `100`** -> `min_cutwidth` mean **`8.22`** / p95 **`15`** / p99 **`18`** / p99.9 **`32`** / max **`66`** (improved **86.57%**, worsened `2.26%`).
- **`d_max`:** `input` mean `5.45` / p99 `26` / max `78` -> `random` mean `5.86` / p99 `18` / **max `52`** -> `min_cutwidth` mean **`1.73`** / p99 **`3`** / max **`4`** (improved **83.93%**, worsened `1.46%`).
- **`span`:** `input` mean `69.89` / max `543` -> `random` mean `78.53` / max `576` -> `min_cutwidth` mean **`49.41`** / max **`567`**.
- Example spiro-8 chain: `CCC1(CCC2(CCC3(CCC4(CCC5(CCC6(CCC7(CCC8(CCCCC8)CC7)CC6)CC5)CC4)CC3)CC2)CC1)CC` (`k_eff=8, d_max=8, span=40`) -> `CCC1(CC)CCC2(CC1)CCC1(CC2)CCC2(CC1)CCC1(CC2)CCC2(CC1)CCC1(CC2)CCC2(CC1)CCCCC2` (**`k_eff=2, d_max=1, span=7`**).

### 1e. COCONUT natural products (`2026-12` lite CSV, `n=738,793`)

- **Parsed:** **738,793 / 738,793 (100.0000%)** in **29.74s** (`24,844 mol/s`); `syntax=0`, `ring_balance=0`, `simple_graph=0`, `valence=9`, `kekulizable=0`, `reserialize=0`.
- **`k_eff`:** `input` mean `2.75` / p95 `6` / p99 `8` / p99.9 `11` / max `38` (`k>=5: 99,197`) -> `random` mean `2.44` / max `18` (`k>=5: 59,280`) -> `min_cutwidth` mean **`1.86`** / p95 **`4`** / p99 **`5`** / p99.9 **`7`** / max **`17`** (`k>=5: 12,995`, **-86.9%**; improved **53.62%**, worsened `0.30%`).
- **`d_max`:** `input` mean `2.12` / max `38` -> `random` mean `3.81` / max `56` -> `min_cutwidth` mean **`1.46`** / max **`4`** (improved **49.92%**, worsened `1.53%`).
- **`span`:** `input` mean `22.33` / max `544` -> `random` mean `18.90` / max `468` -> `min_cutwidth` mean **`11.02`** / max **`368`** (**-50.6%** mean).
- **9 valence flags audited vs. `rdkit==2026.9.3`:** **7** hypervalent `I(III)` (RDKit accepts, `allow_hypervalent_iodine=True` accepts); **2** genuinely invalid (pentavalent `[NH2+2]` and heptavalent `P(VII)`, RDKit rejects both).

### 1f. tmQMg transition-metal complexes (`n=73,443`)

- **Raw OpenSMILES (`--mode fast-scan`):** **8 / 73,443 (0.0109%)** parsed; **73,435 syntax failures** due to non-OpenSMILES dative bonds (`->` / `<-`).
- **Dative-to-single converted (`data/tmqmg_nodative.smi`, `--mode full`):** **73,410 / 73,443 (99.9551%)** parsed in **4.73s** (`15,511 mol/s`). Generated by replacing `->`/`<-` with `-` (`python3 -c "import csv; r = csv.DictReader(open('data/tmQMg_properties_and_targets.csv')); open('data/tmqmg_nodative.smi', 'w').write('\n'.join(row['smiles'].strip().replace('->', '-').replace('<-', '-') for row in r if row['smiles'].strip()) + '\n')"`), which preserves 2D graph topology without adjusting L-type donor covalent valences or charges.
  - Remaining **33** syntax failures: aromatic silicon (`[si]` / `[siH-]`).
  - `valence=49,295`, `kekulizable=38,157` (expected: transition-metal coordination exceeds organic-subset valence rules), `simple_graph=0`, `ring_balance=0`, `reserialize=0`.
  - **`k_eff`:** `input` mean `3.66` / p95 `8` / p99 `10` / p99.9 `12` / max `16` (`k>=5: 21,753`) -> `random` mean `3.59` / max `17` (`k>=5: 20,583`) -> `min_cutwidth` mean **`2.96`** / p95 **`6`** / p99 **`9`** / p99.9 **`11`** / max **`14`** (`k>=5: 13,655`, **-37.2%**; improved **52.31%**, worsened `1.57%`).
  - **`d_max`:** `input` mean `1.89` / max `7` -> `random` mean `3.00` / max `11` -> `min_cutwidth` mean **`1.44`** / max **`3`** (improved **40.92%**, worsened `3.58%`).
  - **`span`:** `input` mean `19.27` / max `70` -> `min_cutwidth` mean **`12.32`** / max **`51`**.

### 1g. CycPeptMPDB cyclic peptides (`n=7,451`)

- **Parsed:** **7,451 / 7,451 (100.0000%)** in **3.86s** (`1,930 mol/s`); **0 failures across all 6 layers**.
- **`k_eff`:** `input` mean `2.03` / max `4` (`k>=5: 0`) -> `random` mean `2.19` / max `5` -> `min_cutwidth` mean **`1.97`** / max **`3`** (improved `6.50%`, worsened **0.00%**).
- **`d_max`:** `input` mean `1.99` / max `5` -> `random` mean `8.85` / max `24` -> `min_cutwidth` mean **`1.94`** / max **`3`**.
- **`span`:** `input` mean `57.50` / max `120` -> `random` mean `44.97` / max `121` -> `min_cutwidth` mean **`51.82`** / max **`113`**.

### 1h. GDB-17 50M random subset (Zenodo `5172018`, ChemAxon JChem canonical)

**Pass 1 — Full 50M census (`--mode fast-scan --workers 12 --chunk-size 16384`):**
- **Throughput:** **50,000,000 / 50,000,000 (100.0000%)** in **21.24s** (**2,354,395 mol/s**).
- **Layer failures:** `syntax=0`, `ring_balance=0`.
- **Exact histograms:**
  - `k_eff`: mean `1.81`, p50 `2`, p95 `3`, p99 `4`, p99.9 `5`, max `8`.
  - `d_max`: mean `1.32`, p50 `1`, p95 `2`, p99 `3`, p99.9 `3`, max `4`.
  - `span`: mean `9.50`, p50 `10`, p95 `14`, p99 `15`, p99.9 `15`, max `16`.
  - `num_atoms`: mean `16.51`, p50 `17`, p95 `17`, p99 `17`, p99.9 `17`, max `18`.
- **`k_eff` distribution:** `k=0: 972,173`, `k=1: 16,700,031`, `k=2: 24,402,568`, `k=3: 6,614,194`, `k=4: 1,175,540`, `k=5: 128,709`, `k=6: 6,420`, `k>=5: 135,494`, `k>=6: 6,785`, `k>=7: 365`, `k>=8: 6`.

**Pass 2 — Unbiased stride-100K (`n=100,000`, every 500th line, `NR % 500 == 1`):**
- **Parsed:** **100,000 / 100,000 (100.0000%)** in **2.18s** (`45,828 mol/s`); **0 failures across all 6 layers**.
- **`k_eff`:** `input` mean `1.81` / max `6` (`k>=5: 277`) -> `random` mean `1.88` / max `6` (`k>=5: 318`) -> `min_cutwidth` mean **`1.69`** / max **`6`** (`k>=5: 14`, **-94.9%**; improved `11.99%`, worsened `0.11%`).
- **`d_max`:** `input` mean `1.32` / max `4` -> `random` mean `2.40` / max `6` -> `min_cutwidth` mean **`1.04`** / max **`2`** (improved `28.59%`, worsened `1.24%`).
- **`span`:** `input` mean `9.49` / max `16` -> `random` mean `9.68` / max `16` -> `min_cutwidth` mean **`7.77`** / max **`16`**.
- **Ring density (`k_eff / num_atoms`):** GDB-17 stride-100K averages **`0.1107`** (max `0.4615`, `mean N = 16.51`), nearly **2x PubChem stride-100K** (`0.0564`, `mean N = 29.90`) and above COCONUT ~100K stride (`0.0861`, `mean N = 36.23`), approaching PubChem's `k_eff >= 8` extreme tail (`0.1386`, `mean N = 111.68`). Despite compact small-ring cages, ChemAxon JChem canonicalization still averages lower `k_eff` (`1.81`) than random DFS (`1.88`).

### 1i. GuacaMol v1 valence & kekulization failure audit (`rdkit==2026.9.3`)

- **All 12/12 valence flags** are hypervalent organic-subset iodine (`I(III)`/`I(V)`), accepted by both `allow_hypervalent_iodine=True` and RDKit (`0` genuinely invalid valence entries across all 1,591,378 molecules).
- **All 3/3 kekulization flags** are accepted by RDKit:
  - Two imidazole rings containing an explicit triple bond (`c1nc#cn1`): `CCc1nc#cn1CC1CC(c2ccccc2)(c2ccccc2)C(=O)O1` and `CC(C)c1nc#cn1CC1CC(c2ccccc2)(c2ccccc2)C(=O)O1`.
  - One charged boron-containing azaborinium ring: `Cc1b[n+](C[n+]2cc(C)cc(C)c2)cc(C)c1` *(note: accepted after adding organic-`b` aromatic double-bond support, leaving only the two triple-bond imidazoles)*.

---

## 2. Factorized incremental mask (`probe_mask.py`)

### Replay latency and pruning

**ChEMBL ring systems (`--limit 5000`, 53-token vocab):**

| Layers | Steps | ms/token | tok/s | Avg allowed | Pruned % | Rejected |
|---|---:|---:|---:|---:|---:|---:|
| `syntax` | 73,356 | 0.0108 | 92,880 | 47.78 | 9.86% | 0 |
| `+ring_balance` | 73,356 | 0.0108 | 92,901 | 47.78 | 9.86% | 0 |
| `+simple_graph` | 73,356 | 0.0108 | 92,453 | 47.48 | 10.41% | 0 |
| `+valence` | 73,349 | 0.0162 | 61,647 | 45.41 | 14.32% | 1 |

**GuacaMol full drug-like molecules (`--limit 5000`, 53-token vocab):**

| Layers | Steps | ms/token | tok/s | Avg allowed | Pruned % | Rejected |
|---|---:|---:|---:|---:|---:|---:|
| `syntax` | 232,637 | 0.0114 | 88,087 | 48.70 | 8.11% | 0 |
| `+ring_balance` | 232,637 | 0.0114 | 87,555 | 48.70 | 8.11% | 0 |
| `+simple_graph` | 232,637 | 0.0116 | 86,315 | 48.54 | 8.41% | 0 |
| `+valence` | 232,637 | 0.0167 | 59,972 | 45.52 | 14.11% | 0 |

### Strictly uniform random rollout validity demo (`n=10,000` strings/layer, `max_len=30` tokens, `p_stop=0.25`)

```bash
uv run python scripts/probe_mask.py --limit 0 --rollouts 10000 --seed 42
```

*`DEFAULT_VOCAB` contains 53 atom-level tokens (20 ring labels: `0` to `9` and `%10` to `%19`); `KEKULE_VOCAB` contains 45 tokens. All seven rows sample strictly uniformly from allowed tokens with identical `min_stop_len=6`, `max_len=30`, and `p_stop=0.25`.*

| Layers | N | `syntax%` | `ring%` | `simple%` | `valence%` | `all_ok%` |
|---|---:|---:|---:|---:|---:|---:|
| `unconstrained` | 10,000 | 29.4% | 1.4% | 1.1% | 0.2% | 0.0% |
| `syntax` | 10,000 | 89.8% | 4.4% | 3.7% | 1.3% | 0.1% |
| `+ring_balance` | 10,000 | 62.6% | 5.1% | 4.2% | 1.1% | 0.1% |
| `+simple_graph` | 10,000 | 61.0% | 4.2% | 4.2% | 1.2% | 0.1% |
| `+valence` | 10,000 | 71.9% | 9.3% | 9.3% | 9.3% | 1.7% |
| `+valence+budget` | 10,000 | 98.9% | 98.8% | 98.8% | 98.8% | 2.3% |
| `kekule+val+budget` | 10,000 | 99.0% | 98.9% | 98.9% | 98.9% | 98.9% |

Note: `syntax%` dips from `89.8%` (`syntax`) to `62.6%` (`+ring_balance`) because enforcing closed rings blocks early stopping whenever any ring stays open, pushing random trajectories into the `max_len=30` cutoff where truncation leaves dangling branches or bonds. Adding the admissible branch-aware closing-budget lookahead resolves that cutoff: `kekule+val+budget` jumps from **0.0%** (`unconstrained`) to **98.9% `all_ok`** on strictly uniform random sampling (`99.0%` syntax; 1.1% remaining hits a rare multi-ring closing edge case within `max_len=30`).

Sample `kekule+val+budget` rollouts:

```text
[O-]7.[O-][CH2]6.[CH]%19(Br.O.[NH3+][CH2]P%18I)%11.[CH]%18-%19N%1167  [all_ok]
[C-]%1536.B[CH2]5.[CH2][O-].I.[CH3][NH2+]4.[CH2]%16NP3[CH]6N%15%1645  [all_ok]
[C-]C%16%10CF.[C-]#[NH+].[NH2+]Cl.FB.[NH+][CH2]1.O%19BB%16[S+]1%19%10  [all_ok]
```

---

## 3. Multi-toolkit dialect & differential fuzzing probe (`probe_dialects.py`)

Seven independent SMILES parsers installed and compared alongside the baseline OpenSMILES validator (`ref`):
- **C++:** `rdkit==2026.9.3`, `openbabel-wheel==3.1.1.23`, `epam-indigo==1.49.0`
- **Pure Python:** `chython==3.9`, `pysmiles==2.1.1`, `selfies==2.2.0` (`strict=False` round-trip)
- **Java/JS (Node.js):** `openchemlib==9.26.0` (via `tools/ocl/probe_ocl.mjs`)

Four of the seven (`rdkit`, `openbabel`, `indigo`, `chython`) generate independent Standard InChI strings; six (`rdkit`, `openbabel`, `indigo`, `chython`, `pysmiles`, `openchemlib`) report normalized Hill-system molecular formulas.

### 3a. Curated edge-case matrix (`n=105`)

```bash
uv run --extra toolkits python scripts/probe_dialects.py
```

| Parser | Accepted | Accept% |
|---|---:|---:|
| `ref` (baseline OpenSMILES) | 54 / 105 | 51.4% |
| `openbabel` (`3.1.1.23`) | 98 / 105 | 93.3% |
| `openchemlib` (`9.26.0`, Node) | 95 / 105 | 90.5% |
| `chython` (`3.9`) | 90 / 105 | 85.7% |
| `indigo` (`1.49.0`) | 75 / 105 | 71.4% |
| `rdkit` (`2026.9.3`) | 69 / 105 | 65.7% |
| `pysmiles` (`2.1.1`) | 61 / 105 | 58.1% |
| `selfies` (`2.2.0`, `strict=False`) | 60 / 105 | 57.1% |

- **Accept/reject disagreements:** **71 / 105** incl. `ref` (**66 / 105** among the 7 toolkits alone).
- **Silent FORMULA divergences:** **13** (`bond_mismatch: 3`, `wildcard: 3`, `aromatic: 3`, `dative: 2`, `isotope: 2`; using Indigo's `checkBadValence()` + `grossFormula()` API adds `n1cccc1`: `indigo` `C4H5N` vs `chython`/`openbabel`/`openchemlib` `C4H4N`).
- **Silent InChI divergences (4 InChI toolkits):** **14** (`formula: 9`, `charge(/q): 2`, `stereo_tet(/t): 2`, `stereo_db(/b): 1`).
- **Chiral (`@`/`@@`):** `8 / 105` (`7.6%`); `/t` divergences on chiral cases: `2 / 8` (`25.0%`).

Notable concrete disagreements from the curated suite:

| Case | SMILES | Behavior across toolkits |
|---|---|---|
| `double_single_reversed` | `C-1CCC=1` | `chython`/`openchemlib`/`rdkit`: **`C4H8`** (opening `-`); `openbabel`: **`C4H6`** (closing `=`); `indigo`/`pysmiles`/`selfies`: reject |
| `double_triple_mismatch` | `C=1CCC#1` | `chython`/`openchemlib`/`rdkit`: **`C4H6`**; `openbabel`: **`C4H4`**; `indigo`/`pysmiles`/`selfies`: reject |
| `arom_double_single_mismatch` | `c=1ccccc-1` | `chython`: **`C6H6`**; `openbabel`/`openchemlib`/`rdkit`: **`C6H4`**; `indigo`/`pysmiles`/`selfies`: reject |
| `acyclic_aromatic_chain` | `cccc` | **3-way formula split:** `indigo` **`C4H10`**, `chython` **`C4H8`**, `openbabel`/`openchemlib`/`pysmiles` **`C4H6`**; `rdkit`/`selfies`: reject |
| `aliphatic_colon_bond` | `C:C` | `chython`/`openbabel`/`pysmiles`: **`C2H6`**; `indigo`/`openchemlib`/`rdkit`: **`C2H4`** |
| `ez_ring_closure_conflict` | `C/1CCCCCCC/C=C/1` | **3-way `/b` stereo split:** `chython` **`/b2-1-`** (*Z*), `rdkit` **`/b2-1+`** (*E*), `openbabel` **drops `/b`**; `indigo`: rejects |
| `stereo_allene_al1` | `CC=[C@AL1]=CC` | `chython`: emits **`/t5-/m0/s1`**; `indigo`/`rdkit`: accept and drop `/t`; `openbabel`/`pysmiles`/`selfies`: reject |
| `charge_plus_0` / `charge_minus_0` | `[C+0]`, `[C-0]` | **OpenBabel bug:** parses `[C+0]`, `[N+0]`, `[O+0]`, `[P+0]`, `[CH3+0]` as **`+1`** (`/q+1`) and `[C-0]` as **`-1`** (`/q-1`). `chython`/`indigo`/`rdkit` return charge `0` |
| `percent100_lexer_collision` | `C%10CC0CCC%100` | `indigo` rejects with `cycle number 0 is not allowed` (legacy `1..99` ban; `C%10CC1CCC%101` passes); all other 6 toolkits and `ref` accept as bicyclo[2.2.0]hexane |
| `parenthesized_rnum_ext` | `C%(100)CCC%(100)` | `chython`/`indigo`/`openbabel`/`openchemlib`/`rdkit` accept; `ref`/`pysmiles`/`selfies` reject |
| `quadruple_bond_dollar` / `mo` | `C$C`, `[Mo]$[Mo]` | `openbabel`/`openchemlib`/`pysmiles`/`rdkit`/`ref` accept; `chython`/`indigo`/`selfies` reject |
| `deuterium_heavy_water` / `legacy_d` | `[2H]O[2H]`, `[D]O[D]` | On `[2H]O[2H]`, `openchemlib` reports `D2O` vs `H2O`. On `[D]O[D]`, only `chython` (`OR2`) and `openchemlib` (`D2O`) accept |
| `pentavalent_carbon` | `C(C)(C)(C)(C)C` | `openbabel`/`chython`/`openchemlib`: accept (`C6H15`); `selfies` (`strict=False`): silently rewrites to `C(C)(C)(C)CCC`; `rdkit`/`indigo`/`pysmiles`: reject |
| `drift_pair_a` vs `drift_pair_b` | `C1SCCSCC2=CC=C(S2)CSC1` | All 7 toolkits agree in current versions (2026.03.5 RDKit drift is fixed in `2026.9.3`) |

### 3b. Template fuzzing, deduplicated (`--fuzz 1000 --seed 42`)

```bash
uv run --extra toolkits python scripts/probe_dialects.py --fuzz 1000 --seed 42
```

All `1,000` strings are **unique** across the 9 template families (~111 per family), with balanced aliasing and label-reuse templates plus `@`/`@@` and `-0` coverage.

- **Accept counts:** `ref` `224 (22.4%)`, `openbabel` `865 (86.5%)`, `openchemlib` `806 (80.6%)`, `chython` `799 (79.9%)`, `pysmiles` `410 (41.0%)`, `selfies` `400 (40.0%)`, `indigo` `357 (35.7%)`, `rdkit` `348 (34.8%)`.
- **Accept/reject disagreements:** **821 / 1,000** incl. `ref` (**795 / 1,000** toolkits only).
- **Silent FORMULA divergences:** **322 / 1,000 (32.2%)** (`ring_bond_mismatch: 84`, `bracket_weird: 50`, `dot_ring: 47`, `syntax_edge: 47`, `aliasing_reuse: 42`, `valence_boundary: 20`, `simple_graph: 16`, `aromatic_hetero: 12`, `stereo_ring: 4`).
- **Silent InChI divergences (4 InChI toolkits):** **251 / 1,000 (25.1%)** (`formula: 212`, `charge(/q): 22`, `hydrogens(/h): 10`, `stereo_db(/b): 7`).
- Standout witnesses from this run:
  - `C-1COc=1`: `chython`/`rdkit` **`C3H6O`**, `openchemlib` **`C3H5O`**, `openbabel` **`C3H3O`** (3-way formula split across 4 InChI toolkits).
  - `C:1ccO1`: `chython`/`openchemlib` **`C3H3O`**, `indigo` **`C3H5O`**, `openbabel`/`pysmiles` **`C3H4O`**.
  - `C:1.C#1`: `chython` **`C2H6`**, `openchemlib`/`rdkit` **`C2H4`**, `openbabel` **`C2H2`**.
  - `C1CN%019OCCO9` (balanced alias + spiro reuse): `chython`/`openchemlib` **`C4H8NO2`**, `openbabel`/`pysmiles` **`C4H9NO2`**.
  - `[OH-0]=O`: `chython`/`indigo` `InChI=1S/HO2/c1-2/h1H`, `openbabel` `/q-1`, `openchemlib` drops explicit H (`O2`).
  - `[0NH4+0]=O` / `[BH1+0]->[Fe]` / `[13BH2-0]`: `openchemlib` drops explicit H (`NO`, `BFe`, `B`) because `SmilesAtomParser.java` intentionally treats explicit charge `0` as a SMARTS query feature (`cAtomQFNotChargeNeg | cAtomQFNotChargePos`).
  - `N\1=N\OCNOO\N=N\1`: `chython` **`b5-3-,6-4-`**, `rdkit` **`b5-3+,6-4+`**, `openbabel` drops `/b`.
  - `C<-O`: `chython`/`openchemlib` **`CH6O`**, `rdkit` **`CH5O`**, `pysmiles` **`CH4O`**.

### 3c. Real-corpus cross-toolkit differential audit (full CycPeptMPDB + `n=10,000` uniform random samples, `--sample --seed 42`)

| Corpus sample | `n` | Accept/reject disagree (tk only) | Real Formula div | Silent InChI div (4 InChI kits) | Dominant root cause |
|---|---:|---:|---:|---:|---|
| PubChem stride-100K | 10,000 | 547 (5.5%) | 14* (0.14%) | **69 (0.69%)** | `pysmiles` rejects 546; `chython` `/t` **68/2,139 chiral (3.18%)**; 1 OB `libinchi 1.04` `/q-1/p+2` |
| PubChem `k_eff >= 8` tail | 10,000 | 927 (9.3%) | 22* (0.22%) | **191 (1.91%)** | `pysmiles` rejects 921; `chython` `/t` **182/1,691 chiral (10.76%)**; 9 `/b` (7 RDKit, 2 Indigo) |
| COCONUT (2026-12) | 10,000 | 1,013 (10.1%) | 0* | **300 (3.00%)** | `pysmiles` rejects 1,013; `/t` **299/7,629 chiral (3.92%)** (296 Chython, 1 RDKit, 2 3-way); 1 Indigo `/b` |
| CycPeptMPDB (full) | 7,451 | 9 (0.1%) | 0 | 0 | `pysmiles` rejects 9 (`indigo`: 0 errors via `checkBadValence()` + `grossFormula()`; see note below) |
| GDB-17 50M (const.) | 10,000 | 1 (0.01%) | 1 (0.01%) | 0 | `indigo` rejects under default `dearomatize-verification=True` + `openchemlib` H-drop on `Cc1ccc2nc(ncc2=N)ncc[nH]c1O` |
| tmQMg (dative -> single) | 10,000 | **9,876 (98.8%)** | **3,652 (36.5%)** | **6,770 (67.7%)** | `charge(/q): 4,663`, `formula: 1,827`, `hydrogens(/h): 279`, `proton(/p): 1`; accept `2.5%` (`pysmiles`) to `100%` (`indigo` `61.0%`; naive `->`/`<-` to `-` leaves neutral L-type donors overvalent without charge/H adjustment, causing RDKit to reject 62.1% and permissive parsers to diverge on `/q` and `/h`) |

*\*Excludes OpenChemLib `9.26.0` formatting `[2H]`/`[3H]` as `D`/`T` instead of `H` (`66` in PubChem stride-100K, `131` in PubChem `k>=8` tail, `3` in COCONUT). Remaining real formula bugs: PubChem stride-100K has `12` `[HH]` (drops 1 H) and `2` `[Al]` (adds H) in OpenChemLib; PubChem tail has `9` `[HH]`, `8` `[2HH]`, and `4` `[Al]` in OpenChemLib plus `1` PySMILES bug adding H to heterofullerene `C59S` (`C59HS`). `0/10,000` corresponds to `< 0.04%` (95% Wilson upper bound); `0/7,451` corresponds to `< 0.052%` (exact `0.0515%`).*

Chython `3.9` `/t` divergences vs. drawn-parity InChI (`/m`-normalized per molecule):
- **Mechanism:** Chython `3.9` intentionally performs 3D coupled-bridgehead realizability validation (`chython/interop/test/test_rdkit.py`, `healed_bridgeheads_only`; logged in `mol.log` as `stereo:bridgehead-unrealisable`). Across these `n = 10,000` samples, **`284/285`** COCONUT, **`53/53`** PubChem stride-100K, and **`192/193`** PubChem `k_eff >= 8` tail `/t` diffs involve coupled bridgeheads (`1` COCONUT is `smiles:stereo-no-unit` on pyramidal N; `1` PubChem tail is RDKit dropping `/t`). These rates measure a genuine cross-toolkit InChI `/t` dialect divergence (3D-realizability validation vs. drawn-parity pass-through), not a silent Chython bug. See [`CHANGELOG.md`](../CHANGELOG.md) for revision history.
- **PubChem stride-100K (`68/2,139 = 3.18%`, 95% CI `[2.52%, 4.01%]`):** `44` dropped-only, `21` added-only, `2` dropped+inverted, `1` multi-component `;` mismatch.
- **PubChem `k_eff >= 8` tail (`182/1,691 = 10.76%`, 95% CI `[9.37%, 12.33%]`):** `87` dropped-only, `79` added-only, `8` dropped+added, `7` added+inverted, `1` dropped+inverted.
- **COCONUT (`296` solo out of `299/7,629 = 3.92%`, 95% CI `[3.51%, 4.38%]`):** `204` dropped-only, `89` added-only, `2` dropped+added, `1` dropped+inverted.

Verified real-corpus witnesses:
- **COCONUT impossible trans-bridgehead cleared by `chython==3.9`:** `C=C1C[C@@]23CC[C@H]1[C@@]2(C)CCC[C@@]3(C)CO`
  - `rdkit`/`indigo`/`openbabel`: `.../t12-,13+,14-,15-/m1/s1` (absolute parities `12:+, 13:-, 14:+, 15:+`; fails RDKit 3D ETKDG embedding with `EmbedMolecule == -1`, whereas flipping either bridgehead embeds cleanly at `E ≈ 85 kcal/mol` and agrees 100% with Chython)
  - `chython`: `.../t12?,13-,14+,15?/m0/s1` (absolute parities `12:?, 13:-, 14:+, 15:?` — clears the two unrealizable bridgehead centers `12` and `15` while keeping `13` and `14` unchanged; `/m1 -> /m0` reflects InChI canonical re-rooting, not inversion).
- **COCONUT chiral sulfoxide inversion in `rdkit==2026.9.3`:** `[O-][S@@+]1SC[C@@H](O)[C@H]1CO`
  - `chython`/`indigo`/`openbabel`: `.../t3-,4-,9-/m1/s1`; `rdkit`: `.../t3-,4-,9+/m1/s1`.
- **COCONUT 3-way pyramidal aziridine `[N@@]` split:** `CC1=C2C[C@]3(C[N@@]4C[C@H]4CNC4CCCCC4)CC[C@@H](C)[C@@]2(CC1)C3(C)C`
  - `indigo`/`openbabel`: `.../t19-,21-,24+,25-,27+/m1/s1`; `rdkit`: `.../27-/m1/s1`; `chython`: `.../27?/m1/s1`.
- **COCONUT `/b` drop in `indigo==1.49.0`:** `C/C=C/[S@H+]([O-])C[C@@H](NC(=O)CC[C@H](N)C(=O)O)C(=O)O` omits `/b5-2+`.
- **PubChem OpenBabel `[P+](=O)O` InChI layer split (`libinchi` version skew, not a SMILES parser bug):** `COC1=CC=C(C=C1)C(C2=CC=C(C=C2)[P+](=O)O)NC(=O)C3=CN=C(NC3=O)N4C=CC=N4` (all 4 Hill formulas match `C22H19N5O5P`, while OpenBabel emits `InChI=1S/C22H17N5O5P/.../q-1/p+2` vs `C22H18N5O5P/.../p+1`). Verified `2026-12-23`: `openbabel-wheel==3.1.1.23` bundles `libinchi 1.04` (September 2011), whereas `epam-indigo==1.49.0` bundles `1.06` and `rdkit==2026.9.3` bundles `1.07.3`. Exporting OpenBabel's parsed Molblock and hashing it with `libinchi 1.07.3` matches RDKit's `/p+1` InChI byte-for-byte (reflecting the InChI v1.06 `/q-1/p+2` to `/p+1` normalization documented in [Goodman et al., 2021](https://doi.org/10.1186/s13321-021-00517-z)).
- **PubChem `C59S` PySMILES bug:** `C12=C3C4=C5C6=C7C8=C9C(=C61)C1=C6C%10=C%11C(=C21)C1=C3C2=C4C3=C4C5=C7C5=C7C8=C8C9=C6C6=C%10C9=C%10C%11=C1C1=C2C2=C3C3=C%11C%12=C2C1=C%10C1=C9C2=C9C(=C7C(=C%11S9=C1%12)C5=C43)C8=C62` (`pysmiles` outputs `C59HS` vs `C59S`).
- **GDB-17 dual-toolkit witness:** `Cc1ccc2nc(ncc2=N)ncc[nH]c1O` (`indigo` rejects under default `dearomatize-verification=True`, and succeeds with `dearomatize-verification=False`; `openchemlib` outputs `C11H10N5O` vs `C11H11N5O`).
- **CycPeptMPDB Indigo API behavior:** calling `mol.checkBadValence()` + `mol.grossFormula()` (and `indigo_inchi.getInchi(mol)`) succeeds on all **`7,451/7,451` (100.0%)** cyclic peptides. Calling `atom.countImplicitHydrogens()` on aromatized molecules before `mol.dearomatize()` throws on `239` entries (`200` aromatic N, `39` aromatic S); calling `dearomatize()` first leaves only `2/7,451` (`c1noc(=O)[nH]1` exocyclic carbonyls), which also pass with `dearomatize-verification=False`.
- **tmQMg 3-way real-complex formula split:** `CP(C)(C)-[Ir+3]1234(-[Cl-])(-c5c-1c-2[cH-]-3c-45)-[CH-](F)C(F)(F)C(F)(F)F` (`chython`/`openbabel`: `C11H12ClF6IrP`, `indigo`: `C11H16ClF6IrP`, `openchemlib`: `C11H11ClF6IrP`).
