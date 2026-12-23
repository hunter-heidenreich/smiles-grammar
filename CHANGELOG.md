# Changelog

Notable changes to `smiles-grammar` and its recorded probe results. Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [0.1.2] - 2026-12-23

### Changed
- Clarified in `docs/results.md` that the single PubChem stride-100K OpenBabel `[P+](=O)O` InChI `/q-1/p+2` vs. `/p+1` layer split is bundled `libinchi` version skew rather than an OpenBabel SMILES parser bug: `openbabel-wheel==3.1.1.23` bundles InChI `1.04` (September 2011), whereas `epam-indigo==1.49.0` bundles `1.06` and `rdkit==2026.9.3` bundles `1.07.3`. Hashing OpenBabel's exported Molblock with `libinchi 1.07.3` matches RDKit's `/p+1` InChI identically.

## [0.1.1] - 2026-12-23

### Fixed
- Switched `_probe_indigo_batch` in `scripts/probe_dialects.py` from calling `atom.countImplicitHydrogens()` on aromatized molecules to Indigo's `checkBadValence()` + `grossFormula()` API, eliminating `239/7,451` harness-induced CycPeptMPDB exceptions (`0/7,451` errors now).
- Re-ran all eight dialect probe suites (`curated`, `fuzz 1000`, full `CycPeptMPDB`, and five `n = 10,000` real-corpus samples) and updated `docs/results.md`, `README.md`, and `docs/figures/toolkit_divergences.svg`:
  - `CycPeptMPDB` (`n=7,451`): `indigo` `7,451/7,451 (100.0%)`, toolkit-only disagree `248 -> 9` (PySMILES only).
  - `Curated` (`n=105`): `indigo` `69 -> 75 (71.4%)`, toolkit-only disagree `68 -> 66`, formula div `12 -> 13`, InChI div `13 -> 14`.
  - `Template fuzz` (`n=1,000` unique): `indigo` `344 -> 357 (35.7%)`, toolkit-only disagree `797 -> 795`, formula div `321 -> 322`, InChI div `244 -> 251`.
  - `tmQMg` (`n=10,000`, naive dative-to-single): `indigo` `56.5% -> 61.0%`, toolkit-only disagree `9,882 -> 9,876`, formula div `3,632 -> 3,652`, InChI div `6,715 -> 6,770`.

### Changed
- Reclassified Chython `3.9` `/t` divergences from silent corruption to intentional 3D coupled-bridgehead realizability validation (`284/285` COCONUT, `53/53` PubChem stride-100K, `192/193` PubChem `k_eff >= 8` tail; featured COCONUT witness fails RDKit 3D ETKDG embedding).
- Clarified Indigo's legacy ring-label-`0` ban on `C%10CC0CCC%100` (`C%10CC1CCC%101` passes) and OpenChemLib's intentional SMARTS query-feature handling of explicit `+0`/`-0` (`SmilesAtomParser.java`).

## [0.1.0] - 2026-12-22

### Added
- Zero-dependency Python 3.12+ OpenSMILES core: LL(1) parser and zero-allocation `fast_scan_smiles()`, chemistry/valence rules, Tarjan aromatic bridge demotion + exact Kekulé solver, 1-WL + connected-frontier graph isomorphism, greedy `min_cutwidth` DFS linearizer, admissible closing-budget bounds, and factorized `IncrementalSmilesMask`.
- Three empirical probe scripts (`scripts/probe_cutwidth.py`, `scripts/probe_mask.py`, `scripts/probe_dialects.py`) and zero-dependency SVG generator (`scripts/make_figures.py`).
- Recorded outputs across 177.6M scanned molecules and 2.68M re-serializations (`docs/results.md`) plus 6 standalone SVG figures (`docs/figures/`).
- 295-test `pytest` + Hypothesis suite (with exact oracles and `fast`/`default`/`deep` profiles), GitHub Actions CI (`3.12`/`3.13`), and `CITATION.cff`.
