"""Probe working-memory metrics (k_eff, branch depth, ring span) across linearizations.

Supports streaming line-by-line input (plain or .gz, multiple files), O(1)-memory exact
Counter histograms, chunked multiprocessing (--workers), and a zero-graph-allocation
--mode fast-scan census suitable for 100M+ PubChem-scale runs.
"""

import argparse
import csv
import gzip
import os
import random
import sys
import time
from collections import Counter
from collections.abc import Callable, Iterator
from concurrent.futures import FIRST_COMPLETED, Future, ProcessPoolExecutor, wait
from dataclasses import dataclass, field
from pathlib import Path
from typing import TextIO

from smiles_grammar.grammar import fast_scan_smiles, parse_smiles
from smiles_grammar.linearize import serialize_dfs

csv.field_size_limit(10_000_000)

DEFAULT_INPUT = Path("data/sample.smi")

BUILTIN_SAMPLE = [
    "c1ccccc1",
    "c1ccc2ccccc2c1",
    "c1ccc2c(c1)ccc3c2cccc3",
    "C1CCC2C(C1)CCC3C2CCC4C3CCCC4",
    "C12CC3CC(CC(C3)C1)C2",
    "C12C3C4C1C5C2C3C45",
    "CC(=O)Oc1ccccc1C(=O)O",
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "C1SCCSCC2=CC=C(S2)CSC1",
    "CC12CCC3C(C1CCC2O)CCC4=CC(=O)CCC34C",
    "C1CC(CCC1N)c2ccc(cc2)C(=O)Nc3ccccc3",
    "O=C1NC(=O)c2cc3c(cc12)sc4c3cccc4",
    "C12C3C4C5C1C6C2C7C3C8C4C9C5C6C7C89",
    "c1cc2c(cc1)c3c(c2)c4ccccc4c5c3cccc5",
    "COc1cc2c(cc1OC)C(=O)C(CC3CCN(CC3)Cc4ccccc4)C2",
]

type ExampleItem = tuple[tuple[int, int, int], str, str, tuple[int, int, int], tuple[int, int, int]]


@dataclass(slots=True)
class FastChunkResult:
    """Aggregated counters and histograms returned by a fast-scan worker chunk."""

    total: int
    parsed: int
    syntax_fail: int
    ring_fail: int
    k_hist: Counter[int] = field(default_factory=Counter)
    d_hist: Counter[int] = field(default_factory=Counter)
    s_hist: Counter[int] = field(default_factory=Counter)
    a_hist: Counter[int] = field(default_factory=Counter)
    tail_out: list[str] = field(default_factory=list)
    syntax_samples: list[str] = field(default_factory=list)
    ring_samples: list[str] = field(default_factory=list)


@dataclass(slots=True)
class FullChunkResult:
    """Aggregated counters, histograms, and examples returned by a full-mode worker chunk."""

    total: int
    parsed: int
    syntax_fail: int
    ring_fail: int
    simple_fail: int
    valence_fail: int
    kekule_fail: int
    reserialize_fail: int
    rand_fail: int
    mc_fail: int
    improved_k: int
    worsened_k: int
    improved_d: int
    worsened_d: int
    k_hist: dict[str, Counter[int]]
    d_hist: dict[str, Counter[int]]
    s_hist: dict[str, Counter[int]]
    examples: list[ExampleItem] = field(default_factory=list)
    tail_out: list[str] = field(default_factory=list)
    syntax_samples: list[str] = field(default_factory=list)
    ring_samples: list[str] = field(default_factory=list)


def _open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="ignore")
    return path.open("r", encoding="utf-8-sig", errors="ignore")


def _is_csv_path(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith((".csv", ".csv.gz"))


def _is_tsv_path(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith((".tsv", ".tsv.gz"))


def iter_smiles_from_file(
    path: Path,
    smiles_col: str = "0",
    delimiter: str | None = None,
    skip_header: bool = False,
) -> Iterator[str]:
    """Yield SMILES strings extracted from a plain or .gz whitespace/CSV/TSV file."""
    col_is_index = smiles_col.isascii() and smiles_col.isdigit()
    col_idx = int(smiles_col) if col_is_index else -1

    effective_delim = "\t" if delimiter == "\\t" else delimiter
    use_csv = False
    if effective_delim is not None:
        use_csv = True
    elif _is_csv_path(path):
        effective_delim = ","
        use_csv = True
    elif _is_tsv_path(path) or (
        not col_is_index and path.name.lower().endswith((".txt", ".txt.gz", ".smi", ".smi.gz"))
    ):
        effective_delim = "\t"
        use_csv = True

    with _open_text(path) as f:
        if use_csv:
            assert effective_delim is not None
            reader = csv.reader(f, delimiter=effective_delim)
            if not col_is_index:
                header = next(reader, None)
                if header is None:
                    return
                try:
                    col_idx = header.index(smiles_col)
                except ValueError:
                    stripped = [h.strip() for h in header]
                    if smiles_col in stripped:
                        col_idx = stripped.index(smiles_col)
                    else:
                        raise ValueError(
                            f"Column {smiles_col!r} not found in header of {path}: {header}"
                        ) from None
            elif skip_header:
                next(reader, None)

            for row in reader:
                if col_idx >= len(row):
                    continue
                smi = row[col_idx].strip()
                if smi:
                    yield smi
        else:
            if col_idx < 0:
                raise ValueError(
                    f"Named --smiles-col {smiles_col!r} requires a delimited file with a header, "
                    f"got {path}"
                )
            if skip_header:
                next(f, None)
            for line in f:
                raw = line.strip()
                if not raw:
                    continue
                parts = raw.split()
                if col_idx >= len(parts):
                    continue
                smi = parts[col_idx]
                if smi:
                    yield smi


def load_smiles(
    path: Path | None,
    limit: int | None,
    smiles_col: str = "0",
    delimiter: str | None = None,
    skip_header: bool = False,
) -> list[str]:
    """Load up to limit SMILES from a single file (or BUILTIN_SAMPLE when path is None)."""
    if limit is not None and limit <= 0:
        return []
    if path is None:
        return BUILTIN_SAMPLE[:limit] if limit is not None else list(BUILTIN_SAMPLE)
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    out: list[str] = []
    for smi in iter_smiles_from_file(
        path, smiles_col=smiles_col, delimiter=delimiter, skip_header=skip_header
    ):
        out.append(smi)
        if limit is not None and len(out) >= limit:
            break
    return out


def iter_smiles_chunks(
    paths: list[Path] | None,
    limit: int | None,
    chunk_size: int,
    smiles_col: str = "0",
    delimiter: str | None = None,
    skip_header: bool = False,
) -> Iterator[tuple[int, list[str]]]:
    """Stream SMILES chunks lazily across one or more plain or .gz files."""
    if chunk_size < 1:
        raise ValueError(f"chunk_size must be >= 1, got {chunk_size}")
    if limit is not None and limit <= 0:
        return
    if not paths:
        sample = BUILTIN_SAMPLE[:limit] if limit is not None else list(BUILTIN_SAMPLE)
        if sample:
            yield 0, sample
        return
    for p in paths:
        if not p.exists():
            raise FileNotFoundError(f"Input file not found: {p}")

    chunk: list[str] = []
    chunk_idx = 0
    seen = 0
    for path in paths:
        for smi in iter_smiles_from_file(
            path, smiles_col=smiles_col, delimiter=delimiter, skip_header=skip_header
        ):
            chunk.append(smi)
            seen += 1
            if len(chunk) >= chunk_size:
                yield chunk_idx, chunk
                chunk_idx += 1
                chunk = []
            if limit is not None and seen >= limit:
                if chunk:
                    yield chunk_idx, chunk
                return
    if chunk:
        yield chunk_idx, chunk


def _hist_percentile(sorted_items: list[tuple[int, int]], total: int, q: float) -> int:
    if total == 0 or not sorted_items:
        return 0
    target = round(q * (total - 1))
    acc = 0
    for val, cnt in sorted_items:
        acc += cnt
        if acc > target:
            return val
    return sorted_items[-1][0]


def _hist_summary(label: str, counter: Counter[int]) -> str:
    total = sum(counter.values())
    if total == 0:
        return f"  {label:<18} (no data)"
    items = sorted(counter.items())
    mean = sum(v * c for v, c in items) / total
    p50 = _hist_percentile(items, total, 0.50)
    p95 = _hist_percentile(items, total, 0.95)
    p99 = _hist_percentile(items, total, 0.99)
    p999 = _hist_percentile(items, total, 0.999)
    mx = items[-1][0]
    return (
        f"  {label:<18} mean={mean:6.2f}  p50={p50:3d}  p95={p95:3d}  "
        f"p99={p99:3d}  p99.9={p999:3d}  max={mx:3d}"
    )


def _process_chunk_fast(
    args: tuple[int, list[str], bool, int, int],
) -> FastChunkResult:
    _idx, smiles_list, collect_tail, tail_k, tail_d = args
    total = len(smiles_list)
    parsed = 0
    syntax_fail = 0
    ring_fail = 0
    k_hist: Counter[int] = Counter()
    d_hist: Counter[int] = Counter()
    s_hist: Counter[int] = Counter()
    a_hist: Counter[int] = Counter()
    tail_out: list[str] = []
    syntax_samples: list[str] = []
    ring_samples: list[str] = []

    for smi in smiles_list:
        r = fast_scan_smiles(smi)
        if not r.syntax_ok:
            syntax_fail += 1
            if len(syntax_samples) < 5:
                syntax_samples.append(smi)
            continue
        if not r.ring_balance_ok:
            ring_fail += 1
            if len(ring_samples) < 5:
                ring_samples.append(smi)
            continue
        parsed += 1
        k_hist[r.max_open_rings] += 1
        d_hist[r.max_branch_depth] += 1
        s_hist[r.max_ring_span_atoms] += 1
        a_hist[r.num_atoms] += 1
        if collect_tail and (r.max_open_rings >= tail_k or r.max_branch_depth >= tail_d):
            tail_out.append(smi)

    return FastChunkResult(
        total=total,
        parsed=parsed,
        syntax_fail=syntax_fail,
        ring_fail=ring_fail,
        k_hist=k_hist,
        d_hist=d_hist,
        s_hist=s_hist,
        a_hist=a_hist,
        tail_out=tail_out,
        syntax_samples=syntax_samples,
        ring_samples=ring_samples,
    )


def _process_chunk_full(
    args: tuple[int, list[str], int, int, bool, int, int],
) -> FullChunkResult:
    chunk_idx, smiles_list, seed, show_examples, collect_tail, tail_k, tail_d = args
    rng = random.Random(seed + chunk_idx * 10007)

    parsed = 0
    syntax_fail = 0
    ring_fail = 0
    simple_fail = 0
    valence_fail = 0
    kekule_fail = 0
    reserialize_fail = 0
    rand_fail = 0
    mc_fail = 0
    improved_k = 0
    worsened_k = 0
    improved_d = 0
    worsened_d = 0

    k_hist: dict[str, Counter[int]] = {m: Counter() for m in ("input", "random", "min_cutwidth")}
    d_hist: dict[str, Counter[int]] = {m: Counter() for m in ("input", "random", "min_cutwidth")}
    s_hist: dict[str, Counter[int]] = {m: Counter() for m in ("input", "random", "min_cutwidth")}
    examples: list[ExampleItem] = []
    tail_out: list[str] = []
    syntax_samples: list[str] = []
    ring_samples: list[str] = []

    for smi in smiles_list:
        r = parse_smiles(smi)
        if not r.syntax_ok:
            syntax_fail += 1
            if len(syntax_samples) < 5:
                syntax_samples.append(smi)
            continue
        if not r.ring_balance_ok:
            ring_fail += 1
            if len(ring_samples) < 5:
                ring_samples.append(smi)
            continue
        if not r.simple_graph_ok:
            simple_fail += 1
        if not r.valence_ok:
            valence_fail += 1
        if not r.kekulizable_ok:
            kekule_fail += 1
        if r.graph is None or r.metrics is None:
            continue
        parsed += 1

        in_m = r.metrics
        k_hist["input"][in_m.max_open_rings] += 1
        d_hist["input"][in_m.max_branch_depth] += 1
        s_hist["input"][in_m.max_ring_span_atoms] += 1
        if collect_tail and (in_m.max_open_rings >= tail_k or in_m.max_branch_depth >= tail_d):
            tail_out.append(smi)

        if not r.simple_graph_ok:
            continue

        try:
            rand_smi = serialize_dfs(r.graph, strategy="random", rng=rng)
            r_rand = parse_smiles(rand_smi)
        except Exception:
            rand_smi = None
            r_rand = None

        if (
            r_rand is None
            or not r_rand.ring_balance_ok
            or not r_rand.simple_graph_ok
            or r_rand.metrics is None
        ):
            rand_fail += 1
            reserialize_fail += 1
        else:
            k_hist["random"][r_rand.metrics.max_open_rings] += 1
            d_hist["random"][r_rand.metrics.max_branch_depth] += 1
            s_hist["random"][r_rand.metrics.max_ring_span_atoms] += 1

        try:
            mc_smi = serialize_dfs(r.graph, strategy="min_cutwidth", rng=rng)
            r_mc = parse_smiles(mc_smi)
        except Exception:
            mc_smi = None
            r_mc = None

        if (
            r_mc is None
            or not r_mc.ring_balance_ok
            or not r_mc.simple_graph_ok
            or r_mc.metrics is None
        ):
            mc_fail += 1
            reserialize_fail += 1
            continue

        k_hist["min_cutwidth"][r_mc.metrics.max_open_rings] += 1
        d_hist["min_cutwidth"][r_mc.metrics.max_branch_depth] += 1
        s_hist["min_cutwidth"][r_mc.metrics.max_ring_span_atoms] += 1

        if r_mc.metrics.max_open_rings < in_m.max_open_rings:
            improved_k += 1
        elif r_mc.metrics.max_open_rings > in_m.max_open_rings:
            worsened_k += 1
        if r_mc.metrics.max_branch_depth < in_m.max_branch_depth:
            improved_d += 1
        elif r_mc.metrics.max_branch_depth > in_m.max_branch_depth:
            worsened_d += 1

        if show_examples > 0 and len(smi) <= 80 and len(mc_smi) <= 80:
            d_drop = in_m.max_branch_depth - r_mc.metrics.max_branch_depth
            k_drop = in_m.max_open_rings - r_mc.metrics.max_open_rings
            span_drop = in_m.max_ring_span_atoms - r_mc.metrics.max_ring_span_atoms
            if d_drop > 0 or k_drop > 0:
                score = (d_drop, k_drop, span_drop)
                if len(examples) < show_examples or score > examples[-1][0]:
                    examples.append(
                        (
                            score,
                            smi,
                            mc_smi,
                            (in_m.max_open_rings, in_m.max_branch_depth, in_m.max_ring_span_atoms),
                            (
                                r_mc.metrics.max_open_rings,
                                r_mc.metrics.max_branch_depth,
                                r_mc.metrics.max_ring_span_atoms,
                            ),
                        )
                    )
                    examples.sort(key=lambda item: item[0], reverse=True)
                    del examples[show_examples:]

    return FullChunkResult(
        total=len(smiles_list),
        parsed=parsed,
        syntax_fail=syntax_fail,
        ring_fail=ring_fail,
        simple_fail=simple_fail,
        valence_fail=valence_fail,
        kekule_fail=kekule_fail,
        reserialize_fail=reserialize_fail,
        rand_fail=rand_fail,
        mc_fail=mc_fail,
        improved_k=improved_k,
        worsened_k=worsened_k,
        improved_d=improved_d,
        worsened_d=worsened_d,
        k_hist=k_hist,
        d_hist=d_hist,
        s_hist=s_hist,
        examples=examples,
        tail_out=tail_out,
        syntax_samples=syntax_samples,
        ring_samples=ring_samples,
    )


def _merge_examples(dest: list[ExampleItem], incoming: list[ExampleItem], limit: int) -> None:
    if limit <= 0 or not incoming:
        return
    dest.extend(incoming)
    dest.sort(key=lambda item: item[0], reverse=True)
    del dest[limit:]


def _iter_results[T, R](fn: Callable[[T], R], tasks: Iterator[T], workers: int) -> Iterator[R]:
    if workers <= 1:
        for task in tasks:
            yield fn(task)
        return

    max_in_flight = workers * 2
    with ProcessPoolExecutor(max_workers=workers) as pool:
        in_flight: set[Future[R]] = set()
        for task in tasks:
            in_flight.add(pool.submit(fn, task))
            if len(in_flight) >= max_in_flight:
                done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
                for fut in done:
                    yield fut.result()
        while in_flight:
            done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
            for fut in done:
                yield fut.result()


def _format_duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.1f}s"
    if seconds < 3600:
        return f"{seconds / 60:.1f}m"
    return f"{seconds / 3600:.2f}h"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, nargs="+", default=None)
    parser.add_argument("--mode", choices=("full", "fast-scan"), default="full")
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Worker processes (0 = auto: cpu_count - 2).",
    )
    parser.add_argument("--chunk-size", type=int, default=4096)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--show-examples", type=int, default=3)
    parser.add_argument("--dump-tail", type=Path, default=None)
    parser.add_argument("--tail-k", type=int, default=6)
    parser.add_argument("--tail-d", type=int, default=6)
    parser.add_argument(
        "--smiles-col",
        type=str,
        default="0",
        help="0-based integer column index or CSV/TSV header name (default: '0').",
    )
    parser.add_argument(
        "--delimiter",
        type=str,
        default=None,
        help="Explicit field delimiter for CSV/TSV parsing (e.g. ',' or '\\t').",
    )
    parser.add_argument(
        "--skip-header",
        action="store_true",
        help="Skip the first line even when --smiles-col is a numeric index.",
    )
    args = parser.parse_args()

    if args.chunk_size < 1:
        parser.error("--chunk-size must be >= 1")

    workers = args.workers
    if workers <= 0:
        workers = max(1, (os.cpu_count() or 2) - 2)

    if args.input is None:
        input_paths: list[Path] | None = [DEFAULT_INPUT] if DEFAULT_INPUT.exists() else None
    else:
        for p in args.input:
            if not p.exists():
                raise FileNotFoundError(f"Input file not found: {p}")
        input_paths = args.input

    source_desc = ", ".join(str(p) for p in input_paths) if input_paths else "builtin-sample"
    collect_tail = args.dump_tail is not None
    tail_fh: TextIO | None = None
    tail_written = 0
    if args.dump_tail is not None:
        args.dump_tail.parent.mkdir(parents=True, exist_ok=True)
        tail_fh = args.dump_tail.open("w", encoding="utf-8")

    t0 = time.perf_counter()
    chunks = iter_smiles_chunks(
        input_paths,
        args.limit,
        args.chunk_size,
        smiles_col=args.smiles_col,
        delimiter=args.delimiter,
        skip_header=args.skip_header,
    )

    try:
        if args.mode == "fast-scan":
            total = parsed = syntax_fail = ring_fail = 0
            next_progress = 10_000_000
            k_hist: Counter[int] = Counter()
            d_hist: Counter[int] = Counter()
            s_hist: Counter[int] = Counter()
            a_hist: Counter[int] = Counter()
            syntax_samples: list[str] = []
            ring_samples: list[str] = []
            tasks = ((idx, ch, collect_tail, args.tail_k, args.tail_d) for idx, ch in chunks)
            for res in _iter_results(_process_chunk_fast, tasks, workers):
                total += res.total
                parsed += res.parsed
                syntax_fail += res.syntax_fail
                ring_fail += res.ring_fail
                k_hist.update(res.k_hist)
                d_hist.update(res.d_hist)
                s_hist.update(res.s_hist)
                a_hist.update(res.a_hist)
                if len(syntax_samples) < 5 and res.syntax_samples:
                    syntax_samples.extend(res.syntax_samples[: 5 - len(syntax_samples)])
                if len(ring_samples) < 5 and res.ring_samples:
                    ring_samples.extend(res.ring_samples[: 5 - len(ring_samples)])
                if tail_fh is not None and res.tail_out:
                    tail_fh.write("\n".join(res.tail_out) + "\n")
                    tail_written += len(res.tail_out)
                if total >= next_progress:
                    el = time.perf_counter() - t0
                    print(
                        f"[fast-scan] processed {total:,} in {el:.1f}s ({total / max(1e-9, el):,.0f} mol/s)",
                        file=sys.stderr,
                        flush=True,
                    )
                    next_progress = (total // 10_000_000 + 1) * 10_000_000

            elapsed = time.perf_counter() - t0
            rate = total / max(1e-9, elapsed)
            eta_120m = _format_duration(120_000_000 / max(1.0, rate))
            print(f"Source: {source_desc}")
            print(
                f"Mode: fast-scan | Workers: {workers} | Total: {total} | "
                f"Parsed: {parsed} ({100.0 * parsed / max(1, total):.4f}%) | "
                f"Time: {elapsed:.2f}s ({rate:,.0f} mol/s | 120M ETA: ~{eta_120m})"
            )
            print(f"Layer fails: syntax={syntax_fail}, ring_balance={ring_fail}")
            if syntax_samples:
                print("Sample syntax failures:")
                for s in syntax_samples:
                    print(f"  {s[:140]}")
            if ring_samples:
                print("Sample ring-balance failures:")
                for s in ring_samples:
                    print(f"  {s[:140]}")
            print()
            print("Input working-memory census (exact histograms)")
            print(_hist_summary("k_eff (open)", k_hist))
            print(_hist_summary("d_max (depth)", d_hist))
            print(_hist_summary("span (atoms)", s_hist))
            print(_hist_summary("num_atoms", a_hist))
            print()
            tail_5 = sum(v for k, v in k_hist.items() if k >= 5)
            tail_6 = sum(v for k, v in k_hist.items() if k >= 6)
            tail_7 = sum(v for k, v in k_hist.items() if k >= 7)
            tail_8 = sum(v for k, v in k_hist.items() if k >= 8)
            buckets = "  ".join(f"k={k}:{k_hist[k]}" for k in range(7))
            print(
                f"k_eff distribution: {buckets}  k>=5:{tail_5}  k>=6:{tail_6}  "
                f"k>=7:{tail_7}  k>=8:{tail_8}"
            )
            if tail_fh is not None:
                print(
                    f"Tail dumped to {args.dump_tail}: {tail_written} SMILES "
                    f"(k_eff>={args.tail_k} or d_max>={args.tail_d})"
                )
            return

        # Full mode (parse + random DFS + multi-start min_cutwidth DFS)
        total = parsed = syntax_fail = ring_fail = simple_fail = valence_fail = kekule_fail = 0
        reserialize_fail = rand_fail = mc_fail = improved_k = worsened_k = improved_d = 0
        worsened_d = 0
        k_hists: dict[str, Counter[int]] = {
            m: Counter() for m in ("input", "random", "min_cutwidth")
        }
        d_hists: dict[str, Counter[int]] = {
            m: Counter() for m in ("input", "random", "min_cutwidth")
        }
        s_hists: dict[str, Counter[int]] = {
            m: Counter() for m in ("input", "random", "min_cutwidth")
        }
        examples: list[ExampleItem] = []
        syntax_samples = []
        ring_samples = []

        tasks = (
            (idx, ch, args.seed, args.show_examples, collect_tail, args.tail_k, args.tail_d)
            for idx, ch in chunks
        )
        for res in _iter_results(_process_chunk_full, tasks, workers):
            total += res.total
            parsed += res.parsed
            syntax_fail += res.syntax_fail
            ring_fail += res.ring_fail
            simple_fail += res.simple_fail
            valence_fail += res.valence_fail
            kekule_fail += res.kekule_fail
            reserialize_fail += res.reserialize_fail
            rand_fail += res.rand_fail
            mc_fail += res.mc_fail
            improved_k += res.improved_k
            worsened_k += res.worsened_k
            improved_d += res.improved_d
            worsened_d += res.worsened_d
            for m in ("input", "random", "min_cutwidth"):
                k_hists[m].update(res.k_hist[m])
                d_hists[m].update(res.d_hist[m])
                s_hists[m].update(res.s_hist[m])
            _merge_examples(examples, res.examples, args.show_examples)
            if len(syntax_samples) < 5 and res.syntax_samples:
                syntax_samples.extend(res.syntax_samples[: 5 - len(syntax_samples)])
            if len(ring_samples) < 5 and res.ring_samples:
                ring_samples.extend(res.ring_samples[: 5 - len(ring_samples)])
            if tail_fh is not None and res.tail_out:
                tail_fh.write("\n".join(res.tail_out) + "\n")
                tail_written += len(res.tail_out)

        elapsed = time.perf_counter() - t0
        rate = total / max(1e-9, elapsed)
        print(f"Source: {source_desc}")
        print(
            f"Mode: full | Workers: {workers} | Total: {total} | "
            f"Parsed: {parsed} ({100.0 * parsed / max(1, total):.4f}%) | "
            f"Time: {elapsed:.2f}s ({rate:,.0f} mol/s)"
        )
        print(
            f"Layer fails: syntax={syntax_fail}, ring_balance={ring_fail}, "
            f"simple_graph={simple_fail}, valence={valence_fail}, kekulizable={kekule_fail}, "
            f"reserialize={reserialize_fail} (random={rand_fail}, min_cutwidth={mc_fail})"
        )
        if rand_fail > 0:
            print(
                f"Note: random DFS summary histograms below exclude {rand_fail} "
                f"run(s) exceeding 100 open rings or failing verification."
            )
        if syntax_samples:
            print("Sample syntax failures:")
            for s in syntax_samples:
                print(f"  {s[:140]}")
        if ring_samples:
            print("Sample ring-balance failures:")
            for s in ring_samples:
                print(f"  {s[:140]}")
        print()

        for hist_map, title in (
            (k_hists, "Peak simultaneous open rings (k_eff)"),
            (d_hists, "Max branch depth (d_max)"),
            (s_hists, "Max ring-closure span (atoms)"),
        ):
            print(title)
            for mode in ("input", "random", "min_cutwidth"):
                print(_hist_summary(mode, hist_map[mode]))
            print()

        print("k_eff distribution (count):")
        for mode in ("input", "random", "min_cutwidth"):
            c = k_hists[mode]
            tail = sum(v for k, v in c.items() if k >= 5)
            buckets = "  ".join(f"k={k}:{c[k]}" for k in range(5))
            print(f"  {mode:<18} {buckets}  k>=5:{tail}")
        print()
        n_cmp = sum(k_hists["min_cutwidth"].values())
        print(f"min_cutwidth vs input (n={n_cmp}):")
        print(
            f"  k_eff: improved={improved_k} ({100.0 * improved_k / max(1, n_cmp):.2f}%), "
            f"worsened={worsened_k} ({100.0 * worsened_k / max(1, n_cmp):.2f}%)"
        )
        print(
            f"  d_max: improved={improved_d} ({100.0 * improved_d / max(1, n_cmp):.2f}%), "
            f"worsened={worsened_d} ({100.0 * worsened_d / max(1, n_cmp):.2f}%)"
        )

        if args.show_examples > 0 and examples:
            print()
            print(
                f"Top {len(examples)} before/after examples (ranked by d_max then k_eff reduction):"
            )
            for idx, (_, in_smi, mc_smi, in_t, mc_t) in enumerate(examples, start=1):
                print(f"  [{idx}] input:        {in_smi}")
                print(f"      (k_eff={in_t[0]}, d_max={in_t[1]}, span={in_t[2]})")
                print(f"      min_cutwidth: {mc_smi}")
                print(f"      (k_eff={mc_t[0]}, d_max={mc_t[1]}, span={mc_t[2]})")

        if tail_fh is not None:
            print()
            print(
                f"Tail dumped to {args.dump_tail}: {tail_written} SMILES "
                f"(k_eff>={args.tail_k} or d_max>={args.tail_d})"
            )
    finally:
        if tail_fh is not None:
            tail_fh.close()


if __name__ == "__main__":
    main()
