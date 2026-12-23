"""Benchmark factorized IncrementalSmilesMask latency, pruning, and rollout validity."""

import argparse
import random
import time
from pathlib import Path

from probe_cutwidth import DEFAULT_INPUT, load_smiles
from smiles_grammar.grammar import parse_smiles
from smiles_grammar.mask import (
    ALL_LAYERS,
    DEFAULT_VOCAB,
    KEKULE_VOCAB,
    IncrementalSmilesMask,
    tokenize_smiles,
)

LAYER_CONFIGS: list[tuple[str, frozenset[str]]] = [
    ("syntax", frozenset({"syntax"})),
    ("+ring_balance", frozenset({"syntax", "ring_balance"})),
    ("+simple_graph", frozenset({"syntax", "ring_balance", "simple_graph"})),
    ("+valence", ALL_LAYERS),
]


def _sample_rollout(
    rng: random.Random,
    layers: frozenset[str] | None,
    vocab: tuple[str, ...] = DEFAULT_VOCAB,
    use_budget: bool = False,
    max_len: int = 30,
    min_stop_len: int = 6,
) -> str:
    if layers is None:
        toks: list[str] = []
        for _ in range(max_len):
            toks.append(rng.choice(vocab))
            if len(toks) >= min_stop_len and rng.random() < 0.25:
                break
        return "".join(toks)

    mask = IncrementalSmilesMask(vocab=vocab, layers=layers)
    toks = []
    for step in range(max_len):
        remaining = (max_len - step) if use_budget else None
        allowed = sorted(mask.valid_next_tokens(max_remaining_tokens=remaining))
        if not allowed:
            break
        tok = rng.choice(allowed)
        if not mask.step(tok):
            break
        toks.append(tok)
        if len(toks) >= min_stop_len and mask.can_accept() and rng.random() < 0.25:
            break
    return "".join(toks)


def _run_rollouts(n_rollouts: int, seed: int) -> None:
    print()
    print(f"Random rollout validity demo (n={n_rollouts} strings/layer, max_len=30 tokens):")
    print(
        f"{'Layers':<20} {'N':>5} {'syntax%':>9} {'ring%':>9} "
        f"{'simple%':>9} {'valence%':>9} {'all_ok%':>9}"
    )
    print("-" * 78)

    kek_samples: list[str] = []
    configs: list[tuple[str, frozenset[str] | None, tuple[str, ...], bool]] = [
        ("unconstrained", None, DEFAULT_VOCAB, False),
        ("syntax", frozenset({"syntax"}), DEFAULT_VOCAB, False),
        ("+ring_balance", frozenset({"syntax", "ring_balance"}), DEFAULT_VOCAB, False),
        (
            "+simple_graph",
            frozenset({"syntax", "ring_balance", "simple_graph"}),
            DEFAULT_VOCAB,
            False,
        ),
        ("+valence", ALL_LAYERS, DEFAULT_VOCAB, False),
        ("+valence+budget", ALL_LAYERS, DEFAULT_VOCAB, True),
        ("kekule+val+budget", ALL_LAYERS, KEKULE_VOCAB, True),
    ]
    for idx, (name, layers, vocab, use_budget) in enumerate(configs):
        rng = random.Random(seed + idx)
        syn = ring = smp = val = all_ok = 0
        for _ in range(n_rollouts):
            smi = _sample_rollout(rng, layers, vocab=vocab, use_budget=use_budget)
            res = parse_smiles(smi)
            syn += int(res.syntax_ok)
            ring += int(res.ring_balance_ok)
            smp += int(res.simple_graph_ok)
            val += int(res.valence_ok)
            all_ok += int(res.all_ok)
            if name == "kekule+val+budget" and len(kek_samples) < 3:
                kek_samples.append(smi)

        denom = max(1, n_rollouts)
        print(
            f"{name:<20} {n_rollouts:>5d} {100.0 * syn / denom:>8.1f}% "
            f"{100.0 * ring / denom:>8.1f}% {100.0 * smp / denom:>8.1f}% "
            f"{100.0 * val / denom:>8.1f}% {100.0 * all_ok / denom:>8.1f}%"
        )

    if kek_samples:
        print()
        print("Sample kekule+val+budget masked rollouts:")
        for s in kek_samples:
            r = parse_smiles(s)
            status = (
                "all_ok" if r.all_ok else f"fail({','.join(e.split(':')[0] for e in r.errors[:2])})"
            )
            print(f"  {s}  [{status}]")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=None)
    parser.add_argument("--smiles-col", type=str, default="0")
    parser.add_argument("--delimiter", type=str, default=None)
    parser.add_argument("--skip-header", action="store_true")
    parser.add_argument("--limit", type=int, default=500)
    parser.add_argument("--rollouts", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    input_path: Path | None = (
        (DEFAULT_INPUT if DEFAULT_INPUT.exists() else None) if args.input is None else args.input
    )
    smiles_list = load_smiles(
        input_path,
        args.limit,
        smiles_col=args.smiles_col,
        delimiter=args.delimiter,
        skip_header=args.skip_header,
    )
    token_seqs = [tokenize_smiles(s) for s in smiles_list]
    vocab_size = len(DEFAULT_VOCAB)

    print(f"Source: {input_path if input_path is not None else 'builtin-sample'}")
    print(f"Vocab size: {vocab_size} tokens | Corpus slice: {len(smiles_list)} SMILES")
    print()
    print(
        f"{'Layers':<16} {'Steps':>7} {'ms/token':>10} {'tok/s':>10} "
        f"{'Avg allowed':>12} {'Pruned %':>10} {'Rejected':>10}"
    )
    print("-" * 82)

    for name, layers in LAYER_CONFIGS:
        mask = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=layers)
        steps = 0
        allowed_sum = 0
        rejected = 0
        t0 = time.perf_counter()
        for seq in token_seqs:
            mask.reset()
            failed = False
            for tok in seq:
                allowed = mask.valid_next_tokens()
                allowed_sum += len(allowed)
                steps += 1
                if not mask.step(tok):
                    rejected += 1
                    failed = True
                    break
            if not failed and not mask.can_accept():
                rejected += 1
        elapsed = time.perf_counter() - t0
        ms_per_tok = (elapsed * 1000.0) / max(1, steps)
        tok_per_s = steps / max(1e-9, elapsed)
        avg_allowed = allowed_sum / steps if steps else 0.0
        pruned_pct = 100.0 * (1.0 - avg_allowed / vocab_size) if steps else 0.0
        print(
            f"{name:<16} {steps:>7d} {ms_per_tok:>10.4f} {tok_per_s:>10.0f} "
            f"{avg_allowed:>12.2f} {pruned_pct:>9.2f}% {rejected:>10d}"
        )

    if args.rollouts > 0:
        _run_rollouts(args.rollouts, args.seed)


if __name__ == "__main__":
    main()
