"""Incremental mask, closing-budget admissibility, stateful machine, and BFS oracle tests."""

import random
import time
from collections import deque

import pytest
from hypothesis import given
from hypothesis import strategies as st
from hypothesis.stateful import RuleBasedStateMachine, initialize, invariant, rule

from smiles_grammar.grammar import parse_smiles
from smiles_grammar.linearize import serialize_dfs
from smiles_grammar.mask import (
    ALL_LAYERS,
    DEFAULT_VOCAB,
    KEKULE_VOCAB,
    IncrementalSmilesMask,
    tokenize_smiles,
)
from smiles_grammar.types import MolecularGraph
from strategies import (
    ALL_LAYER_SUBSETS,
    AROM_AND_BRACKET_FRAGMENTS,
    HARD_CHEMISTRY_RDKIT_SMILES,
    valid_simple_molecular_graphs,
)


def _layer_sets(mask: IncrementalSmilesMask) -> list[set[str]]:
    order = [
        frozenset({"syntax"}),
        frozenset({"syntax", "ring_balance"}),
        frozenset({"syntax", "ring_balance", "simple_graph"}),
        ALL_LAYERS,
    ]
    out: list[set[str]] = []
    for lyr in order:
        probe = IncrementalSmilesMask(vocab=mask.vocab, layers=lyr)
        probe._state = mask._state.copy()
        out.append(probe.valid_next_tokens())
    return out


def _bfs_state_key(mask: IncrementalSmilesMask, layers: frozenset[str]) -> tuple[object, ...]:
    """Exact state-equivalence key for deduplicating bounded BFS over MaskState."""
    st = mask._state
    check_val = "valence" in layers
    check_simple = "simple_graph" in layers
    active: list[int] = []
    if st.prev_atom is not None:
        active.append(st.prev_atom)
    for anc in st.branch_stack:
        if anc not in active:
            active.append(anc)
    for info in st.open_rings.values():
        if info.atom_id not in active:
            active.append(info.atom_id)
    remap = {aid: i for i, aid in enumerate(active)}
    rem_val = (
        tuple(
            -1
            if st.max_valence[aid] is None
            else max(0, st.max_valence[aid] - st.used_valence[aid])
            for aid in active
        )
        if check_val
        else ()
    )
    open_r = tuple(
        sorted((lbl, remap[info.atom_id], info.bond_sym) for lbl, info in st.open_rings.items())
    )
    edges = (
        tuple(
            sorted(
                (min(remap[u], remap[v]), max(remap[u], remap[v]))
                for u, v in st.existing_edges
                if u in remap and v in remap
            )
        )
        if check_simple
        else ()
    )
    return (
        st.next_atom_id > 0,
        remap[st.prev_atom] if st.prev_atom is not None else -1,
        st.pending_bond,
        st.expect_atom_after_bond,
        st.expect_atom_after_dot,
        st.expect_atom_after_open_paren,
        st.bond_started_branch,
        tuple(remap[anc] for anc in st.branch_stack),
        open_r,
        edges,
        rem_val,
    )


def _bounded_shortest_completion(
    mask: IncrementalSmilesMask,
    layers: frozenset[str],
    *,
    max_depth: int = 6,
    max_states: int = 1500,
) -> list[str] | None:
    """Exact deduplicated bounded BFS oracle returning a shortest valid completion path."""
    start = mask.clone()
    start.layers = layers
    if start.can_accept():
        return []
    seen: set[tuple[object, ...]] = {_bfs_state_key(start, layers)}
    queue: deque[tuple[IncrementalSmilesMask, list[str]]] = deque([(start, [])])
    while queue and len(seen) < max_states:
        cur, path = queue.popleft()
        if len(path) >= max_depth:
            continue
        for tok in cur.vocab:
            if not cur._allows(tok, layers):
                continue
            nxt = cur.clone()
            nxt.layers = layers
            if not nxt.step(tok):
                continue
            new_path = [*path, tok]
            if nxt.can_accept():
                return new_path
            key = _bfs_state_key(nxt, layers)
            if key in seen:
                continue
            seen.add(key)
            queue.append((nxt, new_path))
            if len(seen) >= max_states:
                break
    return None


class TestMaskAndBudgetCore:
    def test_empty_vocab_and_zero_budget_mask(self) -> None:
        m_empty = IncrementalSmilesMask(vocab=())
        assert m_empty.valid_next_tokens() == set()
        assert not m_empty.can_accept()

        m = IncrementalSmilesMask(vocab=DEFAULT_VOCAB)
        assert m.valid_next_tokens(max_remaining_tokens=0) == set()
        before = m._state.copy()
        assert m.allows_subword("") is False
        assert m.step_subword("") is False
        assert m._state == before
        assert not m.can_accept()

    def test_accepts_valid_smiles_and_single_token(self) -> None:
        for smi in ("C", "CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O", "[nH]1cccc1"):
            mask = IncrementalSmilesMask()
            for tok in tokenize_smiles(smi):
                assert tok in mask.valid_next_tokens(), f"Blocked {tok!r} in {smi}"
                assert mask.step(tok)
            assert mask.can_accept(), f"Refused EOF on {smi}"

    def test_blocks_invalid_transitions_and_reserves_ring_valence(self) -> None:
        m = IncrementalSmilesMask()
        assert m.step("C")
        assert m.step("=")
        assert ")" not in m.valid_next_tokens()
        assert "(" not in m.valid_next_tokens()
        assert not m.can_accept()

        m = IncrementalSmilesMask()
        assert m.step("C")
        assert m.step("1")
        assert "1" not in m.valid_next_tokens()

        m = IncrementalSmilesMask()
        assert m.step("[CH3]")
        assert "=" not in m.valid_next_tokens()
        assert "#" not in m.valid_next_tokens()

        m = IncrementalSmilesMask()
        assert m.step("[CH3]")
        assert m.step("1")
        assert "C" not in m.valid_next_tokens()

    def test_clone_reset_and_atomic_subword_rollback(self) -> None:
        m1 = IncrementalSmilesMask()
        assert m1.step("C")
        m2 = m1.clone()
        assert m2.step("1")
        assert m1.can_accept()
        assert not m2.can_accept()
        assert m1.step("=")
        assert not m1.can_accept()
        assert m2.step("C")
        assert m2.step("C")
        assert m2.step("1")
        assert m2.can_accept()

        fresh = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        m = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        for tok in ("C", "1", "C", "(", "O"):
            assert m.step(tok)
        m.reset()
        assert m.valid_next_tokens() == fresh.valid_next_tokens()
        assert m.can_accept() == fresh.can_accept()

        m_sub = IncrementalSmilesMask()
        assert m_sub.step_subword("CC")
        assert m_sub.allows_subword("(=O)")
        assert m_sub.step_subword("(=O)")
        before = m_sub._state.copy()
        assert not m_sub.allows_subword("=)")
        assert not m_sub.step_subword("=)")
        assert m_sub._state == before
        assert m_sub.step("O")
        assert m_sub.can_accept()

        m_sub2 = IncrementalSmilesMask()
        assert m_sub2.step("C")
        before2 = m_sub2._state.copy()
        for sub in ("C", "(=O)O", "1CC1", "=)", "11", "(C"):
            expected = m_sub2.clone().step_subword(sub)
            assert m_sub2.allows_subword(sub) is expected
            assert m_sub2._state == before2

    def test_garbage_subword_budget_and_layer_subsets(self) -> None:
        m = IncrementalSmilesMask()
        for garbage in ("[Xx]", "hello", "[unclosed", "C%1", "C\u00b2", "Q", "!"):
            assert m.allows_subword(garbage) is False
            assert m.step_subword(garbage) is False

        m_b = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        assert m_b.allows_subword("CCO", max_remaining_tokens=1) is False
        assert m_b.allows_subword("CCO", max_remaining_tokens=2) is False
        assert m_b.allows_subword("CCO", max_remaining_tokens=3) is True
        assert m_b.allows_subword("C1", max_remaining_tokens=2) is False

        m_nosyn = IncrementalSmilesMask(layers=frozenset())
        assert m_nosyn.step("(") is False
        assert m_nosyn.step(")") is False
        assert m_nosyn.step("1") is False
        m_simple = IncrementalSmilesMask(layers=frozenset({"simple_graph"}))
        assert m_simple.step_subword("C1.1") is False

        m_val = IncrementalSmilesMask(layers=frozenset({"valence"}))
        for tok in m_val.valid_next_tokens():
            assert m_val.clone().step(tok)

    def test_metal_wildcard_hypervalent_i_and_self_loop_valence(self) -> None:
        for smi in ("[WH6](P)(P)P", "*(C)(C)(C)(C)(C)(C)(C)(C)C"):
            assert parse_smiles(smi).all_ok
            m = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=ALL_LAYERS)
            for tok in tokenize_smiles(smi):
                assert m.step(tok)
            assert m.can_accept()

        m_i = IncrementalSmilesMask(
            vocab=KEKULE_VOCAB, layers=ALL_LAYERS, allow_hypervalent_iodine=True
        )
        assert m_i._vocab_max_val == 6
        assert m_i.step_subword("O1CC2=C(I1C)C=CC=C2")
        assert m_i.can_accept()
        for bad_i in ("FI(F)(F)(F)(F)F", "O=I(=O)(=O)O"):
            probe = m_i.clone()
            assert not (all(probe.step(t) for t in tokenize_smiles(bad_i)) and probe.can_accept())

        layers_ns = frozenset({"syntax", "ring_balance", "valence"})
        for bad_loop in ("[CH]1=1", "C1#1"):
            m_loop = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=layers_ns)
            assert not (m_loop.step_subword(bad_loop) and m_loop.can_accept())

    @pytest.mark.parametrize(
        "bad",
        ["[CH5]", "[OH3]", "[HH-]", "[OH-2]", "[SH2-2]", "[CH4+]", "CCO.[CH5]"],
    )
    def test_rejects_overvalent_bracket_atoms_without_prev_atom(self, bad: str) -> None:
        assert not parse_smiles(bad).valence_ok
        m = IncrementalSmilesMask(vocab=(bad, "C", "."), layers=ALL_LAYERS)
        assert not m.allows_subword(bad)
        assert not m.step_subword(bad)

    def test_closing_budget_exact_and_hard_regressions(self) -> None:
        m = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        for tok in ("C", "1", "C", "(", "C"):
            assert m.step(tok)
        assert m.valid_next_tokens(max_remaining_tokens=2) == {"1"}
        assert m.valid_next_tokens(max_remaining_tokens=1) == set()

        m2 = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        for tok in ("C", "1", "C", "C", "(", "C"):
            assert m2.step(tok)
        allowed = m2.valid_next_tokens(max_remaining_tokens=2)
        assert {"1", ")"} <= allowed
        assert "C" not in allowed
        assert m2.valid_next_tokens(max_remaining_tokens=1) == set()

        m3 = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        for tok in ("C", "1", "C", "C", "="):
            assert m3.step(tok)
        assert m3.min_tokens_to_close() == 1

        # Opener multiplicity & v_max=2/3 edge cases
        for smi in ("CS=1=2C3CC1C23", "C=1=2.C3CC1C23"):
            for vocab in (KEKULE_VOCAB, DEFAULT_VOCAB):
                toks = tokenize_smiles(smi)
                m_op = IncrementalSmilesMask(vocab=vocab, layers=ALL_LAYERS)
                for i, tok in enumerate(toks):
                    assert tok in m_op.valid_next_tokens(max_remaining_tokens=len(toks) - i)
                    assert m_op.step(tok)
                assert m_op.can_accept()

        m_b = IncrementalSmilesMask(
            vocab=("B", ".", "1", "2", "3", "4", "5", "6"), layers=ALL_LAYERS
        )
        toks_b = tokenize_smiles("B12.B34.B56.B135.B246")
        for i, tok in enumerate(toks_b):
            assert tok in m_b.valid_next_tokens(max_remaining_tokens=len(toks_b) - i)
            assert m_b.step(tok)
        assert m_b.can_accept()

        m_oov = IncrementalSmilesMask(vocab=("O", "(", ")", "1", "2"), layers=ALL_LAYERS)
        assert m_oov.allows_subword("C12C", max_remaining_tokens=10)

        # Free-ring-open pending bond cases
        m_p = IncrementalSmilesMask(vocab=("F", ")", "=", "1", "2"), layers=ALL_LAYERS)
        assert m_p.step_subword("C-2CS(CC")
        for i, tok in enumerate(("=", "1", ")", "2", "1")):
            assert tok in m_p.valid_next_tokens(max_remaining_tokens=5 - i)
            assert m_p.step(tok)
        assert m_p.can_accept()

        m_s = IncrementalSmilesMask(vocab=("O", "(", ")", "-", "1", "2", "3"), layers=ALL_LAYERS)
        assert m_s.step_subword("C12S")
        tail_s = ("-", "3", "(", "O", "1", ")", "(", "O", "2", ")", "O", "O", "3")
        for i, tok in enumerate(tail_s):
            assert tok in m_s.valid_next_tokens(max_remaining_tokens=len(tail_s) - i)
            assert m_s.step(tok)
        assert m_s.can_accept()

        # Non-simple multi-ring branch
        for layers in (
            frozenset({"syntax", "ring_balance"}),
            frozenset({"syntax", "ring_balance", "valence"}),
        ):
            m_ns = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=layers)
            for tok in ("S", "1", "2", "3"):
                assert m_ns.step(tok)
            for i, tok in enumerate(("(", "C", "1", "2", "3", ")")):
                assert tok in m_ns.valid_next_tokens(max_remaining_tokens=6 - i)
                assert m_ns.step(tok)
            assert m_ns.can_accept()

    def test_non_syntax_admissibility_termination_and_no_hang(self) -> None:
        layers_ns = frozenset({"ring_balance", "simple_graph", "valence"})

        cases = [
            (("O", ".", "(", ")", "=", "1"), "", ("O", "=", "1", ".", "O", "(", "=", "1", ")")),
            (KEKULE_VOCAB, "C123OC(", (")", "1", "C", "2", "C", "3")),
            (KEKULE_VOCAB, "C1CC(.)=", ("1", "C")),
            (("F", ".", "=", "1"), "C1=.", ("F", "1")),
            (("O", "-", "1"), "O-1.B=", ("-", "1")),
            (("O", ".", ")", "1", "2"), "C=1.C=2.O(", (".", "O", "1", ".", "O", "2", ")")),
            (("O", ".", "-", "=", "(", ")", "1"), "O-1.O=(", ("-", "1", ")")),
            (("O", "-", "1", "2", "(", ")"), "B12B-", ("(", "O", "1", ")", "O", "2")),
            (
                ("O", "(", ")", "-", "1", "2", "3"),
                "C123(C-",
                ("(", "O", "1", ")", "(", "O", "2", ")", "O", "3", ")"),
            ),
            (("[CH4]", "-", ")", "1", "2"), "C12CC(O-(", ("1", ")", ")", "-", "2")),
        ]
        for vocab, prefix, tail in cases:
            m = IncrementalSmilesMask(vocab=vocab, layers=layers_ns)
            if prefix:
                assert m.step_subword(prefix)
            for i, tok in enumerate(tail):
                assert tok in m.valid_next_tokens(max_remaining_tokens=len(tail) - i)
                assert m.step(tok)
            assert m.can_accept()

        # Depth, exponential, and factorial non-syntax termination guards
        m_depth = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        assert m_depth.step_subword("C(" * 1000)
        assert m_depth.min_tokens_to_close(layers=layers_ns) == 1001

        m_exp = IncrementalSmilesMask(
            vocab=DEFAULT_VOCAB, layers=frozenset({"ring_balance", "simple_graph"})
        )
        assert m_exp.step_subword("C123=" + "(" * 25)
        assert m_exp.min_tokens_to_close() == 32

        m_fact = IncrementalSmilesMask(
            vocab=("F", "(", ")", *(str(d) for d in range(10))), layers=layers_ns
        )
        assert m_fact.step_subword("C1.C2.C3.C4.C5.C6.C7.C8.C9.C0.*()")
        assert m_fact.min_tokens_to_close() <= 11

        # Combined high open-ring count + deep branch stack + non-syntax bond latency guards
        rings_20 = [*range(10), *(f"%{i}" for i in range(10, 20))]
        ring_prefix = "".join(f"C{r}." for r in rings_20)
        for depth in (250, 1000):
            m_lat = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=layers_ns)
            assert m_lat.step_subword(f"{ring_prefix}O" + "(O" * depth + "(C-(")
            t0 = time.perf_counter()
            est = m_lat.min_tokens_to_close()
            elapsed = time.perf_counter() - t0
            assert elapsed < 1.0, f"R=20, B={depth} took {elapsed:.3f}s (est={est})"
            assert est >= depth + 1

        # Chord-poisoned rem=1 non-syntax latency guards (R=20, B=250/1000)
        paired_rings = "".join(f"S={rings_20[2 * i]}={rings_20[2 * i + 1]}." for i in range(10))
        for depth in (250, 1000):
            m_chord = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=layers_ns)
            assert m_chord.step_subword(f"{paired_rings}B%99" + "(B" * (depth - 1) + "(C%99(O-(")
            t0 = time.perf_counter()
            est = m_chord.min_tokens_to_close()
            elapsed = time.perf_counter() - t0
            assert elapsed < 1.0, f"Chord R=20, B={depth} took {elapsed:.3f}s (est={est})"
            assert est >= depth + 1

        # ALL_LAYERS deep-branch valid_next_tokens latency guard
        m_all = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=ALL_LAYERS)
        assert m_all.step_subword(f"{paired_rings}O" + "(B" * 1000)
        t0 = time.perf_counter()
        allowed_all = m_all.valid_next_tokens(max_remaining_tokens=2000)
        elapsed = time.perf_counter() - t0
        assert elapsed < 1.0, f"ALL_LAYERS R=20, B=1000 valid_next_tokens took {elapsed:.3f}s"
        assert allowed_all

    def test_budget_dedup_admissibility_regressions(self) -> None:
        # Mixed-order dead open rings under ALL_LAYERS: closing '=' ring '2' retires order 2.
        m_dead = IncrementalSmilesMask(vocab=("F", "=", "1", "2"), layers=ALL_LAYERS)
        assert m_dead.step_subword("C1.C=2.B")
        assert "=" in m_dead.valid_next_tokens(max_remaining_tokens=3)
        assert m_dead.step("=")
        assert m_dead.min_tokens_to_close() == 2
        for i, tok in enumerate(("2", "1")):
            assert tok in m_dead.valid_next_tokens(max_remaining_tokens=2 - i)
            assert m_dead.step(tok)
        assert m_dead.can_accept()

        # Non-simple pop_probe with valence on: ring-owning vs non-ring-owning ancestor.
        query_layers = frozenset({"ring_balance", "valence"})
        m_pop = IncrementalSmilesMask(
            vocab=("F", "=", "(", ")", "1"), layers=frozenset({"ring_balance"})
        )
        assert m_pop.step_subword("F(C(N1(O=")
        assert m_pop.min_tokens_to_close(layers=query_layers) == 4
        m_pop.layers = query_layers
        for i, tok in enumerate((")", ")", "1", ")")):
            assert tok in m_pop.valid_next_tokens(layers=query_layers, max_remaining_tokens=4 - i)
            assert m_pop.step(tok)
        assert m_pop.can_accept()

        # Dead open ring created inside a closed branch shares an edge with a live ancestor.
        m_br = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=ALL_LAYERS)
        assert m_br.step_subword("C2.C(C1)(O")
        assert "-" in m_br.valid_next_tokens(max_remaining_tokens=4)
        assert m_br.step("-")
        assert m_br.min_tokens_to_close() == 3
        for i, tok in enumerate(("1", ")", "2")):
            assert tok in m_br.valid_next_tokens(max_remaining_tokens=3 - i)
            assert m_br.step(tok)
        assert m_br.can_accept()

    @pytest.mark.parametrize("prefix", ["C1[CH5](F", "C1F(C)(F"])
    def test_budget_negative_rem_clamp(self, prefix: str) -> None:
        m = IncrementalSmilesMask(
            vocab=("F", ".", ")", "1"),
            layers=frozenset({"syntax", "ring_balance", "simple_graph"}),
        )
        assert m.step_subword(prefix)
        assert m.allows_subword(").F1", layers=ALL_LAYERS, max_remaining_tokens=4)
        assert m.allows_subword(")", layers=ALL_LAYERS, max_remaining_tokens=4)
        assert ")" in m.valid_next_tokens(layers=ALL_LAYERS, max_remaining_tokens=4)

    def test_hard_chemistry_mask_tight_budget_completeness(self) -> None:
        vocab_set = set(DEFAULT_VOCAB)
        checked = 0
        for smi in HARD_CHEMISTRY_RDKIT_SMILES:
            toks = tokenize_smiles(smi)
            if any(tok not in vocab_set for tok in toks):
                continue
            checked += 1
            m = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=ALL_LAYERS)
            for i, tok in enumerate(toks):
                assert tok in m.valid_next_tokens(max_remaining_tokens=len(toks) - i)
                assert m.step(tok)
            assert m.can_accept()
        assert checked >= 15

    def test_kekule_budget_rollouts_all_valid(self) -> None:
        rng = random.Random(123)
        max_len = 30
        for _ in range(50):
            mask = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
            toks: list[str] = []
            for step in range(max_len):
                allowed = sorted(mask.valid_next_tokens(max_remaining_tokens=max_len - step))
                assert allowed
                tok = rng.choice(allowed)
                assert mask.step(tok)
                toks.append(tok)
                if len(toks) >= 6 and mask.can_accept() and rng.random() < 0.25:
                    break
            assert parse_smiles("".join(toks)).all_ok


class MaskStatefulMachine(RuleBasedStateMachine):
    """Stateful property test exercising random transitions, layer switches, and rollbacks."""

    def __init__(self) -> None:
        super().__init__()
        self.mask = IncrementalSmilesMask(vocab=("C", "O", "F", "-", "=", "(", ")", ".", "1", "2"))

    @initialize(layers=st.sampled_from(ALL_LAYER_SUBSETS))
    def init_layers(self, layers: frozenset[str]) -> None:
        self.mask = IncrementalSmilesMask(
            vocab=("C", "O", "F", "-", "=", "(", ")", ".", "1", "2"),
            layers=layers,
        )

    @rule(tok=st.sampled_from(["C", "O", "F", "[CH5]", "-", "=", "(", ")", ".", "1", "2", "3"]))
    def try_step(self, tok: str) -> None:
        before = self.mask._state.copy()
        ok = self.mask.step(tok)
        if not ok:
            assert self.mask._state == before

    @rule(layers=st.sampled_from(ALL_LAYER_SUBSETS))
    def switch_layers(self, layers: frozenset[str]) -> None:
        self.mask.layers = layers

    @rule()
    def do_reset(self) -> None:
        self.mask.reset()

    @invariant()
    def valid_next_matches_clone_step(self) -> None:
        for tok in self.mask.valid_next_tokens():
            assert self.mask.clone().step(tok)

    @invariant()
    def can_accept_implies_zero_budget(self) -> None:
        if self.mask.can_accept():
            assert self.mask.min_tokens_to_close() == 0

    @invariant()
    def bounded_non_negative_estimate(self) -> None:
        assert self.mask.min_tokens_to_close() >= 0


TestMaskStateful = MaskStatefulMachine.TestCase


class TestMaskAndBudgetProperties:
    @given(g=valid_simple_molecular_graphs(), data=st.data())
    def test_mask_replay_soundness_monotonicity_and_subword_invariance(
        self, g: MolecularGraph, data: st.DataObject
    ) -> None:
        smi = serialize_dfs(g, strategy="min_cutwidth")
        toks = tokenize_smiles(smi)
        m = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        for tok in toks:
            s_syn, s_ring, s_simp, s_val = _layer_sets(m)
            assert s_syn >= s_ring >= s_simp >= s_val
            assert tok in s_val
            assert m.step(tok)
        assert m.can_accept()

        cuts = [0]
        pos = 0
        while pos < len(toks):
            pos += data.draw(st.integers(min_value=1, max_value=max(1, len(toks) - pos)))
            cuts.append(pos)
        m_sub = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        for i in range(len(cuts) - 1):
            chunk = "".join(toks[cuts[i] : cuts[i + 1]])
            before = m_sub._state.copy()
            assert m_sub.allows_subword(chunk)
            assert m_sub._state == before
            assert m_sub.step_subword(chunk)
        assert m_sub.can_accept() == m.can_accept()
        assert m_sub.valid_next_tokens() == m.valid_next_tokens()

    @given(g=valid_simple_molecular_graphs())
    def test_mask_tight_budget_completeness(self, g: MolecularGraph) -> None:
        for strat in ("canonical_order", "min_cutwidth"):
            smi = serialize_dfs(g, strategy=strat)
            toks = tokenize_smiles(smi)
            m = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
            for i, tok in enumerate(toks):
                assert tok in m.valid_next_tokens(max_remaining_tokens=len(toks) - i)
                assert m.step(tok)
            assert m.can_accept()

    @given(data=st.data(), max_len=st.integers(min_value=6, max_value=24))
    def test_kekule_mask_interactive_rollouts_are_valid(
        self, data: st.DataObject, max_len: int
    ) -> None:
        m = IncrementalSmilesMask(vocab=KEKULE_VOCAB, layers=ALL_LAYERS)
        toks: list[str] = []
        for step in range(max_len):
            allowed = sorted(m.valid_next_tokens(max_remaining_tokens=max_len - step))
            if not allowed:
                break
            tok = data.draw(st.sampled_from(allowed))
            assert m.step(tok)
            toks.append(tok)
            if m.can_accept():
                smi = "".join(toks)
                res = parse_smiles(smi)
                assert res.all_ok, f"Invalid rollout {smi!r}: {res.errors}"
                try:
                    from rdkit import Chem
                except ImportError:
                    Chem = None  # noqa: N806
                if Chem is not None and "[S+]" in smi and "N" not in smi:
                    assert Chem.MolFromSmiles(smi) is not None
                if step >= 5 and data.draw(st.booleans()):
                    break

    @given(
        frags=st.lists(st.sampled_from(AROM_AND_BRACKET_FRAGMENTS), min_size=1, max_size=4),
        joiners=st.lists(st.sampled_from([".", "-"]), min_size=0, max_size=3),
    )
    def test_mask_tight_budget_completeness_aromatic_and_brackets(
        self, frags: list[str], joiners: list[str]
    ) -> None:
        vocab_set = set(DEFAULT_VOCAB)
        parts = [frags[0]]
        for idx, frag in enumerate(frags[1:]):
            j = joiners[idx] if idx < len(joiners) else "."
            parts.append(j)
            parts.append(frag)
        smi = "".join(parts)
        if not parse_smiles(smi).all_ok:
            return
        toks = tokenize_smiles(smi)
        if any(tok not in vocab_set for tok in toks):
            return
        m = IncrementalSmilesMask(vocab=DEFAULT_VOCAB, layers=ALL_LAYERS)
        for i, tok in enumerate(toks):
            assert tok in m.valid_next_tokens(max_remaining_tokens=len(toks) - i)
            assert m.step(tok)
        assert m.can_accept()

    @given(
        atom=st.sampled_from([None, "[CH4]", "F", "O", "B", "C", "P", "S", "*"]),
        has_dot=st.booleans(),
        use_parens=st.booleans(),
        use_single=st.booleans(),
        extra_bond=st.sampled_from([None, "=", "#", "/", "\\", ":"]),
        n_rings=st.integers(min_value=1, max_value=3),
        prefix_layers=st.sampled_from(ALL_LAYER_SUBSETS),
        query_layers=st.sampled_from(ALL_LAYER_SUBSETS),
        prefix_toks=st.lists(
            st.sampled_from(["C", "O", "F", "B", "[CH5]", "-", "=", "(", ")", ".", "1", "2", "3"]),
            min_size=0,
            max_size=7,
        ),
    )
    def test_min_tokens_to_close_matches_exact_bfs_oracle(
        self,
        atom: str | None,
        has_dot: bool,
        use_parens: bool,
        use_single: bool,
        extra_bond: str | None,
        n_rings: int,
        prefix_layers: frozenset[str],
        query_layers: frozenset[str],
        prefix_toks: list[str],
    ) -> None:
        vocab_list: list[str] = []
        if atom is not None:
            vocab_list.append(atom)
        if use_single:
            vocab_list.append("-")
        vocab_list.extend(str(i) for i in range(1, n_rings + 1))
        if has_dot:
            vocab_list.append(".")
        if use_parens:
            vocab_list.extend(["(", ")"])
        if extra_bond is not None:
            vocab_list.append(extra_bond)
        vocab = tuple(vocab_list)
        m = IncrementalSmilesMask(vocab=vocab, layers=prefix_layers)
        for tok in prefix_toks:
            m.step(tok)

        shortest = _bounded_shortest_completion(m, query_layers, max_depth=6, max_states=1500)
        if shortest is None:
            return
        d_star = len(shortest)
        est = m.min_tokens_to_close(layers=query_layers)
        assert est <= d_star, (
            f"Overestimate {est} > true shortest {d_star} "
            f"(shortest={shortest!r}, prefix={prefix_toks!r}, vocab={vocab!r}, "
            f"prefix_layers={sorted(prefix_layers)}, query_layers={sorted(query_layers)})"
        )
        probe = m.clone()
        probe.layers = query_layers
        for i, tok in enumerate(shortest):
            allowed = probe.valid_next_tokens(layers=query_layers, max_remaining_tokens=d_star - i)
            assert tok in allowed, (
                f"Blocked shortest-path token {tok!r} at step {i}/{d_star} "
                f"(shortest={shortest!r}, prefix={prefix_toks!r}, vocab={vocab!r}, "
                f"query_layers={sorted(query_layers)})"
            )
            assert probe.step(tok)
        assert probe.can_accept()

    @given(
        dead_rings=st.lists(
            st.sampled_from(["C1.", "C=1.", "C#1.", "C2.", "C=2.", "C#2.", "C3.", "C=3."]),
            min_size=0,
            max_size=3,
        ),
        branch_segs=st.lists(
            st.sampled_from(["F(", "C(", "O(", "N1(", "C=1(", "C(C1)(", "C(C=1)(", "C(C2)("]),
            min_size=0,
            max_size=4,
        ),
        tip_atom=st.sampled_from(["B", "C", "O", "F"]),
        pending_bond=st.sampled_from(["-", "=", "#"]),
        vocab_atom=st.sampled_from(["F", "C", "O", "B"]),
        has_dot=st.booleans(),
        prefix_layers=st.sampled_from(ALL_LAYER_SUBSETS),
        query_layers=st.sampled_from(ALL_LAYER_SUBSETS),
    )
    def test_budget_dedup_structured_prefixes_match_bfs_oracle(
        self,
        dead_rings: list[str],
        branch_segs: list[str],
        tip_atom: str,
        pending_bond: str,
        vocab_atom: str,
        has_dot: bool,
        prefix_layers: frozenset[str],
        query_layers: frozenset[str],
    ) -> None:
        vocab_list = [vocab_atom, "-", "=", "#", "(", ")", "1", "2", "3"]
        if has_dot:
            vocab_list.append(".")
        vocab = tuple(vocab_list)
        m = IncrementalSmilesMask(vocab=vocab, layers=prefix_layers)
        prefix = "".join(dead_rings) + "".join(branch_segs) + tip_atom + pending_bond
        for tok in tokenize_smiles(prefix):
            m.step(tok)

        shortest = _bounded_shortest_completion(m, query_layers, max_depth=6, max_states=1500)
        if shortest is None:
            return
        d_star = len(shortest)
        est = m.min_tokens_to_close(layers=query_layers)
        assert est <= d_star, (
            f"Overestimate {est} > true shortest {d_star} "
            f"(shortest={shortest!r}, prefix={prefix!r}, vocab={vocab!r}, "
            f"prefix_layers={sorted(prefix_layers)}, query_layers={sorted(query_layers)})"
        )
        probe = m.clone()
        probe.layers = query_layers
        for i, tok in enumerate(shortest):
            allowed = probe.valid_next_tokens(layers=query_layers, max_remaining_tokens=d_star - i)
            assert tok in allowed, (
                f"Blocked shortest-path token {tok!r} at step {i}/{d_star} "
                f"(shortest={shortest!r}, prefix={prefix!r}, vocab={vocab!r}, "
                f"query_layers={sorted(query_layers)})"
            )
            assert probe.step(tok)
        assert probe.can_accept()
