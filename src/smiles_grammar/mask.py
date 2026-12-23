"""Factorized left-to-right incremental token mask for OpenSMILES."""

from functools import lru_cache
from typing import Self

from .budget import min_tokens_to_close as _min_tokens_to_close
from .chemistry import (
    AROMATIC_BRACKET_ELEMENTS,
    ELEMENTS,
    ORGANIC_ONE_CHAR_ALIPHATIC,
    ORGANIC_ONE_CHAR_AROMATIC,
    ORGANIC_TWO_CHAR,
    bond_min_order,
    bracket_max_valence,
    canonical_bond_mismatch,
    organic_max_valence,
)
from .grammar import BRACKET_RE, is_ascii_digit, parse_charge
from .types import MaskState, OpenRing

DEFAULT_ATOM_TOKENS: tuple[str, ...] = (
    "B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I",
    "b", "c", "n", "o", "p", "s",
    "[nH]", "[NH+]", "[NH2+]", "[NH3+]", "[O-]", "[S+]", "[C-]", "[CH]", "[CH2]", "[CH3]",
)  # fmt: skip
KEKULE_ATOM_TOKENS: tuple[str, ...] = (
    "B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I",
    "[NH+]", "[NH2+]", "[NH3+]", "[O-]", "[S+]", "[C-]", "[CH]", "[CH2]", "[CH3]",
)  # fmt: skip
DEFAULT_BOND_TOKENS: tuple[str, ...] = ("-", "=", "#", ":")
KEKULE_BOND_TOKENS: tuple[str, ...] = ("-", "=", "#")
DEFAULT_STRUCT_TOKENS: tuple[str, ...] = ("(", ")", ".")
DEFAULT_RING_TOKENS: tuple[str, ...] = tuple(str(d) for d in range(10)) + tuple(
    f"%{d:02d}" for d in range(10, 20)
)
DEFAULT_VOCAB: tuple[str, ...] = (
    DEFAULT_ATOM_TOKENS + DEFAULT_BOND_TOKENS + DEFAULT_STRUCT_TOKENS + DEFAULT_RING_TOKENS
)
KEKULE_VOCAB: tuple[str, ...] = (
    KEKULE_ATOM_TOKENS + KEKULE_BOND_TOKENS + DEFAULT_STRUCT_TOKENS + DEFAULT_RING_TOKENS
)
ALL_LAYERS = frozenset({"syntax", "ring_balance", "simple_graph", "valence"})

_BRACKET_META: dict[str, tuple[str, bool, int, int]] = {
    "[nH]": ("n", True, 1, 0),
    "[NH+]": ("N", False, 1, 1),
    "[NH2+]": ("N", False, 2, 1),
    "[NH3+]": ("N", False, 3, 1),
    "[O-]": ("O", False, 0, -1),
    "[S+]": ("S", False, 0, 1),
    "[C-]": ("C", False, 0, -1),
    "[CH]": ("C", False, 1, 0),
    "[CH2]": ("C", False, 2, 0),
    "[CH3]": ("C", False, 3, 0),
}


@lru_cache(maxsize=4096)
def is_valid_atom_token(tok: str) -> bool:
    """Return True if ``tok`` is a syntactically valid OpenSMILES atom token."""
    if tok == "*" or tok in ORGANIC_TWO_CHAR:
        return True
    if len(tok) == 1 and (tok in ORGANIC_ONE_CHAR_ALIPHATIC or tok in ORGANIC_ONE_CHAR_AROMATIC):
        return True
    if tok.startswith("[") and tok.endswith("]") and len(tok) >= 3:
        m = BRACKET_RE.fullmatch(tok[1:-1])
        if not m:
            return False
        sym = m.group("symbol")
        return sym == "*" or sym in ELEMENTS or sym in AROMATIC_BRACKET_ELEMENTS
    return False


@lru_cache(maxsize=4096)
def token_kind(tok: str) -> str:
    """Classify a SMILES token as ``(``, ``)``, ``.``, ``bond``, ``ring``, or ``atom``."""
    if tok in ("(", ")", "."):
        return tok
    if tok in ("-", "=", "#", ":", "/", "\\", "$"):
        return "bond"
    if len(tok) == 1 and is_ascii_digit(tok):
        return "ring"
    if len(tok) == 3 and tok[0] == "%" and is_ascii_digit(tok[1]) and is_ascii_digit(tok[2]):
        return "ring"
    return "atom"


def ring_label(tok: str) -> int:
    """Parse a single-digit or ``%NN`` ring token into its integer label."""
    return int(tok[1:]) if tok.startswith("%") else int(tok)


@lru_cache(maxsize=4096)
def atom_max_valence(tok: str, allow_hypervalent_iodine: bool = False) -> tuple[bool, int | None]:
    """Return ``(aromatic, max_allowed_valence_after_explicit_H)`` using shared rules."""
    if tok in _BRACKET_META:
        sym, arom, h_cnt, charge = _BRACKET_META[tok]
        base = bracket_max_valence(sym, aromatic=arom, charge=charge)
        return arom, None if base is None else base - h_cnt
    if tok in ORGANIC_ONE_CHAR_AROMATIC:
        v = organic_max_valence(tok, aromatic=True)
        return True, v
    if tok in ORGANIC_ONE_CHAR_ALIPHATIC or tok in ORGANIC_TWO_CHAR or tok == "*":
        v = organic_max_valence(
            tok, aromatic=False, allow_hypervalent_iodine=allow_hypervalent_iodine
        )
        return False, v
    if tok.startswith("[") and tok.endswith("]") and len(tok) >= 3:
        m = BRACKET_RE.fullmatch(tok[1:-1])
        if not m:
            return False, 0
        sym = m.group("symbol")
        arom = sym in AROMATIC_BRACKET_ELEMENTS
        hspec = m.group("hspec")
        h_cnt = 0 if hspec is None else (1 if hspec == "H" else int(hspec[1:]))
        charge = parse_charge(m.group("charge"))
        base = bracket_max_valence(sym, aromatic=arom, charge=charge)
        return arom, None if base is None else base - h_cnt
    return False, 0


def tokenize_smiles(smiles: str) -> list[str]:
    """Tokenize a SMILES string into the OpenSMILES units used by ``IncrementalSmilesMask``."""
    tokens: list[str] = []
    i, n = 0, len(smiles)
    while i < n:
        ch = smiles[i]
        if ch == "[":
            close = smiles.find("]", i + 1)
            if close == -1:
                tokens.append(smiles[i:])
                break
            tokens.append(smiles[i : close + 1])
            i = close + 1
        elif (
            ch == "%"
            and i + 2 < n
            and is_ascii_digit(smiles[i + 1])
            and is_ascii_digit(smiles[i + 2])
        ):
            tokens.append(smiles[i : i + 3])
            i += 3
        elif ch in ("C", "B") and i + 1 < n and smiles[i : i + 2] in ORGANIC_TWO_CHAR:
            tokens.append(smiles[i : i + 2])
            i += 2
        else:
            tokens.append(ch)
            i += 1
    return tokens


class IncrementalSmilesMask:
    """Factorized incremental OpenSMILES constraint checker for autoregressive decoding.

    ``vocab`` defines the candidate tokens returned by ``valid_next_tokens()`` and used for
    closing-budget lookahead; ``step()`` and ``allows_subword()`` advance any valid OpenSMILES
    token matching the active constraint layers.
    """

    def __init__(
        self,
        vocab: tuple[str, ...] | list[str] = DEFAULT_VOCAB,
        layers: frozenset[str] = ALL_LAYERS,
        *,
        allow_hypervalent_iodine: bool = False,
    ) -> None:
        self.vocab = tuple(vocab)
        self.layers = frozenset(layers)
        self.allow_hypervalent_iodine = allow_hypervalent_iodine
        self._state = MaskState()
        atom_vals = [
            atom_max_valence(t, allow_hypervalent_iodine)[1]
            for t in self.vocab
            if token_kind(t) == "atom" and is_valid_atom_token(t)
        ]
        self._vocab_max_val = (
            10**6
            if any(v is None for v in atom_vals)
            else max((v for v in atom_vals if v is not None and v >= 0), default=0)
        )
        self._has_dot = "." in self.vocab
        self._ring_labels: frozenset[int] = frozenset(
            ring_label(t) for t in self.vocab if token_kind(t) == "ring"
        )

    def reset(self) -> None:
        self._state = MaskState()

    def clone(self) -> Self:
        m = type(self)(
            self.vocab, self.layers, allow_hypervalent_iodine=self.allow_hypervalent_iodine
        )
        m._state = self._state.copy()
        return m

    def _allows(self, tok: str, layers: frozenset[str]) -> bool:
        st = self._state
        kind = token_kind(tok)
        check_syntax = "syntax" in layers
        check_ring = "ring_balance" in layers
        check_simple = "simple_graph" in layers
        check_val = "valence" in layers

        if kind == "bond":
            if st.prev_atom is None:
                return False
            if check_syntax and (st.pending_bond is not None or st.expect_atom_after_dot):
                return False
            if check_val:
                max_p = st.max_valence[st.prev_atom]
                return max_p is None or max_p - st.used_valence[st.prev_atom] >= bond_min_order(tok)
            return True

        if kind == ".":
            if st.prev_atom is None:
                return False
            return not (
                check_syntax
                and (
                    st.pending_bond is not None
                    or st.expect_atom_after_dot
                    or st.expect_atom_after_open_paren
                )
            )

        if kind == "(":
            if st.prev_atom is None:
                return False
            if check_syntax and (
                st.pending_bond is not None
                or st.expect_atom_after_dot
                or st.expect_atom_after_open_paren
            ):
                return False
            max_p = st.max_valence[st.prev_atom]
            return not (
                check_val and max_p is not None and max_p - st.used_valence[st.prev_atom] < 1
            )

        if kind == ")":
            if not st.branch_stack:
                return False
            return not (
                check_syntax
                and (
                    st.pending_bond is not None
                    or st.expect_atom_after_dot
                    or st.expect_atom_after_open_paren
                )
            )

        if kind == "ring":
            if st.prev_atom is None:
                return False
            if check_syntax and (
                st.expect_atom_after_dot
                or st.expect_atom_after_open_paren
                or st.bond_started_branch
            ):
                return False
            lbl = ring_label(tok)
            if lbl in st.open_rings:
                info = st.open_rings[lbl]
                if check_ring and canonical_bond_mismatch(info.bond_sym, st.pending_bond):
                    return False
                if check_simple:
                    if info.atom_id == st.prev_atom:
                        return False
                    ek = (min(info.atom_id, st.prev_atom), max(info.atom_id, st.prev_atom))
                    if ek in st.existing_edges:
                        return False
                if check_val:
                    resolved = info.bond_sym if info.bond_sym is not None else st.pending_bond
                    order = bond_min_order(resolved)
                    need_open = order - bond_min_order(info.bond_sym)
                    max_o = st.max_valence[info.atom_id]
                    if info.atom_id == st.prev_atom:
                        return (
                            max_o is None
                            or st.used_valence[info.atom_id] + need_open + order <= max_o
                        )
                    max_p = st.max_valence[st.prev_atom]
                    return (
                        max_o is None or st.used_valence[info.atom_id] + need_open <= max_o
                    ) and (max_p is None or st.used_valence[st.prev_atom] + order <= max_p)
            elif check_val:
                max_p = st.max_valence[st.prev_atom]
                return (
                    max_p is None
                    or st.used_valence[st.prev_atom] + bond_min_order(st.pending_bond) <= max_p
                )
            return True

        if not is_valid_atom_token(tok):
            return False
        if check_val:
            _arom, max_v = atom_max_valence(tok, self.allow_hypervalent_iodine)
            if max_v is not None and max_v < 0:
                return False
            if st.prev_atom is not None:
                need = bond_min_order(st.pending_bond)
                max_p = st.max_valence[st.prev_atom]
                return (max_p is None or st.used_valence[st.prev_atom] + need <= max_p) and (
                    max_v is None or need <= max_v
                )
        return True

    def min_tokens_to_close(self, layers: frozenset[str] | None = None) -> int:
        """Return an admissible lower bound on tokens needed from this state to reach ``can_accept()``."""
        return _min_tokens_to_close(self, layers)

    def valid_next_tokens(
        self,
        layers: frozenset[str] | None = None,
        max_remaining_tokens: int | None = None,
    ) -> set[str]:
        active = self.layers if layers is None else layers
        if max_remaining_tokens is None:
            return {tok for tok in self.vocab if self._allows(tok, active)}
        if max_remaining_tokens <= 0:
            return set()
        budget_after = max_remaining_tokens - 1
        out: set[str] = set()
        for tok in self.vocab:
            if not self._allows(tok, active):
                continue
            probe = self.clone()
            probe.layers = active
            if probe.step(tok) and probe.min_tokens_to_close(active) <= budget_after:
                out.add(tok)
        return out

    def allows_subword(
        self,
        piece: str,
        layers: frozenset[str] | None = None,
        max_remaining_tokens: int | None = None,
    ) -> bool:
        """Return True if a multi-glyph subword piece is valid from this state."""
        toks = tokenize_smiles(piece)
        if not toks or (max_remaining_tokens is not None and len(toks) > max_remaining_tokens):
            return False
        active = self.layers if layers is None else layers
        probe = self.clone()
        probe.layers = active
        if not probe.step_subword(piece, layers=active):
            return False
        if max_remaining_tokens is not None:
            return probe.min_tokens_to_close(active) <= max_remaining_tokens - len(toks)
        return True

    def step_subword(self, piece: str, layers: frozenset[str] | None = None) -> bool:
        """Atomically advance state by a multi-glyph subword piece (all-or-nothing)."""
        toks = tokenize_smiles(piece)
        if not toks:
            return False
        snapshot = self._state.copy()
        prev_layers = self.layers
        if layers is not None:
            self.layers = layers
        try:
            for tok in toks:
                if not self.step(tok):
                    self._state = snapshot
                    return False
        finally:
            self.layers = prev_layers
        return True

    def step(self, tok: str) -> bool:
        """Advance the incremental state by one token. Returns False if rejected."""
        if not self._allows(tok, self.layers):
            return False
        st = self._state
        kind = token_kind(tok)

        if kind == "bond":
            st.pending_bond = tok
            st.bond_started_branch = st.expect_atom_after_open_paren
            st.expect_atom_after_open_paren = False
            st.expect_atom_after_bond = True
            return True
        if kind == ".":
            st.prev_atom = None
            st.expect_atom_after_dot = True
            return True
        if kind == "(":
            if st.prev_atom is None:
                return False
            st.branch_stack.append(st.prev_atom)
            st.expect_atom_after_open_paren = True
            return True
        if kind == ")":
            if not st.branch_stack:
                return False
            st.prev_atom = st.branch_stack.pop()
            return True
        if kind == "ring":
            if st.prev_atom is None:
                return False
            lbl = ring_label(tok)
            bond_sym = st.pending_bond
            st.pending_bond = None
            st.expect_atom_after_bond = st.bond_started_branch = False
            if lbl in st.open_rings:
                info = st.open_rings.pop(lbl)
                resolved = info.bond_sym if info.bond_sym is not None else bond_sym
                order = bond_min_order(resolved)
                st.used_valence[info.atom_id] += order - bond_min_order(info.bond_sym)
                st.used_valence[st.prev_atom] += order
                st.existing_edges.add(
                    (min(info.atom_id, st.prev_atom), max(info.atom_id, st.prev_atom))
                )
            else:
                st.open_rings[lbl] = OpenRing(atom_id=st.prev_atom, bond_sym=bond_sym)
                st.used_valence[st.prev_atom] += bond_min_order(bond_sym)
            return True

        if not is_valid_atom_token(tok):
            return False
        aid = st.next_atom_id
        st.next_atom_id += 1
        _arom, max_v = atom_max_valence(tok, self.allow_hypervalent_iodine)
        st.max_valence[aid] = max_v
        st.used_valence[aid] = 0
        if st.prev_atom is not None:
            order = bond_min_order(st.pending_bond)
            st.used_valence[st.prev_atom] += order
            st.used_valence[aid] += order
            st.existing_edges.add((min(st.prev_atom, aid), max(st.prev_atom, aid)))
        st.prev_atom = aid
        st.pending_bond = None
        st.expect_atom_after_bond = False
        st.expect_atom_after_dot = False
        st.expect_atom_after_open_paren = False
        st.bond_started_branch = False
        return True

    def can_accept(self) -> bool:
        st = self._state
        if (
            st.next_atom_id == 0
            or st.expect_atom_after_bond
            or st.expect_atom_after_dot
            or st.expect_atom_after_open_paren
            or st.branch_stack
        ):
            return False
        return not ("ring_balance" in self.layers and st.open_rings)
