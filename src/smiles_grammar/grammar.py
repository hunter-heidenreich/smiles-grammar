"""Pure-Python LL(1) OpenSMILES parser and zero-allocation census scanner."""

import re

from .chemistry import (
    AROMATIC_BRACKET_ELEMENTS,
    BOND_SYMBOLS,
    ELEMENTS,
    ORGANIC_ONE_CHAR_ALIPHATIC,
    ORGANIC_ONE_CHAR_AROMATIC,
    ORGANIC_TWO_CHAR,
    canonical_bond_mismatch,
    check_valence,
    flip_dir,
)
from .kekule import check_kekulizable, demote_implicit_aromatic_bridges
from .types import (
    Atom,
    Bond,
    FastScanResult,
    MolecularGraph,
    ParseResult,
    WorkingMemoryMetrics,
)

BRACKET_RE = re.compile(
    r"\A"
    r"(?P<isotope>[0-9]{1,4})?"
    r"(?P<symbol>\*|se|as|[A-Z][a-z]?|[bcnops])"
    r"(?P<chiral>@@?|@TH[12]|@AL[12]|@SP[1-3]|@TB(?:[1-9]|1[0-9]|20)|@OH(?:[1-9]|[12][0-9]|30))?"
    r"(?P<hspec>H[0-9]?)?"
    r"(?P<charge>\+\+|--|[+-](?:1[0-5]|[0-9])?)?"
    r"(?::(?P<atom_class>[0-9]{1,9}))?"
    r"\Z",
    re.ASCII,
)


def is_ascii_digit(ch: str) -> bool:
    """Return True iff ``ch`` is an ASCII decimal digit ``'0'..'9'``."""
    return "0" <= ch <= "9"


def parse_charge(charge_str: str | None) -> int:
    """Parse an OpenSMILES bracket-atom charge field into a signed integer."""
    if not charge_str:
        return 0
    if charge_str.startswith("+"):
        if len(charge_str) == 1:
            return 1
        if charge_str[1:] and all(is_ascii_digit(c) for c in charge_str[1:]):
            return int(charge_str[1:])
        return len(charge_str)
    if charge_str.startswith("-"):
        if len(charge_str) == 1:
            return -1
        if charge_str[1:] and all(is_ascii_digit(c) for c in charge_str[1:]):
            return -int(charge_str[1:])
        return -len(charge_str)
    return 0


def parse_bracket_atom(content: str, atom_id: int) -> tuple[Atom | None, str | None]:
    """Parse the inside of a ``[...]`` OpenSMILES bracket atom."""
    m = BRACKET_RE.fullmatch(content)
    if not m:
        return None, f"Invalid bracket atom syntax: [{content}]"
    sym = m.group("symbol")
    if sym != "*" and sym not in ELEMENTS and sym not in AROMATIC_BRACKET_ELEMENTS:
        return None, f"Unknown element symbol in bracket atom: {sym}"
    isotope = int(m.group("isotope")) if m.group("isotope") is not None else None
    hspec = m.group("hspec")
    explicit_h = 0 if hspec is None else (1 if hspec == "H" else int(hspec[1:]))
    atom_class = int(m.group("atom_class")) if m.group("atom_class") is not None else None
    return (
        Atom(
            id=atom_id,
            symbol=sym,
            aromatic=sym in AROMATIC_BRACKET_ELEMENTS,
            bracket=True,
            raw=f"[{content}]",
            isotope=isotope,
            chiral=m.group("chiral"),
            explicit_h=explicit_h,
            charge=parse_charge(m.group("charge")),
            atom_class=atom_class,
        ),
        None,
    )


def parse_rnum(s: str, i: int) -> tuple[int | None, int, str | None]:
    """Parse a single-digit or ``%NN`` ring-closure label starting at index ``i``."""
    if i >= len(s):
        return None, i, "Expected ring closure number"
    ch = s[i]
    if is_ascii_digit(ch):
        return int(ch), i + 1, None
    if ch == "%":
        if i + 2 >= len(s) or not (is_ascii_digit(s[i + 1]) and is_ascii_digit(s[i + 2])):
            return None, i, f"Invalid two-digit ring label at position {i}"
        return int(s[i + 1 : i + 3]), i + 3, None
    return None, i, f"Unexpected ring label character '{ch}' at position {i}"


def parse_atom_token(s: str, i: int, atom_id: int) -> tuple[Atom | None, int, str | None]:
    """Parse an organic, wildcard, or bracket atom starting at index ``i``."""
    if i >= len(s):
        return None, i, "Expected atom"
    ch = s[i]
    if ch == "[":
        close = s.find("]", i + 1)
        if close == -1:
            return None, i, f"Unclosed '[' at position {i}"
        atom, err = parse_bracket_atom(s[i + 1 : close], atom_id)
        return (None, i, err) if err else (atom, close + 1, None)
    if ch == "*":
        return Atom(id=atom_id, symbol="*", raw="*"), i + 1, None
    if i + 1 < len(s) and s[i : i + 2] in ORGANIC_TWO_CHAR:
        sym = s[i : i + 2]
        return Atom(id=atom_id, symbol=sym, raw=sym), i + 2, None
    if ch in ORGANIC_ONE_CHAR_ALIPHATIC:
        return Atom(id=atom_id, symbol=ch, raw=ch), i + 1, None
    if ch in ORGANIC_ONE_CHAR_AROMATIC:
        return Atom(id=atom_id, symbol=ch, aromatic=True, raw=ch), i + 1, None
    return None, i, f"Unexpected character '{ch}' at position {i}"


def _resolve_closure_symbol(open_sym: str | None, close_sym: str | None) -> str | None:
    if open_sym is not None:
        return open_sym
    if close_sym in ("/", "\\"):
        return flip_dir(close_sym)
    return close_sym


def _syntax_failure(smiles: str, errors: list[str]) -> ParseResult:
    return ParseResult(
        smiles=smiles,
        syntax_ok=False,
        ring_balance_ok=False,
        simple_graph_ok=False,
        valence_ok=False,
        kekulizable_ok=False,
        graph=None,
        metrics=None,
        errors=errors,
    )


def parse_smiles(smiles: str, *, allow_hypervalent_iodine: bool = False) -> ParseResult:
    """Parse a SMILES string and evaluate layered constraints."""
    if not smiles:
        return _syntax_failure(smiles, ["Empty SMILES string"])

    errors: list[str] = []
    graph = MolecularGraph()
    branch_stack: list[int] = []
    open_rings: dict[int, tuple[int, str | None]] = {}
    existing_edges: set[tuple[int, int]] = set()

    syntax_ok = True
    ring_balance_ok = True
    simple_graph_ok = True
    max_open_rings = max_branch_depth = max_ring_span = num_rings = 0

    prev_atom: int | None = None
    pending_bond: str | None = None
    after_bond = after_dot = after_open = bond_started_branch = False

    i, n = 0, len(smiles)
    while i < n:
        ch = smiles[i]

        if ch in BOND_SYMBOLS:
            if prev_atom is None or pending_bond is not None or after_dot:
                syntax_ok = False
                errors.append(f"Unexpected bond symbol '{ch}' at position {i}")
                break
            pending_bond = ch
            bond_started_branch = after_open
            after_open = False
            after_bond = True
            i += 1
            continue

        if ch == ".":
            if prev_atom is None or pending_bond is not None or after_dot or after_open:
                syntax_ok = False
                errors.append(f"Unexpected '.' at position {i}")
                break
            prev_atom = None
            after_dot = True
            i += 1
            continue

        if ch == "(":
            if prev_atom is None or pending_bond is not None or after_dot or after_open:
                syntax_ok = False
                errors.append(f"Unexpected '(' at position {i}")
                break
            branch_stack.append(prev_atom)
            max_branch_depth = max(max_branch_depth, len(branch_stack))
            after_open = True
            i += 1
            continue

        if ch == ")":
            if not branch_stack or pending_bond is not None or after_dot or after_open:
                syntax_ok = False
                errors.append(f"Unexpected ')' at position {i}")
                break
            prev_atom = branch_stack.pop()
            i += 1
            continue

        if is_ascii_digit(ch) or ch == "%":
            if prev_atom is None or after_dot or after_open or bond_started_branch:
                syntax_ok = False
                errors.append(f"Unexpected ring label at position {i}")
                break
            label, next_i, err = parse_rnum(smiles, i)
            if err or label is None:
                syntax_ok = False
                errors.append(err or f"Invalid ring label at position {i}")
                break
            bond_sym = pending_bond
            pending_bond = None
            after_bond = bond_started_branch = False
            i = next_i

            if label in open_rings:
                open_atom_id, open_bond_sym = open_rings.pop(label)
                if canonical_bond_mismatch(open_bond_sym, bond_sym):
                    ring_balance_ok = False
                    errors.append(
                        f"Ring closure {label} bond mismatch: '{open_bond_sym}' vs '{bond_sym}'"
                    )
                resolved_sym = _resolve_closure_symbol(open_bond_sym, bond_sym)
                u, v = open_atom_id, prev_atom
                if u == v:
                    simple_graph_ok = False
                    errors.append(f"Self-loop via ring label {label} on atom {u}")
                ek = (min(u, v), max(u, v))
                if ek in existing_edges:
                    simple_graph_ok = False
                    errors.append(f"Parallel bond via ring label {label} between atoms {u} and {v}")
                existing_edges.add(ek)
                max_ring_span = max(max_ring_span, abs(v - u))
                num_rings += 1
                is_arom = resolved_sym == ":" or (
                    resolved_sym is None and graph.atoms[u].aromatic and graph.atoms[v].aromatic
                )
                graph.bonds.append(
                    Bond(u, v, resolved_sym, is_arom, is_ring_closure=True, ring_label=label)
                )
            else:
                open_rings[label] = (prev_atom, bond_sym)
                max_open_rings = max(max_open_rings, len(open_rings))
            continue

        atom, next_i, err = parse_atom_token(smiles, i, len(graph.atoms))
        if err or atom is None:
            syntax_ok = False
            errors.append(err or f"Invalid token at position {i}")
            break
        graph.atoms.append(atom)
        if prev_atom is not None:
            u, v = prev_atom, atom.id
            existing_edges.add((min(u, v), max(u, v)))
            is_arom = pending_bond == ":" or (
                pending_bond is None and graph.atoms[u].aromatic and atom.aromatic
            )
            graph.bonds.append(Bond(u, v, pending_bond, is_arom))
        prev_atom = atom.id
        pending_bond = None
        after_bond = after_dot = after_open = bond_started_branch = False
        i = next_i

    if syntax_ok:
        if after_bond:
            syntax_ok = False
            errors.append("Trailing bond symbol with no following atom or ring closure")
        if after_dot:
            syntax_ok = False
            errors.append("Trailing '.' with no following component")
        if after_open:
            syntax_ok = False
            errors.append("Trailing '(' with no following branch atom")
        if branch_stack:
            syntax_ok = False
            errors.append(f"Unclosed '(' count: {len(branch_stack)}")
        if not graph.atoms:
            syntax_ok = False
            errors.append("No atoms parsed")

    if not syntax_ok:
        return _syntax_failure(smiles, errors)

    if open_rings:
        ring_balance_ok = False
        errors.append(f"Unclosed ring closure labels: {sorted(open_rings)}")

    metrics = WorkingMemoryMetrics(
        max_open_rings=max_open_rings,
        max_branch_depth=max_branch_depth,
        max_ring_span_atoms=max_ring_span,
        num_atoms=len(graph.atoms),
        num_rings=num_rings,
        num_components=graph.num_components(),
    )

    if not ring_balance_ok:
        return ParseResult(smiles, True, False, False, False, False, graph, metrics, errors)

    demote_implicit_aromatic_bridges(graph)
    valence_ok, val_errors = check_valence(graph, allow_hypervalent_iodine=allow_hypervalent_iodine)
    errors.extend(val_errors)
    kekulizable_ok, kek_errors = check_kekulizable(graph)
    errors.extend(kek_errors)
    return ParseResult(
        smiles, True, True, simple_graph_ok, valence_ok, kekulizable_ok, graph, metrics, errors
    )


def _scan_atom_end(smiles: str, i: int, n: int) -> int:
    """Return index past the atom token at ``i``, or ``-1`` on syntax error."""
    ch = smiles[i]
    if ch == "[":
        close = smiles.find("]", i + 1)
        if close == -1:
            return -1
        m = BRACKET_RE.fullmatch(smiles[i + 1 : close])
        if not m:
            return -1
        sym = m.group("symbol")
        if sym != "*" and sym not in ELEMENTS and sym not in AROMATIC_BRACKET_ELEMENTS:
            return -1
        return close + 1
    if ch == "*":
        return i + 1
    if i + 1 < n and smiles[i : i + 2] in ORGANIC_TWO_CHAR:
        return i + 2
    if ch in ORGANIC_ONE_CHAR_ALIPHATIC or ch in ORGANIC_ONE_CHAR_AROMATIC:
        return i + 1
    return -1


def fast_scan_smiles(smiles: str) -> FastScanResult:
    """Scan a SMILES string in one pass without allocating Atom/Bond/Graph objects."""
    if not smiles:
        return FastScanResult(False, False, 0, 0, 0, 0, 0)

    branch_stack: list[int] = []
    open_rings: dict[int, tuple[int, str | None]] = {}
    max_branch_depth = max_open_rings = max_ring_span = num_rings = num_atoms = 0
    ring_balance_ok = syntax_ok = True

    has_prev_atom = False
    prev_atom_id = -1
    pending_bond: str | None = None
    after_bond = after_dot = after_open = bond_started_branch = False

    i, n = 0, len(smiles)
    while i < n:
        ch = smiles[i]

        if ch in BOND_SYMBOLS:
            if not has_prev_atom or pending_bond is not None or after_dot:
                syntax_ok = False
                break
            pending_bond = ch
            bond_started_branch = after_open
            after_open = False
            after_bond = True
            i += 1
            continue

        if ch == ".":
            if not has_prev_atom or pending_bond is not None or after_dot or after_open:
                syntax_ok = False
                break
            has_prev_atom = False
            prev_atom_id = -1
            after_dot = True
            i += 1
            continue

        if ch == "(":
            if not has_prev_atom or pending_bond is not None or after_dot or after_open:
                syntax_ok = False
                break
            branch_stack.append(prev_atom_id)
            max_branch_depth = max(max_branch_depth, len(branch_stack))
            after_open = True
            i += 1
            continue

        if ch == ")":
            if not branch_stack or pending_bond is not None or after_dot or after_open:
                syntax_ok = False
                break
            prev_atom_id = branch_stack.pop()
            has_prev_atom = True
            i += 1
            continue

        if is_ascii_digit(ch) or ch == "%":
            if not has_prev_atom or after_dot or after_open or bond_started_branch:
                syntax_ok = False
                break
            if ch == "%":
                if i + 2 >= n or not (
                    is_ascii_digit(smiles[i + 1]) and is_ascii_digit(smiles[i + 2])
                ):
                    syntax_ok = False
                    break
                label = int(smiles[i + 1 : i + 3])
                i += 3
            else:
                label = ord(ch) - 48
                i += 1
            bond_sym = pending_bond
            pending_bond = None
            after_bond = bond_started_branch = False
            if label in open_rings:
                open_atom_id, open_bond_sym = open_rings.pop(label)
                if canonical_bond_mismatch(open_bond_sym, bond_sym):
                    ring_balance_ok = False
                max_ring_span = max(max_ring_span, abs(prev_atom_id - open_atom_id))
                num_rings += 1
            else:
                open_rings[label] = (prev_atom_id, bond_sym)
                max_open_rings = max(max_open_rings, len(open_rings))
            continue

        next_i = _scan_atom_end(smiles, i, n)
        if next_i == -1:
            syntax_ok = False
            break
        i = next_i
        prev_atom_id = num_atoms
        num_atoms += 1
        has_prev_atom = True
        pending_bond = None
        after_bond = after_dot = after_open = bond_started_branch = False

    if syntax_ok and (after_bond or after_dot or after_open or branch_stack or num_atoms == 0):
        syntax_ok = False
    if not syntax_ok:
        return FastScanResult(False, False, 0, 0, 0, 0, 0)
    if open_rings:
        ring_balance_ok = False
    return FastScanResult(
        True, ring_balance_ok, max_open_rings, max_branch_depth, max_ring_span, num_atoms, num_rings
    )


def working_memory_metrics(smiles: str) -> WorkingMemoryMetrics | None:
    """Compute working-memory metrics for a syntactically valid SMILES string."""
    return parse_smiles(smiles).metrics
