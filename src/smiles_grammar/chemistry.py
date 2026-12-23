"""Single source of truth for OpenSMILES elements, bonds, and valence rules."""

from .types import BOND_ORDER_MAP, Atom, MolecularGraph

ORGANIC_TWO_CHAR = frozenset({"Cl", "Br"})
ORGANIC_ONE_CHAR_ALIPHATIC = frozenset({"B", "C", "N", "O", "P", "S", "F", "I"})
ORGANIC_ONE_CHAR_AROMATIC = frozenset({"b", "c", "n", "o", "p", "s"})
ORGANIC_ALL = ORGANIC_ONE_CHAR_ALIPHATIC | ORGANIC_ONE_CHAR_AROMATIC | ORGANIC_TWO_CHAR | {"*"}

ELEMENTS = frozenset(
    {
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
        "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
        "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
        "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
        "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
        "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
        "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
        "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
        "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    }
)  # fmt: skip
AROMATIC_BRACKET_ELEMENTS = frozenset({"b", "c", "n", "o", "p", "s", "se", "as"})

# Default valences for organic-subset aliphatic atoms (OpenSMILES specification)
ORGANIC_VALENCES: dict[str, tuple[int, ...]] = {
    "B": (3,),
    "C": (4,),
    "N": (3, 5),
    "O": (2,),
    "P": (3, 5),
    "S": (2, 4, 6),
    "F": (1,),
    "Cl": (1,),
    "Br": (1,),
    "I": (1,),
}

AROMATIC_MAX_VALENCE: dict[str, int] = {
    "b": 3,
    "c": 4,
    "n": 3,
    "o": 2,
    "p": 5,
    "s": 6,
    "as": 5,
    "se": 6,
}

MAIN_GROUP_BASE_VALENCE: dict[str, int] = {
    "H": 1,
    "B": 3,
    "C": 4,
    "N": 4,
    "O": 2,
    "F": 1,
    "Si": 4,
    "P": 5,
    "S": 6,
    "Cl": 7,
    "Br": 7,
    "I": 7,
}

BOND_SYMBOLS = frozenset({"-", "=", "#", "$", ":", "/", "\\"})


def flip_dir(sym: str | None) -> str | None:
    """Invert directional double-bond slash orientation (``/`` <-> ``\\``)."""
    if sym == "/":
        return "\\"
    if sym == "\\":
        return "/"
    return sym


def bond_min_order(sym: str | None) -> int:
    """Return the minimum integer bond order represented by ``sym``."""
    if sym is None or sym == ":":
        return 1
    order = BOND_ORDER_MAP.get(sym)
    return 1 if order is None else order


def canonical_bond_mismatch(sym1: str | None, sym2: str | None) -> bool:
    """Return True if two explicit ring-closure bond symbols conflict.

    OpenSMILES directional bonds ``/`` and ``\\`` are oriented away from their adjacent atom,
    so opening ``u -> v`` and closing ``v -> u`` must have opposite slashes.
    """
    if sym1 is None or sym2 is None:
        return False
    dir1 = sym1 in ("/", "\\")
    dir2 = sym2 in ("/", "\\")
    if dir1 and dir2:
        return sym1 == sym2
    if dir1 or dir2:
        return True
    return sym1 != sym2


def organic_max_valence(
    sym: str, *, aromatic: bool, allow_hypervalent_iodine: bool = False
) -> int | None:
    """Return max allowed valence for an organic-subset atom, or ``None`` if unbounded."""
    if sym == "*":
        return None
    if aromatic:
        return AROMATIC_MAX_VALENCE.get(sym, 4)
    if sym == "I" and allow_hypervalent_iodine:
        return 5
    allowed = ORGANIC_VALENCES.get(sym)
    return max(allowed) if allowed is not None else None


def bracket_max_valence(sym: str, *, aromatic: bool, charge: int) -> int | None:
    """Return max total valence (incl. explicit H) for a bracket atom, or ``None`` if unbounded."""
    if sym == "*":
        return None
    if aromatic:
        if sym == "c":
            return max(0, 4 - abs(charge))
        if sym == "n":
            if charge == 0:
                return 3
            return max(0, 5 - charge) if charge > 0 else max(0, 3 + charge)
        if sym == "o":
            if charge == 0:
                return 2
            return max(0, 4 - charge) if charge > 0 else max(0, 2 + charge)
        if sym == "b":
            if charge == -1:
                return 4
            return max(0, 3 - charge) if charge >= 0 else max(0, 5 + charge)
        if sym in ("s", "se"):
            return 6 if charge == 0 else (max(0, 6 - charge) if charge > 0 else max(0, 2 + charge))
        if sym in ("p", "as"):
            if charge == 0:
                return 5
            return max(0, 5 - charge) if charge > 0 else max(0, 3 + charge)
        return max(0, AROMATIC_MAX_VALENCE.get(sym, 4) - abs(charge))

    sym_up = sym.capitalize()
    if sym_up == "C":
        return max(0, 4 - abs(charge))
    if sym_up == "N":
        if charge == 0:
            return 5
        return max(0, 5 - charge) if charge > 0 else max(0, 3 + charge)
    if sym_up == "O":
        return max(0, 2 + charge) if charge <= 0 else max(0, 4 - charge)
    if sym_up == "H":
        return 0 if charge != 0 else MAIN_GROUP_BASE_VALENCE["H"]
    if sym_up == "B":
        return 4 if charge != 0 else MAIN_GROUP_BASE_VALENCE["B"]
    if sym_up == "Si":
        return (
            max(0, 4 - charge)
            if charge > 0
            else (min(6, 4 - charge) if charge >= -2 else max(0, 8 + charge))
        )
    if sym_up == "P":
        return (6 if charge == -1 else max(0, 5 + charge)) if charge < 0 else max(0, 5 - charge)
    if sym_up in ("S", "Se"):
        return max(0, 6 - charge) if charge >= 0 else (5 if charge == -1 else 0)
    if sym_up == "F":
        return 2 if charge == 1 else (1 if charge == 0 else 0)
    if sym_up in ("Cl", "Br", "I"):
        return (
            (4 if charge == -1 else 0)
            if charge < 0
            else max(0, MAIN_GROUP_BASE_VALENCE[sym_up] - charge)
        )
    return None


def needs_bracket(atom: Atom) -> bool:
    """Return True if ``atom`` requires OpenSMILES ``[...]`` bracket notation."""
    return (
        atom.bracket
        or atom.isotope is not None
        or atom.chiral is not None
        or atom.explicit_h is not None
        or atom.charge != 0
        or atom.atom_class is not None
        or atom.symbol not in ORGANIC_ALL
    )


def check_valence(
    graph: MolecularGraph, *, allow_hypervalent_iodine: bool = False
) -> tuple[bool, list[str]]:
    """Check local valence constraints for organic-subset and main-group bracket atoms."""
    errors: list[str] = []
    adj = graph.adjacency()
    for atom in graph.atoms:
        sym = atom.symbol
        if sym == "*":
            continue
        explicit_non_arom = 0
        arom_deg = 0
        for _, bond in adj[atom.id]:
            order = bond.canonical_order
            mult = 2 if bond.u == bond.v else 1
            if order is None:
                arom_deg += mult
            else:
                explicit_non_arom += mult * order

        if not needs_bracket(atom):
            max_v = organic_max_valence(
                sym, aromatic=atom.aromatic, allow_hypervalent_iodine=allow_hypervalent_iodine
            )
            if max_v is not None and explicit_non_arom + arom_deg > max_v:
                kind = "Aromatic valence" if atom.aromatic else "Valence"
                errors.append(
                    f"{kind} exceeded on {sym} (atom {atom.id}): "
                    f"explicit={explicit_non_arom}, aromatic_deg={arom_deg}, max={max_v}"
                )
        else:
            h_cnt = atom.explicit_h or 0
            max_v = bracket_max_valence(sym, aromatic=atom.aromatic, charge=atom.charge)
            used = explicit_non_arom + h_cnt + arom_deg
            if max_v is not None and used > max_v:
                kind = "Bracket aromatic valence" if atom.aromatic else "Bracket valence"
                errors.append(
                    f"{kind} exceeded on {atom.raw or sym} (atom {atom.id}): used={used}, max={max_v}"
                )
    return len(errors) == 0, errors
