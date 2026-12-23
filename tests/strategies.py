"""Shared Hypothesis strategies and fixture datasets for smiles-grammar tests."""

from itertools import combinations

from hypothesis import strategies as st

from smiles_grammar.mask import ALL_LAYERS, tokenize_smiles
from smiles_grammar.types import Atom, Bond, MolecularGraph

_LAYER_LIST = sorted(ALL_LAYERS)
ALL_LAYER_SUBSETS: tuple[frozenset[str], ...] = tuple(
    frozenset(comb) for r in range(len(_LAYER_LIST) + 1) for comb in combinations(_LAYER_LIST, r)
)

SMILES_TOKENS: list[str] = [
    "C",
    "N",
    "O",
    "S",
    "P",
    "F",
    "Cl",
    "Br",
    "I",
    "B",
    "c",
    "n",
    "o",
    "s",
    "p",
    "b",
    "[nH]",
    "[NH+]",
    "[NH2+]",
    "[NH3+]",
    "[O-]",
    "[CH]",
    "[CH2]",
    "[CH3]",
    "[Na+]",
    "[Cl-]",
    "[13CH3]",
    "[C+0]",
    "[Xx]",
    "[",
    "]",
    "-",
    "=",
    "#",
    ":",
    "/",
    "\\",
    "$",
    "(",
    ")",
    ".",
    "*",
    "0",
    "1",
    "2",
    "3",
    "9",
    "%00",
    "%01",
    "%10",
    "%99",
    "%1",
    "%",
]

HARD_CHEMISTRY_RDKIT_SMILES: tuple[str, ...] = (
    # Fused heterocycles & polycyclic aromatics
    "c1ccc2[nH]ccc2c1",
    "c1ccc2occc2c1",
    "c1ccc2sccc2c1",
    "c1ccc2ncccc2c1",
    "c1ccc2cnccc2c1",
    "c1ccc2[nH]cnc2c1",
    "c1ncc2[nH]cnc2n1",
    "c1ccc2c(c1)[nH]c1ccccc21",
    "c1ccc2nc3ccccc3cc2c1",
    "c1ccc2c(c1)Nc1ccccc1S2",
    "c1ccc2cccc2cc1",
    "c1cc2ccc3cccc4ccc(c1)c2c34",
    "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61",
    "c1c[nH]cn1",
    "c1cocn1",
    "c1cscn1",
    "c1nc[nH]n1",
    "c1nn[nH]n1",
    # Exocyclic double-bond aromatics
    "O=c1cccc[nH]1",
    "O=c1cc[nH]cc1",
    "O=c1cc[nH]c(=O)[nH]1",
    "Cc1c[nH]c(=O)[nH]c1=O",
    "Nc1cc[nH]c(=O)n1",
    "Nc1nc2[nH]cnc2c(=O)[nH]1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "Cn1cnc2c1c(=O)[nH]c(=O)n2C",
    "O=c1ccc2ccccc2o1",
    "O=C1NS(=O)(=O)c2ccccc12",
    "O=C1C=CC(=O)C=C1",
    # Charged / hypervalent species accepted by RDKit
    "F[P-](F)(F)(F)(F)F",
    "[BH4-]",
    "C[N+](=O)[O-]",
    "[NH4+].[O-]C(=O)C",
    "CS(=O)(=O)N",
    "OP(=O)(O)O",
    "O=S(=O)(O)O",
    "O=[Cl](=O)(=O)[O-]",
    "[Na+].[Cl-]",
    # Spiro, bridged cages, and E/Z directional double bonds
    "C1CCC2(C1)CCCCC2",
    "C1CC2CCC1C2",
    "C12CC3CC(CC(C3)C1)C2",
    "C12C3C4C1C5C2C3C45",
    "C/C=C/C",
    "C/C=C\\C",
    "C1CC1/C(C)=C/F",
    "F/C=C(\\Cl)C1CCC1",
    "C/C=C/C=C/C",
)

AROM_AND_BRACKET_FRAGMENTS: list[str] = [
    "c1ccccc1",
    "c1ccncc1",
    "c1cc[nH]c1",
    "c1ccoc1",
    "c1ccsc1",
    "c1ccc2ccccc2c1",
    "c%12ccccc%12",
    "c%25ccc(C)cc%25",
    "CC(=O)[O-]",
    "[NH4+]",
    "[13CH3]",
    "P(=O)(O)O",
    "S(=O)(=O)(C)C",
    "C1CC1",
]

_ORGANIC_MAX_VALENCE: list[tuple[str, int]] = [
    ("C", 4),
    ("N", 3),
    ("O", 2),
    ("P", 3),
    ("P", 5),
    ("S", 2),
    ("S", 6),
    ("F", 1),
    ("Cl", 1),
    ("Br", 1),
]
_ORDER_TO_SYM = {1: None, 2: "=", 3: "#"}

_BRACKET_ELEMENTS: list[str] = [
    "H",
    "B",
    "C",
    "N",
    "O",
    "F",
    "Si",
    "P",
    "S",
    "Cl",
    "Br",
    "I",
    "Se",
    "Fe",
    "Na",
    "b",
    "c",
    "n",
    "o",
    "p",
    "s",
    "se",
    "as",
    "*",
]

_PROG_SYMBOLS: list[str] = [
    "C",
    "N",
    "O",
    "F",
    "B",
    "P",
    "S",
    "Si",
    "Cl",
    "Fe",
    "Na",
    "c",
    "n",
    "o",
    "b",
    "s",
]


@st.composite
def smiles_like_strings(draw: st.DrawFn) -> str:
    """Mix token-level SMILES noise, arbitrary Unicode text, and mutated seed SMILES."""
    mode = draw(st.integers(min_value=0, max_value=2))
    if mode == 0:
        toks = draw(st.lists(st.sampled_from(SMILES_TOKENS), min_size=0, max_size=24))
        return "".join(toks)
    if mode == 1:
        return draw(st.text(alphabet=st.characters(blacklist_categories=("Cs",)), max_size=24))
    seeds = [
        "CCO",
        "c1ccccc1",
        "c1ccc2ccccc2c1",
        "CC(=O)Oc1ccccc1C(=O)O",
        "[nH]1cccc1",
        "C12CC3CC(CC(C3)C1)C2",
        "C1CC1/C(C)=C/F",
        "C[C@H](O)C(=O)O",
        "[13CH3:1][O-]",
    ]
    base = list(tokenize_smiles(draw(st.sampled_from(seeds))))
    n_mut = draw(st.integers(min_value=0, max_value=3))
    extra = [*SMILES_TOKENS, "\n", "\t", "\u00b2", "\u0660", "[C\n]", "[C+9999]", "[CH10]"]
    for _ in range(n_mut):
        if base and draw(st.booleans()):
            idx = draw(st.integers(min_value=0, max_value=len(base) - 1))
            base[idx] = draw(st.sampled_from(extra))
    return "".join(base)


@st.composite
def valid_simple_molecular_graphs(draw: st.DrawFn) -> MolecularGraph:
    """Generate valid simple organic Kekulé graphs (1..18 atoms, 0..6 rings, 1..3 components)."""
    n_atoms = draw(st.integers(min_value=1, max_value=18))
    elements = draw(
        st.lists(st.sampled_from(_ORGANIC_MAX_VALENCE), min_size=n_atoms, max_size=n_atoms)
    )
    atoms = [Atom(id=i, symbol=sym, raw=sym) for i, (sym, _) in enumerate(elements)]
    rem_val = [mv for _, mv in elements]
    edges: set[tuple[int, int]] = set()
    bonds: list[Bond] = []

    def try_add(u: int, v: int, order: int) -> bool:
        if u == v:
            return False
        ek = (u, v) if u < v else (v, u)
        if ek in edges or rem_val[u] < order or rem_val[v] < order:
            return False
        edges.add(ek)
        rem_val[u] -= order
        rem_val[v] -= order
        bonds.append(Bond(u=ek[0], v=ek[1], symbol=_ORDER_TO_SYM[order]))
        return True

    for v in range(1, n_atoms):
        if draw(st.integers(min_value=0, max_value=9)) == 0 and v >= 2:
            continue
        candidates = [u for u in range(v) if rem_val[u] >= 1 and rem_val[v] >= 1]
        if not candidates:
            continue
        u = draw(st.sampled_from(candidates))
        max_o = min(3, rem_val[u], rem_val[v])
        order = draw(st.integers(min_value=1, max_value=max_o))
        try_add(u, v, order)

    n_chords = draw(st.integers(min_value=0, max_value=6))
    for _ in range(n_chords):
        avail = [i for i in range(n_atoms) if rem_val[i] >= 1]
        if len(avail) < 2:
            break
        u = draw(st.sampled_from(avail))
        v = draw(st.sampled_from(avail))
        if u == v:
            continue
        max_o = min(3, rem_val[u], rem_val[v])
        order = draw(st.integers(min_value=1, max_value=max_o))
        try_add(u, v, order)

    return MolecularGraph(atoms=atoms, bonds=bonds)


@st.composite
def bracket_atom_strings(draw: st.DrawFn) -> str:
    """Generate syntactically valid OpenSMILES bracket atom tokens covering edge charges and H."""
    iso = draw(st.one_of(st.none(), st.sampled_from(["0", "1", "2", "13", "99"])))
    sym = draw(st.sampled_from(_BRACKET_ELEMENTS))
    chiral = draw(st.one_of(st.none(), st.sampled_from(["@", "@@"])))
    hspec = draw(st.one_of(st.none(), st.sampled_from(["H", *(f"H{d}" for d in range(10))])))
    charge = draw(
        st.one_of(
            st.none(),
            st.sampled_from(
                [
                    "+",
                    "-",
                    "++",
                    "--",
                    "+0",
                    "-0",
                    "+1",
                    "-1",
                    "+2",
                    "-2",
                    "+3",
                    "-3",
                    "+4",
                    "+5",
                    "+6",
                    "+7",
                    "+15",
                    "-15",
                ]
            ),
        )
    )
    atom_cls = draw(st.one_of(st.none(), st.sampled_from(["0", "1", "42"])))
    parts = [
        iso or "",
        sym,
        chiral or "",
        hspec or "",
        charge or "",
        f":{atom_cls}" if atom_cls is not None else "",
    ]
    return "[" + "".join(parts) + "]"


@st.composite
def programmatic_atoms(draw: st.DrawFn) -> Atom:
    """Generate programmatic ``Atom`` objects (default ``bracket=False``, ``raw=""``)."""
    sym = draw(st.sampled_from(_PROG_SYMBOLS))
    arom = sym.islower()
    explicit_h = draw(st.one_of(st.none(), st.integers(min_value=0, max_value=6)))
    charge = draw(st.integers(min_value=-3, max_value=3))
    isotope = draw(st.one_of(st.none(), st.sampled_from([12, 13, 14])))
    atom_class = draw(st.one_of(st.none(), st.sampled_from([0, 1, 7])))
    return Atom(
        id=0,
        symbol=sym,
        aromatic=arom,
        explicit_h=explicit_h,
        charge=charge,
        isotope=isotope,
        atom_class=atom_class,
    )


@st.composite
def small_multigraphs(
    draw: st.DrawFn,
    *,
    min_v: int = 1,
    max_v: int = 7,
    max_e: int = 12,
    allow_self_loops: bool = True,
) -> tuple[list[int], dict[int, list[int]], list[tuple[int, int]]]:
    """Generate small undirected multigraphs as ``(nodes, adj, edges)`` for exact graph oracles."""
    n_v = draw(st.integers(min_value=min_v, max_value=max_v))
    nodes = list(range(n_v))
    n_e = draw(st.integers(min_value=0, max_value=max_e))
    edges: list[tuple[int, int]] = []
    adj: dict[int, list[int]] = {v: [] for v in nodes}
    for _ in range(n_e):
        u = draw(st.integers(min_value=0, max_value=n_v - 1))
        v = draw(st.integers(min_value=0, max_value=n_v - 1))
        if u == v and not allow_self_loops:
            continue
        ek = (min(u, v), max(u, v))
        edges.append(ek)
        adj[u].append(v)
        if u != v:
            adj[v].append(u)
    return nodes, adj, edges


@st.composite
def small_labeled_molecular_graphs(
    draw: st.DrawFn,
    *,
    min_v: int = 1,
    max_v: int = 5,
    max_e: int = 8,
) -> MolecularGraph:
    """Generate small labeled multigraphs (with optional self-loops/parallel bonds) for |V|! oracle."""
    n_v = draw(st.integers(min_value=min_v, max_value=max_v))
    atoms: list[Atom] = []
    for i in range(n_v):
        sym = draw(st.sampled_from(["C", "N", "O", "c"]))
        arom = sym.islower()
        charge = draw(st.sampled_from([0, 0, 1, -1]))
        explicit_h = draw(st.sampled_from([None, None, 0, 1]))
        isotope = draw(st.sampled_from([None, None, 13]))
        atom_class = draw(st.sampled_from([None, None, 0, 1]))
        atoms.append(
            Atom(
                id=i,
                symbol=sym,
                aromatic=arom,
                charge=charge,
                explicit_h=explicit_h,
                isotope=isotope,
                atom_class=atom_class,
            )
        )
    n_e = draw(st.integers(min_value=0, max_value=max_e))
    bonds: list[Bond] = []
    for _ in range(n_e):
        u = draw(st.integers(min_value=0, max_value=n_v - 1))
        v = draw(st.integers(min_value=0, max_value=n_v - 1))
        sym = draw(st.sampled_from([None, "-", "=", "#"]))
        arom = draw(st.booleans()) if sym is None else False
        bonds.append(Bond(u=u, v=v, symbol=sym, aromatic=arom))
    return MolecularGraph(atoms=atoms, bonds=bonds)


@st.composite
def coupled_labeled_graph_pairs(
    draw: st.DrawFn,
) -> tuple[MolecularGraph, MolecularGraph]:
    """Generate near-isomorphic labeled multigraph pairs with identical atom/bond label multisets."""
    n_v = draw(st.integers(min_value=3, max_value=6))
    n_e = draw(st.integers(min_value=2, max_value=9))
    atoms1: list[Atom] = []
    for i in range(n_v):
        sym = draw(st.sampled_from(["C", "N"]))
        atoms1.append(Atom(id=i, symbol=sym))
    bonds1: list[Bond] = []
    for _ in range(n_e):
        u = draw(st.integers(min_value=0, max_value=n_v - 1))
        v = draw(st.integers(min_value=0, max_value=n_v - 1))
        sym = draw(st.sampled_from([None, "=", ":", "/", "\\"]))
        bonds1.append(Bond(u=u, v=v, symbol=sym, aromatic=(sym == ":")))
    g1 = MolecularGraph(atoms=atoms1, bonds=bonds1)

    perm = draw(st.permutations(list(range(n_v))))
    mapping = {i: perm[i] + 10 for i in range(n_v)}
    atoms2 = [Atom(id=mapping[a.id], symbol=a.symbol) for a in atoms1]
    atoms2_order = draw(st.permutations(atoms2))
    bonds2 = [
        Bond(u=mapping[b.u], v=mapping[b.v], symbol=b.symbol, aromatic=b.aromatic) for b in bonds1
    ]

    # Optionally rewire 1 or 2 bond endpoints while keeping |V|, |E|, and label multisets identical.
    n_rewire = draw(st.integers(min_value=0, max_value=min(2, n_e)))
    for _ in range(n_rewire):
        idx = draw(st.integers(min_value=0, max_value=n_e - 1))
        new_u = mapping[draw(st.integers(min_value=0, max_value=n_v - 1))]
        new_v = mapping[draw(st.integers(min_value=0, max_value=n_v - 1))]
        bonds2[idx] = Bond(
            u=new_u, v=new_v, symbol=bonds2[idx].symbol, aromatic=bonds2[idx].aromatic
        )

    g2 = MolecularGraph(atoms=list(atoms2_order), bonds=bonds2)
    return g1, g2
