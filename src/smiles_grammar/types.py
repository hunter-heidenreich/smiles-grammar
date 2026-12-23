"""Core molecular graph and validation result dataclasses."""

from dataclasses import dataclass, field
from typing import Self

BOND_ORDER_MAP: dict[str | None, int | None] = {
    None: None,
    "-": 1,
    "/": 1,
    "\\": 1,
    "=": 2,
    "#": 3,
    "$": 4,
    ":": None,
}


@dataclass(slots=True)
class Atom:
    """Graph vertex extracted from a SMILES string."""

    id: int
    symbol: str
    aromatic: bool = False
    bracket: bool = False
    raw: str = ""
    isotope: int | None = None
    chiral: str | None = None
    explicit_h: int | None = None
    charge: int = 0
    atom_class: int | None = None


@dataclass(slots=True)
class Bond:
    """Graph edge extracted from a SMILES string."""

    u: int
    v: int
    symbol: str | None = None  # None means implicit
    aromatic: bool = False  # True if explicit ':' or implicit non-bridge between aromatic atoms
    is_ring_closure: bool = False
    ring_label: int | None = None

    @property
    def canonical_order(self) -> int | None:
        if self.symbol == ":":
            return None
        if self.symbol is not None:
            return BOND_ORDER_MAP[self.symbol]
        if self.aromatic:
            return None
        return 1


@dataclass(slots=True)
class MolecularGraph:
    """Extracted molecular graph (possibly disconnected or non-simple)."""

    atoms: list[Atom] = field(default_factory=list)
    bonds: list[Bond] = field(default_factory=list)

    def adjacency(self) -> dict[int, list[tuple[int, Bond]]]:
        adj: dict[int, list[tuple[int, Bond]]] = {a.id: [] for a in self.atoms}
        for bond in self.bonds:
            adj[bond.u].append((bond.v, bond))
            if bond.u != bond.v:
                adj[bond.v].append((bond.u, bond))
        return adj

    def num_components(self) -> int:
        if not self.atoms:
            return 0
        adj = self.adjacency()
        seen: set[int] = set()
        comps = 0
        for atom in self.atoms:
            if atom.id in seen:
                continue
            comps += 1
            stack = [atom.id]
            seen.add(atom.id)
            while stack:
                cur = stack.pop()
                for nxt, _ in adj[cur]:
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
        return comps


@dataclass(frozen=True, slots=True)
class WorkingMemoryMetrics:
    """Working-memory footprint statistics of a SMILES serialization."""

    max_open_rings: int
    max_branch_depth: int
    max_ring_span_atoms: int
    num_atoms: int
    num_rings: int
    num_components: int


@dataclass(frozen=True, slots=True)
class FastScanResult:
    """Zero-graph-allocation census scan result for a SMILES string."""

    syntax_ok: bool
    ring_balance_ok: bool
    max_open_rings: int
    max_branch_depth: int
    max_ring_span_atoms: int
    num_atoms: int
    num_rings: int


@dataclass(slots=True)
class ParseResult:
    """Layered validation result for a SMILES string."""

    smiles: str
    syntax_ok: bool
    ring_balance_ok: bool
    simple_graph_ok: bool
    valence_ok: bool
    kekulizable_ok: bool
    graph: MolecularGraph | None
    metrics: WorkingMemoryMetrics | None
    errors: list[str] = field(default_factory=list)

    @property
    def all_ok(self) -> bool:
        return (
            self.syntax_ok
            and self.ring_balance_ok
            and self.simple_graph_ok
            and self.valence_ok
            and self.kekulizable_ok
        )


@dataclass(slots=True)
class OpenRing:
    """Open ring-closure record tracked by the incremental mask."""

    atom_id: int
    bond_sym: str | None


@dataclass(slots=True)
class MaskState:
    """Mutable left-to-right constraint state for ``IncrementalSmilesMask``."""

    next_atom_id: int = 0
    prev_atom: int | None = None
    pending_bond: str | None = None
    expect_atom_after_bond: bool = False
    expect_atom_after_dot: bool = False
    expect_atom_after_open_paren: bool = False
    bond_started_branch: bool = False
    branch_stack: list[int] = field(default_factory=list)
    open_rings: dict[int, OpenRing] = field(default_factory=dict)
    existing_edges: set[tuple[int, int]] = field(default_factory=set)
    used_valence: dict[int, int] = field(default_factory=dict)
    max_valence: dict[int, int | None] = field(default_factory=dict)

    def copy(self) -> Self:
        return type(self)(
            next_atom_id=self.next_atom_id,
            prev_atom=self.prev_atom,
            pending_bond=self.pending_bond,
            expect_atom_after_bond=self.expect_atom_after_bond,
            expect_atom_after_dot=self.expect_atom_after_dot,
            expect_atom_after_open_paren=self.expect_atom_after_open_paren,
            bond_started_branch=self.bond_started_branch,
            branch_stack=list(self.branch_stack),
            open_rings={k: OpenRing(v.atom_id, v.bond_sym) for k, v in self.open_rings.items()},
            existing_edges=set(self.existing_edges),
            used_valence=dict(self.used_valence),
            max_valence=dict(self.max_valence),
        )
