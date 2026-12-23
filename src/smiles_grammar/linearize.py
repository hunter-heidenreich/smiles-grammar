"""2D graph-to-SMILES DFS linearizers and round-trip verification."""

import random

from .chemistry import flip_dir, needs_bracket
from .grammar import parse_smiles
from .isomorphism import component_nodes, graphs_isomorphic_by_map
from .types import Atom, Bond, MolecularGraph

_FREE_RING_LABELS: tuple[int, ...] = (*range(1, 100), 0)
type AdjMap = dict[int, list[tuple[int, Bond]]]


def format_rnum(label: int) -> str:
    """Format an integer ring-closure label as a single digit or ``%NN``."""
    return str(label) if 0 <= label <= 9 else f"%{label:02d}"


def format_atom(atom: Atom) -> str:
    """Format an ``Atom`` as its original token or reconstructed OpenSMILES syntax."""
    if atom.raw:
        return atom.raw
    if not needs_bracket(atom):
        return atom.symbol
    iso = str(atom.isotope) if atom.isotope is not None else ""
    chi = atom.chiral or ""
    h_cnt = atom.explicit_h or 0
    h_str = "" if h_cnt == 0 else ("H" if h_cnt == 1 else f"H{h_cnt}")
    if atom.charge == 0:
        chg = ""
    elif atom.charge == 1:
        chg = "+"
    elif atom.charge == -1:
        chg = "-"
    else:
        chg = f"+{atom.charge}" if atom.charge > 1 else str(atom.charge)
    cls = f":{atom.atom_class}" if atom.atom_class is not None else ""
    return f"[{iso}{atom.symbol}{chi}{h_str}{chg}{cls}]"


def format_bond_symbol(
    bond: Bond, *, reverse: bool = False, u_arom: bool = False, v_arom: bool = False
) -> str:
    """Format a bond token, flipping directional slashes when traversed in reverse."""
    if bond.symbol is None:
        if bond.aromatic and not (u_arom and v_arom):
            return ":"
        return "-" if (not bond.aromatic and u_arom and v_arom) else ""
    if reverse and bond.symbol in ("/", "\\"):
        return flip_dir(bond.symbol) or ""
    return bond.symbol


def _edge_key(u: int, v: int) -> tuple[int, int]:
    return (u, v) if u < v else (v, u)


def _validate_simple_graph(graph: MolecularGraph) -> None:
    seen_edges: set[tuple[int, int]] = set()
    for b in graph.bonds:
        if b.u == b.v:
            raise ValueError(
                "serialize_dfs requires a simple graph (no self-loops or parallel edges)"
            )
        ek = _edge_key(b.u, b.v)
        if ek in seen_edges:
            raise ValueError(
                "serialize_dfs requires a simple graph (no self-loops or parallel edges)"
            )
        seen_edges.add(ek)


def _farthest_node(comp: list[int], adj: AdjMap, src: int) -> int:
    comp_set = set(comp)
    seen = {src}
    queue = [src]
    last = src
    qi = 0
    while qi < len(queue):
        cur = queue[qi]
        qi += 1
        last = cur
        for nxt, _ in adj[cur]:
            if nxt in comp_set and nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    return last


def _candidate_starts(comp: list[int], adj: AdjMap, strategy: str, rng: random.Random) -> list[int]:
    if strategy == "canonical_order":
        return [comp[0]]
    if strategy == "random":
        return [rng.choice(comp)]
    if strategy == "min_cutwidth":
        if len(comp) <= 4:
            return [min(comp, key=lambda v: (len(adj[v]), v))]
        low_deg = min(comp, key=lambda v: (len(adj[v]), v))
        far1 = _farthest_node(comp, adj, comp[0])
        far2 = _farthest_node(comp, adj, far1)
        cands: list[int] = []
        for v in (low_deg, far1, far2, comp[0]):
            if v not in cands:
                cands.append(v)
        return cands
    raise ValueError(f"Unknown serialization strategy: {strategy}")


def _build_dfs_tree(
    start: int, adj: AdjMap, strategy: str, rng: random.Random
) -> tuple[
    dict[int, list[tuple[int, Bond]]],
    dict[int, int | None],
    dict[int, list[tuple[int, Bond]]],
    dict[int, int],
]:
    visited: set[int] = {start}
    tree_edges: set[tuple[int, int]] = set()
    assigned_ring: set[tuple[int, int]] = set()
    children: dict[int, list[tuple[int, Bond]]] = {start: []}
    ring_closures: dict[int, list[tuple[int, Bond]]] = {start: []}
    parent_map: dict[int, int | None] = {start: None}
    order_visited: list[int] = [start]

    def order_nbrs(u: int, nbrs: list[tuple[int, Bond]]) -> list[tuple[int, Bond]]:
        if strategy == "canonical_order":
            return sorted(nbrs, key=lambda pair: pair[0])
        if strategy == "random":
            out = list(nbrs)
            rng.shuffle(out)
            return out
        return sorted(
            nbrs,
            key=lambda pair: (
                -sum(1 for w, _ in adj[pair[0]] if w in visited and w != u),
                len(adj[pair[0]]),
                pair[0],
            ),
        )

    stack: list[tuple[int, list[tuple[int, Bond]], int]] = [
        (start, order_nbrs(start, adj[start]), 0)
    ]
    while stack:
        u, nbrs, idx = stack[-1]
        if idx >= len(nbrs):
            stack.pop()
            continue
        stack[-1] = (u, nbrs, idx + 1)
        v, bond = nbrs[idx]
        if v == parent_map[u]:
            continue
        ek = _edge_key(u, v)
        if v not in visited:
            visited.add(v)
            parent_map[v] = u
            order_visited.append(v)
            children[v] = []
            ring_closures[v] = []
            tree_edges.add(ek)
            children[u].append((v, bond))
            stack.append((v, order_nbrs(v, adj[v]), 0))
        elif ek not in tree_edges and ek not in assigned_ring:
            assigned_ring.add(ek)
            ring_closures[u].append((v, bond))
            ring_closures[v].append((u, bond))

    subtree_size: dict[int, int] = {}
    for u in reversed(order_visited):
        subtree_size[u] = 1 + sum(subtree_size[v] for v, _ in children[u])
    return children, parent_map, ring_closures, subtree_size


def _emit_component_smiles(
    start: int,
    atom_by_id: dict[int, Atom],
    children: dict[int, list[tuple[int, Bond]]],
    parent_map: dict[int, int | None],
    ring_closures: dict[int, list[tuple[int, Bond]]],
    subtree_size: dict[int, int],
    strategy: str,
) -> tuple[str, tuple[int, int, int]]:
    in_use: set[int] = set()
    emitted_edge_label: dict[tuple[int, int], int] = {}
    open_pos: dict[tuple[int, int], int] = {}
    max_open_rings = branch_depth = max_branch_depth = max_ring_span = emitted_atoms = 0
    parts: list[str] = []

    def alloc_label() -> int:
        for lbl in _FREE_RING_LABELS:
            if lbl not in in_use:
                in_use.add(lbl)
                return lbl
        raise RuntimeError("Exceeded OpenSMILES 100 concurrent ring-closure labels")

    stack: list[tuple[str, int | None, Bond | None]] = [("enter", start, None)]
    while stack:
        kind, u, incoming_bond = stack.pop()
        if kind == "open":
            parts.append("(")
            branch_depth += 1
            max_branch_depth = max(max_branch_depth, branch_depth)
            continue
        if kind == "close":
            parts.append(")")
            branch_depth -= 1
            continue
        assert u is not None
        u_atom = atom_by_id[u]
        if incoming_bond is not None:
            p = parent_map[u]
            if p is not None:
                parts.append(
                    format_bond_symbol(
                        incoming_bond,
                        reverse=(p != incoming_bond.u),
                        u_arom=atom_by_id[p].aromatic,
                        v_arom=u_atom.aromatic,
                    )
                )
        parts.append(format_atom(u_atom))
        cur_pos = emitted_atoms
        emitted_atoms += 1

        closing_here: list[tuple[int, Bond, int]] = []
        opening_here: list[tuple[int, Bond]] = []
        for v, bond in ring_closures[u]:
            ek = _edge_key(u, v)
            if ek in emitted_edge_label:
                closing_here.append((v, bond, emitted_edge_label[ek]))
            else:
                opening_here.append((v, bond))

        for v, bond, lbl in closing_here:
            ek = _edge_key(u, v)
            parts.append(
                format_bond_symbol(
                    bond,
                    reverse=(u != bond.u),
                    u_arom=u_atom.aromatic,
                    v_arom=atom_by_id[v].aromatic,
                )
            )
            parts.append(format_rnum(lbl))
            in_use.discard(lbl)
            max_ring_span = max(max_ring_span, cur_pos - open_pos.pop(ek))

        for v, bond in opening_here:
            ek = _edge_key(u, v)
            lbl = alloc_label()
            emitted_edge_label[ek] = lbl
            open_pos[ek] = cur_pos
            max_open_rings = max(max_open_rings, len(in_use))
            parts.append(
                format_bond_symbol(
                    bond,
                    reverse=(u != bond.u),
                    u_arom=u_atom.aromatic,
                    v_arom=atom_by_id[v].aromatic,
                )
            )
            parts.append(format_rnum(lbl))

        kids = list(children[u])
        if strategy == "min_cutwidth" and len(kids) > 1:
            kids.sort(key=lambda pair: (subtree_size[pair[0]], pair[0]))
        if kids:
            last_v, last_bond = kids[-1]
            stack.append(("enter", last_v, last_bond))
            for v, bond in reversed(kids[:-1]):
                stack.append(("close", None, None))
                stack.append(("enter", v, bond))
                stack.append(("open", None, None))

    return "".join(parts), (max_open_rings, max_branch_depth, max_ring_span)


def serialize_dfs(
    graph: MolecularGraph,
    strategy: str = "canonical_order",
    rng: random.Random | None = None,
) -> str:
    """Serialize a simple ``MolecularGraph`` to SMILES via DFS traversal."""
    if not graph.atoms:
        return ""
    if rng is None:
        rng = random.Random(0)
    _validate_simple_graph(graph)

    adj = graph.adjacency()
    atom_by_id = {a.id: a for a in graph.atoms}
    comp_strings: list[str] = []
    for comp in component_nodes(graph):
        best_str: str | None = None
        best_score: tuple[int, int, int] | None = None
        last_err: RuntimeError | None = None
        for start in _candidate_starts(comp, adj, strategy, rng):
            try:
                children, parent_map, ring_closures, subtree_size = _build_dfs_tree(
                    start, adj, strategy, rng
                )
                cand_str, cand_score = _emit_component_smiles(
                    start, atom_by_id, children, parent_map, ring_closures, subtree_size, strategy
                )
            except RuntimeError as exc:
                last_err = exc
                continue
            if best_score is None or cand_score < best_score:
                best_str, best_score = cand_str, cand_score
        if best_str is None:
            raise last_err or RuntimeError("Failed to serialize component within 100 ring labels")
        comp_strings.append(best_str)
    return ".".join(comp_strings)


def serialize_min_cutwidth(graph: MolecularGraph) -> str:
    """Convenience wrapper for greedy low-working-memory SMILES serialization."""
    return serialize_dfs(graph, strategy="min_cutwidth")


def roundtrip_ok(
    smiles: str, strategy: str = "min_cutwidth", rng: random.Random | None = None
) -> bool:
    """Return True if parsing, re-serializing, and re-parsing preserves the graph signature."""
    r1 = parse_smiles(smiles)
    if not r1.all_ok or r1.graph is None:
        return False
    try:
        out = serialize_dfs(r1.graph, strategy=strategy, rng=rng)
    except (RuntimeError, ValueError):
        return False
    r2 = parse_smiles(out)
    if not r2.all_ok or r2.graph is None:
        return False
    return graphs_isomorphic_by_map(r1.graph, r2.graph)
