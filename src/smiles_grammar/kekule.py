"""Aromatic bridge demotion and exact Kekulé assignment solver."""

from dataclasses import dataclass, field

from .chemistry import needs_bracket
from .types import Atom, MolecularGraph


def aromatic_bridges(arom_nodes: set[int], arom_adj: dict[int, list[int]]) -> set[tuple[int, int]]:
    """Return bridge edges in the aromatic subgraph (iterative Tarjan, parallel-edge safe)."""
    disc: dict[int, int] = {}
    low: dict[int, int] = {}
    bridges: set[tuple[int, int]] = set()
    timer = 0

    for root in arom_nodes:
        if root in disc:
            continue
        disc[root] = low[root] = timer
        timer += 1
        stack: list[tuple[int, int | None, int, bool]] = [(root, None, 0, False)]
        while stack:
            u, parent, idx, skipped_parent = stack[-1]
            nbrs = arom_adj[u]
            if idx < len(nbrs):
                v = nbrs[idx]
                stack[-1] = (u, parent, idx + 1, skipped_parent)
                if v == parent and not skipped_parent:
                    stack[-1] = (u, parent, idx + 1, True)
                    continue
                if v not in disc:
                    disc[v] = low[v] = timer
                    timer += 1
                    stack.append((v, u, 0, False))
                else:
                    low[u] = min(low[u], disc[v])
            else:
                stack.pop()
                if parent is not None:
                    low[parent] = min(low[parent], low[u])
                    if low[u] > disc[parent]:
                        bridges.add((min(parent, u), max(parent, u)))
    return bridges


def demote_implicit_aromatic_bridges(graph: MolecularGraph) -> None:
    """Mark implicit bridge bonds between aromatic atoms as non-aromatic single bonds."""
    arom_nodes = {a.id for a in graph.atoms if a.aromatic}
    if not arom_nodes:
        return
    arom_adj: dict[int, list[int]] = {v: [] for v in arom_nodes}
    for bond in graph.bonds:
        if (
            bond.canonical_order is None
            and bond.u in arom_nodes
            and bond.v in arom_nodes
            and bond.u != bond.v
        ):
            arom_adj[bond.u].append(bond.v)
            arom_adj[bond.v].append(bond.u)
    bridges = aromatic_bridges(arom_nodes, arom_adj)
    if not bridges:
        return
    for bond in graph.bonds:
        if (
            bond.symbol is None
            and bond.aromatic
            and (min(bond.u, bond.v), max(bond.u, bond.v)) in bridges
        ):
            bond.aromatic = False


def allowed_double_bonds(
    atom: Atom,
    non_arom_order: int,
    arom_deg: int,
    *,
    has_exo_multi: bool = False,
) -> set[int]:
    """Return allowed double-bond counts among incident aromatic edges for ``atom``."""
    sym = atom.symbol
    if needs_bracket(atom):
        used = non_arom_order + (atom.explicit_h or 0) + arom_deg
        charge = atom.charge
        if sym == "c":
            rem = max(0, 4 - abs(charge)) - used
            if rem == 0:
                return {0} if (charge != 0 or has_exo_multi) else set()
            return {1} if rem == 1 else set()
        if sym == "n":
            if charge == 0:
                return {0} if used == 3 else ({1} if used == 2 else set())
            if charge > 0:
                rem = max(0, 5 - charge) - used
                if rem == 0:
                    return {0} if (charge > 1 or has_exo_multi) else set()
                return {1} if rem == 1 else set()
            rem = max(0, 3 + charge) - used
            return {rem} if rem in (0, 1) else set()
        if sym == "o":
            target = max(0, 2 + charge) if charge <= 0 else max(0, 4 - charge)
            rem = target - used
            return {rem} if rem in (0, 1) else set()
        if sym in ("s", "se"):
            if charge == 0:
                return {d for d in (0, 1) if used + d in (2, 4, 6)}
            if charge == 1:
                return {d for d in (0, 1) if used + d in (3, 5)}
            target = max(0, 6 - charge) if charge > 1 else max(0, 2 + charge)
            return {d for d in (0, 1) if used + d == target}
        if sym in ("p", "as"):
            if charge == 0:
                return {d for d in (0, 1) if used + d in (3, 5)}
            target = max(0, 5 - charge) if charge > 0 else max(0, 3 + charge)
            return {d for d in (0, 1) if used + d == target}
        if sym == "b":
            if charge == -1:
                rem = 4 - used
                if rem == 0:
                    return {0} if has_exo_multi else set()
                return {1} if rem == 1 else set()
            target = max(0, 3 - charge) if charge >= 0 else max(0, 5 + charge)
            rem = target - used
            return {rem} if rem in (0, 1) else set()
        return {0, 1}

    used = non_arom_order + arom_deg
    if sym == "c":
        if non_arom_order == 0:
            return {1} if 1 <= arom_deg <= 3 else set()
        rem = 4 - used
        if rem == 0:
            return {0} if has_exo_multi else set()
        return {1} if rem == 1 else set()
    if sym == "n":
        if non_arom_order == 0 and arom_deg == 2:
            return {1}
        if non_arom_order == 0 and arom_deg == 3:
            return {0}
        if non_arom_order > 0 and arom_deg == 2:
            return {0} if used <= 3 else set()
        if used > 3:
            return set()
        return {0}
    if sym == "o":
        return {0} if non_arom_order == 0 and arom_deg == 2 else set()
    if sym == "s":
        return {d for d in (0, 1) if used + d in (2, 4, 6)}
    if sym == "p":
        return {d for d in (0, 1) if used + d in (3, 5)}
    if sym == "b":
        rem = 3 - used
        return {rem} if rem in (0, 1) else set()
    return {0, 1}


def _has_perfect_matching(nodes: list[int], adj: dict[int, list[int]]) -> bool:
    """Return True iff the subgraph induced by ``nodes`` admits a perfect matching."""
    n = len(nodes)
    if n == 0:
        return True
    if n % 2 != 0:
        return False

    idx = {v: i for i, v in enumerate(nodes)}
    g: list[list[int]] = [[] for _ in range(n)]
    for u in nodes:
        iu = idx[u]
        seen_nbr: set[int] = set()
        for v in adj[u]:
            iv = idx.get(v)
            if iv is not None and iv != iu and iv not in seen_nbr:
                seen_nbr.add(iv)
                g[iu].append(iv)

    match = [-1] * n
    for u in range(n):
        if match[u] == -1:
            for v in g[u]:
                if match[v] == -1:
                    match[u] = v
                    match[v] = u
                    break

    p = [-1] * n
    base = list(range(n))
    used = [False] * n
    blossom = [False] * n

    def lca(a: int, b: int) -> int:
        marked = [False] * n
        while True:
            a = base[a]
            marked[a] = True
            if match[a] == -1:
                break
            a = p[match[a]]
        while True:
            b = base[b]
            if marked[b]:
                return b
            b = p[match[b]]

    def mark_path(v: int, b: int, children: int) -> None:
        while base[v] != b:
            blossom[base[v]] = blossom[base[match[v]]] = True
            p[v] = children
            children = match[v]
            v = p[match[v]]

    def find_path(root: int) -> int:
        for i in range(n):
            used[i] = False
            p[i] = -1
            base[i] = i
        used[root] = True
        queue = [root]
        qi = 0
        while qi < len(queue):
            v = queue[qi]
            qi += 1
            for to in g[v]:
                if base[v] == base[to] or match[v] == to:
                    continue
                if to == root or (match[to] != -1 and p[match[to]] != -1):
                    curbase = lca(v, to)
                    for i in range(n):
                        blossom[i] = False
                    mark_path(v, curbase, to)
                    mark_path(to, curbase, v)
                    for i in range(n):
                        if blossom[base[i]]:
                            base[i] = curbase
                            if not used[i]:
                                used[i] = True
                                queue.append(i)
                elif p[to] == -1:
                    p[to] = v
                    if match[to] == -1:
                        return to
                    to = match[to]
                    used[to] = True
                    queue.append(to)
        return -1

    for i in range(n):
        if match[i] == -1:
            v = find_path(i)
            if v == -1:
                return False
            while v != -1:
                pv = p[v]
                ppv = match[pv]
                match[v] = pv
                match[pv] = v
                v = ppv
    return True


@dataclass(slots=True)
class _SolveFrame:
    prop_trail: list[int] = field(default_factory=list)
    best_e: int = -2
    next_idx: int = 0
    branch_trail: list[int] = field(default_factory=list)


class _KekuleSolver:
    """Backtracking Kekulé double-bond assignment solver with unit propagation."""

    def __init__(
        self,
        nodes: list[int],
        adj: dict[int, list[int]],
        allowed: dict[int, set[int]],
        depth_limit: int = 20000,
    ) -> None:
        self.nodes = nodes
        self.allowed = allowed
        self.depth_limit = depth_limit
        self.steps = 0

        node_set = set(nodes)
        self.assigned: dict[int, int] = dict.fromkeys(nodes, 0)
        self.rem_deg: dict[int, int] = {v: sum(1 for u in adj[v] if u in node_set) for v in nodes}
        self.edges: list[tuple[int, int]] = []
        seen_e: set[tuple[int, int]] = set()
        for u in nodes:
            for v in adj[u]:
                if v in node_set:
                    key = (min(u, v), max(u, v))
                    if key not in seen_e:
                        seen_e.add(key)
                        self.edges.append(key)
        self.inc_edges: dict[int, list[int]] = {v: [] for v in nodes}
        for eidx, (u, v) in enumerate(self.edges):
            self.inc_edges[u].append(eidx)
            self.inc_edges[v].append(eidx)
        self.estate = [-1] * len(self.edges)

    def _can_satisfy(self, v: int) -> bool:
        a, r = self.assigned[v], self.rem_deg[v]
        return any(a <= t <= a + r for t in self.allowed[v])

    def _assign(self, eidx: int, val: int, trail: list[int]) -> bool:
        if self.estate[eidx] != -1:
            return self.estate[eidx] == val
        u, v = self.edges[eidx]
        self.estate[eidx] = val
        trail.append(eidx)
        self.rem_deg[u] -= 1
        self.rem_deg[v] -= 1
        if val == 1:
            self.assigned[u] += 1
            self.assigned[v] += 1
        return self._can_satisfy(u) and self._can_satisfy(v)

    def _undo(self, trail: list[int]) -> None:
        while trail:
            eidx = trail.pop()
            val = self.estate[eidx]
            u, v = self.edges[eidx]
            self.estate[eidx] = -1
            self.rem_deg[u] += 1
            self.rem_deg[v] += 1
            if val == 1:
                self.assigned[u] -= 1
                self.assigned[v] -= 1

    def _propagate(self, trail: list[int]) -> bool:
        changed = True
        while changed:
            changed = False
            for v in self.nodes:
                a, r = self.assigned[v], self.rem_deg[v]
                if r == 0:
                    if a not in self.allowed[v]:
                        return False
                    continue
                opts = [t for t in self.allowed[v] if a <= t <= a + r]
                if not opts:
                    return False
                if len(opts) == 1:
                    target = opts[0]
                    forced = 0 if a == target else (1 if a + r == target else -1)
                    if forced != -1:
                        for eidx in self.inc_edges[v]:
                            if self.estate[eidx] == -1:
                                if not self._assign(eidx, forced, trail):
                                    return False
                                changed = True
        return True

    def _pick_edge(self) -> int:
        best_e = -1
        best_score = 10**9
        for v in self.nodes:
            if self.rem_deg[v] > 0:
                score = self.rem_deg[v] * 2 + (len(self.allowed[v]) - 1)
                if score < best_score:
                    for eidx in self.inc_edges[v]:
                        if self.estate[eidx] == -1:
                            best_score = score
                            best_e = eidx
                            break
        return best_e

    def solve(self) -> bool:
        stack: list[_SolveFrame] = [_SolveFrame()]
        while stack:
            frame = stack[-1]
            if frame.best_e == -2:
                self.steps += 1
                if self.steps > self.depth_limit:
                    while stack:
                        f = stack.pop()
                        self._undo(f.branch_trail)
                        self._undo(f.prop_trail)
                    return False  # fail closed rather than falsely accepting unverified components
                if not self._propagate(frame.prop_trail):
                    self._undo(frame.prop_trail)
                    stack.pop()
                    continue
                best_e = self._pick_edge()
                if best_e == -1:
                    if all(self.assigned[v] in self.allowed[v] for v in self.nodes):
                        return True
                    self._undo(frame.prop_trail)
                    stack.pop()
                    continue
                frame.best_e = best_e
            if frame.branch_trail:
                self._undo(frame.branch_trail)
            advanced = False
            while frame.next_idx < 2:
                val = 1 if frame.next_idx == 0 else 0
                frame.next_idx += 1
                if self._assign(frame.best_e, val, frame.branch_trail):
                    stack.append(_SolveFrame())
                    advanced = True
                    break
                self._undo(frame.branch_trail)
            if not advanced:
                self._undo(frame.prop_trail)
                stack.pop()
        return False


def component_kekulizable(
    nodes: list[int],
    adj: dict[int, list[int]],
    allowed: dict[int, set[int]],
) -> bool:
    """Return True if a connected aromatic component admits a valid Kekulé assignment."""
    if all(len(allowed[v]) == 1 for v in nodes):
        req = [v for v in nodes if 1 in allowed[v]]
        return _has_perfect_matching(req, adj)
    return _KekuleSolver(nodes, adj, allowed).solve()


def check_kekulizable(graph: MolecularGraph) -> tuple[bool, list[str]]:
    """Verify aromatic atoms/bonds lie in cycles and admit a valid Kekulé assignment."""
    atom_by_id = {a.id: a for a in graph.atoms}
    for bond in graph.bonds:
        if bond.canonical_order is None and not (
            atom_by_id[bond.u].aromatic and atom_by_id[bond.v].aromatic
        ):
            return False, [
                f"Explicit aromatic bond ':' between non-aromatic endpoint(s): {bond.u}-{bond.v}"
            ]

    arom_nodes = {a.id for a in graph.atoms if a.aromatic}
    if not arom_nodes:
        return True, []

    arom_adj: dict[int, list[int]] = {v: [] for v in arom_nodes}
    seen_arom_edges: set[tuple[int, int]] = set()
    non_arom_order: dict[int, int] = dict.fromkeys(arom_nodes, 0)
    has_exo_multi: dict[int, bool] = dict.fromkeys(arom_nodes, False)

    for bond in graph.bonds:
        if bond.canonical_order is None:
            if bond.u == bond.v:
                return False, [f"Self-loop aromatic bond on atom {bond.u}"]
            if bond.u in arom_nodes and bond.v in arom_nodes:
                ek = (min(bond.u, bond.v), max(bond.u, bond.v))
                if ek in seen_arom_edges:
                    return False, [f"Parallel aromatic bond between atoms {ek[0]} and {ek[1]}"]
                seen_arom_edges.add(ek)
                arom_adj[bond.u].append(bond.v)
                arom_adj[bond.v].append(bond.u)
        else:
            order = bond.canonical_order or 1
            mult = 2 if bond.u == bond.v else 1
            if bond.u in arom_nodes:
                non_arom_order[bond.u] += mult * order
                if order >= 2:
                    has_exo_multi[bond.u] = True
            if bond.v in arom_nodes and bond.v != bond.u:
                non_arom_order[bond.v] += order
                if order >= 2:
                    has_exo_multi[bond.v] = True

    bridges = aromatic_bridges(arom_nodes, arom_adj)
    for bond in graph.bonds:
        if bond.symbol == ":" and (min(bond.u, bond.v), max(bond.u, bond.v)) in bridges:
            return False, [
                f"Explicit aromatic bond ':' is not in an aromatic cycle: {bond.u}-{bond.v}"
            ]

    in_cycle: set[int] = set()
    cycle_adj: dict[int, list[int]] = {v: [] for v in arom_nodes}
    for u in arom_nodes:
        for v in arom_adj[u]:
            if (min(u, v), max(u, v)) not in bridges:
                in_cycle.add(u)
                in_cycle.add(v)
                cycle_adj[u].append(v)
            else:
                non_arom_order[u] += 1

    acyclic = sorted(arom_nodes - in_cycle)
    if acyclic:
        return False, [f"Aromatic atom(s) not in any aromatic cycle: {acyclic[:5]}"]

    allowed: dict[int, set[int]] = {}
    for v in arom_nodes:
        opts = allowed_double_bonds(
            atom_by_id[v], non_arom_order[v], len(cycle_adj[v]), has_exo_multi=has_exo_multi[v]
        )
        if not opts:
            return False, [f"No valid Kekule degree for aromatic atom {atom_by_id[v].raw} (id {v})"]
        allowed[v] = opts

    seen: set[int] = set()
    for v in sorted(arom_nodes):
        if v in seen:
            continue
        comp: list[int] = []
        stack = [v]
        seen.add(v)
        while stack:
            u = stack.pop()
            comp.append(u)
            for w in cycle_adj[u]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        if not component_kekulizable(comp, cycle_adj, allowed):
            return False, [
                f"Non-kekulizable aromatic component containing atoms {sorted(comp)[:6]}"
            ]
    return True, []
