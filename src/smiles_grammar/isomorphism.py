"""2D labeled molecular graph isomorphism with 1-WL refinement and individualization."""

from .chemistry import needs_bracket
from .kekule import aromatic_bridges
from .types import Atom, Bond, MolecularGraph

type BondLabel = tuple[int, bool]
type LabeledAdj = dict[int, dict[int, list[BondLabel]]]
type AtomLabel = tuple[str, bool, int, int, int, int]
type PrevNbrs = list[list[tuple[int, list[BondLabel]]]]


def component_nodes(graph: MolecularGraph) -> list[list[int]]:
    """Partition ``graph`` atom IDs into sorted connected components."""
    adj = graph.adjacency()
    seen: set[int] = set()
    comps: list[list[int]] = []
    for atom in graph.atoms:
        if atom.id in seen:
            continue
        comp: list[int] = []
        stack = [atom.id]
        seen.add(atom.id)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v, _ in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        comp.sort()
        comps.append(comp)
    return comps


def _atom_label(atom: Atom) -> AtomLabel:
    h_norm = atom.explicit_h if atom.explicit_h is not None else (0 if needs_bracket(atom) else -1)
    return (
        atom.symbol,
        atom.aromatic,
        atom.charge,
        h_norm,
        -1 if atom.isotope is None else atom.isotope,
        0 if atom.atom_class is None else atom.atom_class,
    )


def _bond_label(bond: Bond, *, demoted: bool = False) -> BondLabel:
    if demoted:
        return (1, False)
    order = bond.canonical_order
    return (order if order is not None else -1, order is None)


def _build_labeled_adj(atom_ids: dict[int, Atom], bonds: list[Bond]) -> LabeledAdj:
    arom_nodes = {aid for aid, a in atom_ids.items() if a.aromatic}
    bridges: set[tuple[int, int]] = set()
    if arom_nodes:
        arom_adj: dict[int, list[int]] = {v: [] for v in arom_nodes}
        for b in bonds:
            if b.canonical_order is None and b.u in arom_nodes and b.v in arom_nodes and b.u != b.v:
                arom_adj[b.u].append(b.v)
                arom_adj[b.v].append(b.u)
        bridges = aromatic_bridges(arom_nodes, arom_adj)

    adj: LabeledAdj = {aid: {} for aid in atom_ids}
    for b in bonds:
        demoted = b.symbol is None and b.aromatic and (min(b.u, b.v), max(b.u, b.v)) in bridges
        bl = _bond_label(b, demoted=demoted)
        adj[b.u].setdefault(b.v, []).append(bl)
        if b.u != b.v:
            adj[b.v].setdefault(b.u, []).append(bl)
    for nbrs in adj.values():
        for blist in nbrs.values():
            blist.sort()
    return adj


def _wl_step(
    col: dict[int, int],
    adj: LabeledAdj,
    table: dict[object, int],
    allowed_nodes: set[int] | None = None,
) -> dict[int, int]:
    nxt: dict[int, int] = {}
    for u, c_cur in col.items():
        inc = tuple(
            sorted(
                (tuple(blist), col[nbr])
                for nbr, blist in adj[u].items()
                if allowed_nodes is None or nbr in allowed_nodes
            )
        )
        key = (c_cur, inc)
        cid = table.get(key)
        if cid is None:
            cid = len(table)
            table[key] = cid
        nxt[u] = cid
    return nxt


def _refine_wl_pair(
    col1: dict[int, int],
    adj1: LabeledAdj,
    col2: dict[int, int],
    adj2: LabeledAdj,
    *,
    nodes1: set[int] | None = None,
    nodes2: set[int] | None = None,
) -> tuple[dict[int, int], dict[int, int]] | None:
    """Run joint iterative 1-WL color refinement; return ``None`` if histograms diverge."""
    prev_classes = len(set(col1.values()) | set(col2.values()))
    for _ in range(len(col1)):
        table: dict[object, int] = {}
        new1 = _wl_step(col1, adj1, table, nodes1)
        new2 = _wl_step(col2, adj2, table, nodes2)
        if sorted(new1.values()) != sorted(new2.values()):
            return None
        col1, col2 = new1, new2
        if len(table) == prev_classes:
            break
        prev_classes = len(table)
    return col1, col2


def _build_connected_order(
    comp: list[int],
    adj: LabeledAdj,
    rc: dict[int, int],
    rc2_by_col: dict[int, list[int]],
    root: int,
) -> tuple[list[int], PrevNbrs]:
    """Order ``comp`` from ``root``, closing shortest cycles first via BFS-position tie-breaks."""
    remaining = set(comp)
    order: list[int] = [root]
    pos: dict[int, int] = {root: 0}
    remaining.remove(root)
    while remaining:
        nxt = max(
            remaining,
            key=lambda u: (
                sum(1 for v in adj[u] if v in pos and v != u),
                -min((pos[v] for v in adj[u] if v in pos and v != u), default=10**9),
                -len(rc2_by_col[rc[u]]),
                sum(len(bl) for bl in adj[u].values()),
                -u,
            ),
        )
        pos[nxt] = len(order)
        order.append(nxt)
        remaining.remove(nxt)

    seen_prefix: set[int] = set()
    prev_nbrs: PrevNbrs = []
    for u in order:
        prev_nbrs.append([(v, bl) for v, bl in adj[u].items() if v in seen_prefix and v != u])
        seen_prefix.add(u)
    return order, prev_nbrs


def _comp_backtrack(
    start_idx: int,
    order: list[int],
    prev_nbrs: PrevNbrs,
    adj1: LabeledAdj,
    adj2: LabeledAdj,
    rc1: dict[int, int],
    rc2: dict[int, int],
    rc2_by_col: dict[int, list[int]],
    m12: dict[int, int],
    m21: dict[int, int],
    used2: set[int],
) -> bool:
    if start_idx == len(order):
        return True

    def _cands_at(idx: int) -> list[int]:
        u1 = order[idx]
        u1_col = rc1[u1]
        p_nbrs = prev_nbrs[idx]
        if p_nbrs:
            anchor_v1, anchor_bl1 = p_nbrs[0]
            anchor_u2 = m12[anchor_v1]
            cands = [
                u2
                for u2, bl2 in adj2[anchor_u2].items()
                if bl2 == anchor_bl1 and rc2[u2] == u1_col and u2 not in used2
            ]
            for v1, bl1 in p_nbrs[1:]:
                v2 = m12[v1]
                cands = [u2 for u2 in cands if adj2[u2].get(v2) == bl1]
                if not cands:
                    return []
            return cands
        return [u2 for u2 in rc2_by_col[u1_col] if u2 not in used2]

    first_cands = _cands_at(start_idx)
    if not first_cands:
        return False
    # Frame: (idx, cands, next_pos, chosen_u2)
    stack: list[tuple[int, list[int], int, int | None]] = [(start_idx, first_cands, 0, None)]
    while stack:
        idx, cands, next_pos, chosen_u2 = stack[-1]
        u1 = order[idx]
        if chosen_u2 is not None:
            del m12[u1]
            del m21[chosen_u2]
            used2.remove(chosen_u2)
        u1_nbrs = adj1[u1]
        u1_self = u1_nbrs.get(u1)
        advanced = False
        while next_pos < len(cands):
            u2 = cands[next_pos]
            next_pos += 1
            u2_nbrs = adj2[u2]
            if u2_nbrs.get(u2) != u1_self:
                continue
            if any(v2 != u2 and v2 in m21 and m21[v2] not in u1_nbrs for v2 in u2_nbrs):
                continue
            m12[u1] = u2
            m21[u2] = u1
            used2.add(u2)
            stack[-1] = (idx, cands, next_pos, u2)
            if idx + 1 == len(order):
                return True
            nxt_cands = _cands_at(idx + 1)
            if nxt_cands:
                stack.append((idx + 1, nxt_cands, 0, None))
                advanced = True
                break
            del m12[u1]
            del m21[u2]
            used2.remove(u2)
            stack[-1] = (idx, cands, next_pos, None)
        if not advanced:
            stack.pop()
    return False


def _match_component(
    c1: list[int],
    c2: list[int],
    col1: dict[int, int],
    col2: dict[int, int],
    adj1: LabeledAdj,
    adj2: LabeledAdj,
) -> bool:
    c2_by_col: dict[int, list[int]] = {}
    for u2 in c2:
        c2_by_col.setdefault(col2[u2], []).append(u2)

    u0 = min(
        c1,
        key=lambda u: (len(c2_by_col[col1[u]]), -sum(len(bl) for bl in adj1[u].values()), u),
    )
    u0_self = adj1[u0].get(u0)
    root_cands = c2_by_col[col1[u0]]
    need_indiv = len(root_cands) > 1
    c1_set, c2_set = set(c1), set(c2)

    for u2_root in root_cands:
        if adj2[u2_root].get(u2_root) != u0_self:
            continue
        if need_indiv:
            rc1 = {u: col1[u] for u in c1}
            rc2 = {u: col2[u] for u in c2}
            rc1[u0] = -1
            rc2[u2_root] = -1
            refined = _refine_wl_pair(rc1, adj1, rc2, adj2, nodes1=c1_set, nodes2=c2_set)
            if refined is None:
                continue
            rc1, rc2 = refined
        else:
            rc1, rc2 = col1, col2

        rc2_by_col: dict[int, list[int]] = {}
        for u2 in c2:
            rc2_by_col.setdefault(rc2[u2], []).append(u2)
        order, prev_nbrs = _build_connected_order(c1, adj1, rc1, rc2_by_col, u0)
        if _comp_backtrack(
            1,
            order,
            prev_nbrs,
            adj1,
            adj2,
            rc1,
            rc2,
            rc2_by_col,
            {u0: u2_root},
            {u2_root: u0},
            {u2_root},
        ):
            return True
    return False


def _comp_sig(
    comp: list[int], col: dict[int, int], adj: LabeledAdj
) -> tuple[int, int, tuple[int, ...]]:
    edge_cnt = sum(
        len(blist) if nbr != u else 2 * len(blist) for u in comp for nbr, blist in adj[u].items()
    )
    return (len(comp), edge_cnt // 2, tuple(sorted(col[u] for u in comp)))


def graphs_isomorphic_by_map(g1: MolecularGraph, g2: MolecularGraph) -> bool:
    """Verify two MolecularGraphs are isomorphic as 2D labeled graphs.

    Compares parsed 2D OpenSMILES graphs (demoting aromatic-subgraph bridges like biphenyl
    without running Hückel aromaticity re-perception on peri-fused systems like fluoranthene).
    Normalizes ``atom_class=None`` with ``0`` and bracket-atom ``explicit_h=None`` with ``0``,
    refines vertices via joint iterative 1-WL color refinement, and matches components with
    root individualization and connected-frontier backtracking.
    """
    n = len(g1.atoms)
    if n != len(g2.atoms) or len(g1.bonds) != len(g2.bonds):
        return False
    if n == 0:
        return True

    a1_by_id = {a.id: a for a in g1.atoms}
    a2_by_id = {a.id: a for a in g2.atoms}
    if len(a1_by_id) != n or len(a2_by_id) != n:
        return False

    lbl1 = {aid: _atom_label(a) for aid, a in a1_by_id.items()}
    lbl2 = {aid: _atom_label(a) for aid, a in a2_by_id.items()}
    if sorted(lbl1.values()) != sorted(lbl2.values()):
        return False

    adj1 = _build_labeled_adj(a1_by_id, g1.bonds)
    adj2 = _build_labeled_adj(a2_by_id, g2.bonds)

    palette: dict[AtomLabel, int] = {}
    col1 = {aid: palette.setdefault(lbl, len(palette)) for aid, lbl in lbl1.items()}
    col2 = {aid: palette.setdefault(lbl, len(palette)) for aid, lbl in lbl2.items()}
    refined = _refine_wl_pair(col1, adj1, col2, adj2)
    if refined is None:
        return False
    col1, col2 = refined

    comps1, comps2 = component_nodes(g1), component_nodes(g2)
    if len(comps1) != len(comps2):
        return False

    by_sig1: dict[tuple[int, int, tuple[int, ...]], list[list[int]]] = {}
    by_sig2: dict[tuple[int, int, tuple[int, ...]], list[list[int]]] = {}
    for c in comps1:
        by_sig1.setdefault(_comp_sig(c, col1, adj1), []).append(c)
    for c in comps2:
        by_sig2.setdefault(_comp_sig(c, col2, adj2), []).append(c)
    if by_sig1.keys() != by_sig2.keys():
        return False

    for sig, group1 in by_sig1.items():
        group2 = by_sig2[sig]
        if len(group1) != len(group2):
            return False
        unmatched = list(range(len(group2)))
        for c1 in group1:
            matched_pos = next(
                (
                    pos
                    for pos, j in enumerate(unmatched)
                    if _match_component(c1, group2[j], col1, col2, adj1, adj2)
                ),
                None,
            )
            if matched_pos is None:
                return False
            unmatched.pop(matched_pos)
    return True
