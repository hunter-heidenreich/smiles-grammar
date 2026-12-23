"""Admissible closing-budget lower bounds for ``IncrementalSmilesMask``."""

from collections import Counter
from typing import Protocol, Self

from .chemistry import bond_min_order
from .types import MaskState

_UNBOUNDED_VALENCE = 10**6


def _rem_val(st: MaskState, atom_id: int) -> int:
    max_v = st.max_valence[atom_id]
    return _UNBOUNDED_VALENCE if max_v is None else max_v - st.used_valence[atom_id]


class BudgetMask(Protocol):
    """Minimal mask interface required by ``min_tokens_to_close``."""

    layers: frozenset[str]
    _state: MaskState
    _vocab_max_val: int
    _has_dot: bool
    _ring_labels: frozenset[int]

    def _allows(self, tok: str, layers: frozenset[str]) -> bool: ...
    def clone(self) -> Self: ...
    def step(self, tok: str) -> bool: ...


def _fmt_rnum(label: int) -> str:
    return str(label) if 0 <= label <= 9 else f"%{label:02d}"


def _min_extra_tokens_for_vol(rem_total: int, v_max: int, *, has_dot: bool) -> int:
    """Minimum extra tokens (atoms and optional ``.``) to absorb ``rem_total`` valence."""
    if rem_total <= 0:
        return 0
    if v_max >= 4:
        return (rem_total + (v_max - 2) - 1) // (v_max - 2)
    if v_max == 3:
        if has_dot:
            q, r = divmod(rem_total, 3)
            return 2 * q + (0 if r == 0 else (1 if r == 1 else 2))
        return rem_total
    if v_max == 2:
        return 2 * ((rem_total + 1) // 2) if has_dot else 999
    if v_max == 1:
        return 2 * rem_total if has_dot else 999
    return 999


def _min_atoms_for_orders(
    orders: list[int],
    max_same: int,
    *,
    first_cap: int,
    mid_cap: int,
    has_dot: bool,
) -> int:
    """Admissible lower bound on extra tokens (incl. first atom) to absorb ``orders``."""
    if not orders:
        return 0
    need = max(1, max_same)
    total = sum(orders)
    max_ord = max(orders)
    v_max = mid_cap + 2
    max_atom_cap = max(first_cap, mid_cap + (2 if has_dot else 1))
    if max_ord > max_atom_cap:
        return 999
    if first_cap <= 0:
        if has_dot and v_max >= 1:
            return max(need, 1 + _min_extra_tokens_for_vol(total, v_max, has_dot=has_dot))
        return 999
    if total <= first_cap and max_same <= 1:
        return 1
    rem_total = max(0, total - first_cap)
    return max(need, 1 + _min_extra_tokens_for_vol(rem_total, v_max, has_dot=has_dot))


def _edge_eligible(st: MaskState, op: int, atom_id: int | None, check_simple: bool) -> bool:
    if not check_simple:
        return True
    if atom_id is None:
        return True
    return op != atom_id and (min(op, atom_id), max(op, atom_id)) not in st.existing_edges


def _pigeonhole_base(
    st: MaskState,
    per_open: Counter[int],
    accessible: list[int],
    rem_map: dict[int, int],
    *,
    need_mandatory: bool,
    mand_parent: int | None,
    mand_rem: int,
    check_simple: bool,
    check_val: bool,
) -> tuple[int, dict[int, int], dict[int, int], dict[int, int]]:
    if not check_simple:
        return 0, {}, {}, {}
    op_min_ord: dict[int, int] = {}
    for info in st.open_rings.values():
        ord_r = bond_min_order(info.bond_sym) if check_val else 1
        prev = op_min_ord.get(info.atom_id)
        if prev is None or ord_r < prev:
            op_min_ord[info.atom_id] = ord_r

    avail_by_op: dict[int, int] = {}
    leftover: dict[int, int] = {}
    for op, count in per_open.items():
        min_op_ord = op_min_ord[op]
        avail = sum(
            1
            for a in accessible
            if _edge_eligible(st, op, a, True) and (not check_val or rem_map[a] >= min_op_ord)
        )
        if need_mandatory and op != mand_parent and (not check_val or mand_rem >= min_op_ord):
            avail += 1
        avail_by_op[op] = avail
        leftover[op] = max(0, count - avail)

    lb = max(leftover.values(), default=0)
    if check_val:
        pool_rem = sum(rem_map.values()) + (mand_rem if need_mandatory else 0)
        max_c = max(per_open.values(), default=0)
        while lb < max_c:
            needed_val = sum(max(0, count - lb) * op_min_ord[op] for op, count in per_open.items())
            if needed_val <= pool_rem:
                break
            lb += 1
    return lb, leftover, avail_by_op, op_min_ord


def _branch_extra_core(
    st: MaskState,
    per_open: Counter[int],
    all_orders: list[int],
    accessible: list[int],
    rem_by_a: dict[int, int],
    *,
    need_mandatory: bool,
    mand_parent: int | None,
    mand_cap: int,
    v_max: int,
    has_dot: bool,
    check_simple: bool,
    check_val: bool,
) -> int:
    pigeonhole_0, leftover_0, avail_0, op_min_ord = _pigeonhole_base(
        st,
        per_open,
        accessible,
        rem_by_a,
        need_mandatory=need_mandatory,
        mand_parent=mand_parent,
        mand_rem=mand_cap,
        check_simple=check_simple,
        check_val=check_val,
    )

    needs_extra_atom = False
    for info in st.open_rings.values():
        ord_r = bond_min_order(info.bond_sym) if check_val else 1
        can_place = any(
            _edge_eligible(st, info.atom_id, a, check_simple)
            and (not check_val or rem_by_a[a] >= ord_r)
            for a in accessible
        )
        if (
            not can_place
            and need_mandatory
            and (not check_simple or info.atom_id != mand_parent)
            and (not check_val or mand_cap >= ord_r)
        ):
            can_place = True
        if not can_place:
            needs_extra_atom = True
            break

    pool_cap = sum(rem_by_a.values()) + (mand_cap if need_mandatory else 0)
    total_ord = sum(all_orders)
    if pigeonhole_0 == 0 and not needs_extra_atom and (not check_val or total_ord <= pool_cap):
        return 0

    hosts: list[tuple[str, int]] = [
        ("a", a) for a in accessible if (not check_val or rem_by_a[a] >= 1)
    ]
    if need_mandatory and (not check_val or mand_cap >= 1):
        hosts.append(("m", -1))

    chain_cost = 999
    excess = max(0, total_ord - (pool_cap - 1)) if check_val else 0
    vol_atoms = (
        1 + _min_extra_tokens_for_vol(excess - (v_max - 1), v_max, has_dot=has_dot)
        if check_val and excess > v_max - 1
        else 1
    )
    if not hosts:
        chain_cost = 999
    elif not check_simple:
        chain_cost = max(1, vol_atoms)
    elif not check_val:
        p_h = pigeonhole_0
        if len(hosts) == 1 and hosts[0][0] == "a" and leftover_0.get(hosts[0][1], 0) > 0:
            p_h = max(p_h, 1 + leftover_0[hosts[0][1]])
        chain_cost = max(1, p_h, vol_atoms)
    else:
        pool_rem_h = pool_cap - 1
        max_c = max(per_open.values(), default=0)
        op_min_ords_set = set(op_min_ord.values())
        seen_deltas: set[frozenset[int]] = set()
        single_host = len(hosts) == 1
        for kind, host_id in hosts:
            if kind == "a":
                r = rem_by_a[host_id]
                delta_ops = (
                    frozenset(
                        op
                        for op, m_ord in op_min_ord.items()
                        if r == m_ord and _edge_eligible(st, op, host_id, True)
                    )
                    if r in op_min_ords_set
                    else frozenset()
                )
            else:
                delta_ops = (
                    frozenset(
                        op
                        for op, m_ord in op_min_ord.items()
                        if mand_cap == m_ord and op != mand_parent
                    )
                    if mand_cap in op_min_ords_set
                    else frozenset()
                )
            if not single_host and delta_ops in seen_deltas:
                continue
            seen_deltas.add(delta_ops)
            if delta_ops:
                leftover_h = {
                    op: max(0, count - (avail_0[op] - (1 if op in delta_ops else 0)))
                    for op, count in per_open.items()
                }
            else:
                leftover_h = leftover_0
            p_h = max(leftover_h.values(), default=0)
            while p_h < max_c:
                needed_val = sum(
                    max(0, count - p_h) * op_min_ord[op] for op, count in per_open.items()
                )
                if needed_val <= pool_rem_h:
                    break
                p_h += 1
            if single_host and kind == "a" and leftover_h.get(host_id, 0) > 0:
                p_h = max(p_h, 1 + leftover_h[host_id])
            chain_cost = min(chain_cost, max(1, p_h, vol_atoms))

    dot_cost = 999
    if has_dot:
        excess_d = max(0, total_ord - pool_cap) if check_val else 0
        vol_d = (
            1 + _min_extra_tokens_for_vol(excess_d - v_max, v_max, has_dot=has_dot)
            if check_val and excess_d > v_max
            else 1
        )
        dot_cost = 1 + max(1, pigeonhole_0, vol_d)
    return min(chain_cost, dot_cost)


def _branch_aware_extra(
    st: MaskState,
    per_open: Counter[int],
    all_orders: list[int],
    *,
    need_mandatory: bool,
    v_max: int,
    has_dot: bool,
    check_simple: bool,
    check_val: bool,
    check_syntax: bool = True,
) -> int:
    accessible: list[int] = []
    seen_acc: set[int] = set()
    if (not need_mandatory or not check_syntax) and st.prev_atom is not None:
        accessible.append(st.prev_atom)
        seen_acc.add(st.prev_atom)
    for anc in reversed(st.branch_stack):
        if anc not in seen_acc:
            accessible.append(anc)
            seen_acc.add(anc)

    if need_mandatory:
        if st.prev_atom is None:
            mand_cap = v_max
            mand_parent = None
        elif st.expect_atom_after_bond:
            mand_cap = v_max - (bond_min_order(st.pending_bond) if check_val else 1)
            mand_parent = st.prev_atom
        elif st.expect_atom_after_dot or st.next_atom_id == 0:
            mand_cap = v_max
            mand_parent = None
        else:
            mand_cap = v_max - 1
            mand_parent = st.prev_atom
    else:
        mand_cap = 0
        mand_parent = None

    if check_val:
        accessible = [a for a in accessible if _rem_val(st, a) > 0]

    rem_raw = {a: (_rem_val(st, a) if check_val else _UNBOUNDED_VALENCE) for a in accessible}
    rem_by_a = dict(rem_raw)
    if need_mandatory and check_val and mand_parent in rem_by_a:
        parent_cost = bond_min_order(st.pending_bond) if st.expect_atom_after_bond else 1
        rem_by_a[mand_parent] = max(0, rem_by_a[mand_parent] - parent_cost)

    if need_mandatory and check_val and mand_cap < 0:
        best = 999
    else:
        best = _branch_extra_core(
            st,
            per_open,
            all_orders,
            accessible,
            rem_by_a,
            need_mandatory=need_mandatory,
            mand_parent=mand_parent,
            mand_cap=mand_cap,
            v_max=v_max,
            has_dot=has_dot,
            check_simple=check_simple,
            check_val=check_val,
        )

    if not check_syntax and need_mandatory and has_dot and mand_parent is not None:
        dot_first = 1 + _branch_extra_core(
            st,
            per_open,
            all_orders,
            accessible,
            rem_raw,
            need_mandatory=True,
            mand_parent=None,
            mand_cap=v_max,
            v_max=v_max,
            has_dot=has_dot,
            check_simple=check_simple,
            check_val=check_val,
        )
        best = min(best, dot_first)
    return best


def _pack_cost_no_branches(
    st: MaskState,
    per_open: Counter[int],
    all_orders: list[int],
    eligible_min: dict[int, int],
    eligible_max: dict[int, int],
    *,
    rem: int,
    bond_budget: int,
    dot_prefix: int,
    v_max: int,
    has_dot: bool,
    check_simple: bool,
    check_val: bool,
) -> int:
    assert st.prev_atom is not None
    n_rings = len(all_orders)
    if check_simple:
        can_close_all = len(eligible_min) == n_rings and sum(eligible_min.values()) <= bond_budget
    else:
        can_close_all = sum(all_orders) <= bond_budget
    if can_close_all:
        return 0
    if dot_prefix and not has_dot:
        return 999

    if check_simple:
        max_op = max(per_open.values())
        rem_same = max_op
        for t in range(1, max_op):
            need_ops = [op for op, cnt in per_open.items() if cnt > t]
            if (
                all(per_open[op] == t + 1 and op in eligible_min for op in need_ops)
                and sum(eligible_min[op] for op in need_ops) <= bond_budget
            ):
                rem_same = t
                break
    else:
        rem_same = 1

    if check_val:
        max_abs = min(bond_budget, sum(eligible_max.values()) if check_simple else sum(all_orders))
        rem_total = max(1, sum(all_orders) - max_abs)
    else:
        rem_total = 1

    max_unclosable_ord = 1
    if check_val:
        for info in st.open_rings.values():
            ord_r = bond_min_order(info.bond_sym)
            if (
                not _edge_eligible(st, info.atom_id, st.prev_atom, check_simple)
                or ord_r > bond_budget
            ):
                max_unclosable_ord = max(max_unclosable_ord, ord_r)

    first_cap = v_max if dot_prefix else v_max - 1
    if not dot_prefix and check_simple and per_open.get(st.prev_atom, 0) > 0:
        rem_same = max(rem_same, 1 + per_open[st.prev_atom])
    max_atom_cap = max(first_cap, v_max - 2 + (2 if has_dot else 1))
    if check_val and max_unclosable_ord > max_atom_cap:
        return 999
    if check_val and first_cap <= 0 and not has_dot:
        return 999

    if not check_val or rem_total <= first_cap:
        vol_need = 1
    elif not dot_prefix and v_max == 2 and not has_dot:
        vol_need = 1 + 3 * (rem_total - first_cap) if rem_total <= rem else 999
    elif first_cap <= 0:
        vol_need = 1 + _min_extra_tokens_for_vol(rem_total, v_max, has_dot=has_dot)
    else:
        vol_need = 1 + _min_extra_tokens_for_vol(rem_total - first_cap, v_max, has_dot=has_dot)
    atoms_need = max(1, rem_same, vol_need)
    return (1 + atoms_need) if dot_prefix else atoms_need


def _no_branch_prev_atom_extra(
    st: MaskState,
    per_open: Counter[int],
    all_orders: list[int],
    *,
    v_max: int,
    has_dot: bool,
    check_simple: bool,
    check_val: bool,
) -> int:
    assert st.prev_atom is not None
    rem = max(0, _rem_val(st, st.prev_atom)) if check_val else _UNBOUNDED_VALENCE
    eligible_min: dict[int, int] = {}
    eligible_max: dict[int, int] = {}
    for info in st.open_rings.values():
        if not _edge_eligible(st, info.atom_id, st.prev_atom, check_simple):
            continue
        ord_r = bond_min_order(info.bond_sym) if check_val else 1
        prev_min = eligible_min.get(info.atom_id)
        if prev_min is None or ord_r < prev_min:
            eligible_min[info.atom_id] = ord_r
        prev_max = eligible_max.get(info.atom_id)
        if prev_max is None or ord_r > prev_max:
            eligible_max[info.atom_id] = ord_r

    def _pack(budget: int, dot: int) -> int:
        return _pack_cost_no_branches(
            st,
            per_open,
            all_orders,
            eligible_min,
            eligible_max,
            rem=rem,
            bond_budget=budget,
            dot_prefix=dot,
            v_max=v_max,
            has_dot=has_dot,
            check_simple=check_simple,
            check_val=check_val,
        )

    if check_val and rem == 0:
        return _pack(0, 1)
    if check_val:
        return min(_pack(rem - 1, 0), _pack(rem, 1))
    return _pack(999, 0)


def min_tokens_to_close(mask: BudgetMask, layers: frozenset[str] | None = None) -> int:
    """Return an admissible lower bound on tokens needed from ``mask`` to reach ``can_accept()``."""
    active = mask.layers if layers is None else layers
    return _min_tokens_to_close_impl(
        mask,
        active,
        allow_free_open=True,
        allow_nonsyntax=True,
        allow_pop=True,
    )


def _min_tokens_to_close_impl(
    mask: BudgetMask,
    active: frozenset[str],
    *,
    allow_free_open: bool,
    allow_nonsyntax: bool,
    allow_pop: bool,
) -> int:
    st = mask._state
    check_syntax = "syntax" in active
    check_val = "valence" in active
    check_simple = "simple_graph" in active
    n_branches = len(st.branch_stack)
    n_rings = len(st.open_rings) if "ring_balance" in active else 0
    v_max = mask._vocab_max_val if check_val else 999
    has_dot = mask._has_dot

    can_close_pending_ring = False
    if (
        st.expect_atom_after_bond
        and not (check_syntax and st.bond_started_branch)
        and st.prev_atom is not None
        and n_rings > 0
    ):
        can_close_pending_ring = any(mask._allows(_fmt_rnum(lbl), active) for lbl in st.open_rings)

    need_atom = int(
        st.next_atom_id == 0
        or (st.expect_atom_after_bond and not can_close_pending_ring)
        or st.expect_atom_after_dot
        or st.expect_atom_after_open_paren
    )
    min_floor = (
        n_branches
        + n_rings
        + int(st.next_atom_id == 0 or st.expect_atom_after_dot or st.expect_atom_after_open_paren)
    )

    extra_tokens = 0
    if n_rings > 0:
        per_open = Counter(info.atom_id for info in st.open_rings.values())
        max_same = max(per_open.values()) if check_simple else 1
        all_orders = [
            bond_min_order(info.bond_sym) if check_val else 1 for info in st.open_rings.values()
        ]
        if st.expect_atom_after_bond and can_close_pending_ring:
            best_extra = 999
            branch_set = set(st.branch_stack)
            live_atoms = branch_set | ({st.prev_atom} if st.prev_atom is not None else set())
            branch_adj_map: dict[int, set[int]] = {}
            if check_simple and branch_set:
                open_atoms = {info.atom_id for info in st.open_rings.values()}
                for u, v in st.existing_edges:
                    if u in open_atoms and v in branch_set:
                        branch_adj_map.setdefault(u, set()).add(v)
                    if v in open_atoms and u in branch_set:
                        branch_adj_map.setdefault(v, set()).add(u)
            seen_ring_keys: set[tuple[object, ...]] = set()
            for lbl, info in st.open_rings.items():
                tok = _fmt_rnum(lbl)
                if not mask._allows(tok, active):
                    continue
                if info.atom_id not in live_atoms and per_open[info.atom_id] == 1:
                    resolved = st.pending_bond if st.pending_bond is not None else info.bond_sym
                    r_key: tuple[object, ...] = (
                        "dead",
                        bond_min_order(info.bond_sym) if check_val else 1,
                        bond_min_order(resolved) if check_val else 1,
                        lbl in mask._ring_labels,
                        frozenset(branch_adj_map.get(info.atom_id, ()))
                        if (check_simple and n_branches > 0)
                        else frozenset(),
                    )
                else:
                    r_key = ("live", info.atom_id, info.bond_sym, lbl in mask._ring_labels)
                if r_key in seen_ring_keys:
                    continue
                probe = mask.clone()
                probe.layers = active
                if probe.step(tok):
                    seen_ring_keys.add(r_key)
                    best_extra = min(
                        best_extra,
                        _min_tokens_to_close_impl(
                            probe,
                            active,
                            allow_free_open=False,
                            allow_nonsyntax=allow_nonsyntax,
                            allow_pop=allow_pop,
                        )
                        - need_atom
                        - n_branches
                        - (n_rings - 1),
                    )
                    if need_atom + best_extra + n_branches + n_rings <= min_floor:
                        break
            if n_branches > 0 or not check_syntax:
                option_b = (1 - need_atom) + _branch_aware_extra(
                    st,
                    per_open,
                    all_orders,
                    need_mandatory=True,
                    v_max=v_max,
                    has_dot=has_dot,
                    check_simple=check_simple,
                    check_val=check_val,
                    check_syntax=check_syntax,
                )
            else:
                p_ord = bond_min_order(st.pending_bond) if check_val else 1
                option_b = max(
                    0,
                    max(
                        1,
                        _min_atoms_for_orders(
                            all_orders,
                            max_same,
                            first_cap=v_max - p_ord,
                            mid_cap=v_max - 2,
                            has_dot=has_dot,
                        ),
                    )
                    - need_atom,
                )
            extra_tokens = min(best_extra, option_b)
        elif n_branches > 0 or (
            not check_syntax
            and st.prev_atom is not None
            and (
                st.expect_atom_after_bond
                or st.expect_atom_after_open_paren
                or st.expect_atom_after_dot
            )
        ):
            extra_tokens = _branch_aware_extra(
                st,
                per_open,
                all_orders,
                need_mandatory=bool(need_atom),
                v_max=v_max,
                has_dot=has_dot,
                check_simple=check_simple,
                check_val=check_val,
                check_syntax=check_syntax,
            )
        elif st.prev_atom is None:
            extra_tokens = max(
                0,
                _min_atoms_for_orders(
                    all_orders,
                    max_same,
                    first_cap=v_max,
                    mid_cap=v_max - 2,
                    has_dot=has_dot,
                )
                - 1,
            )
        elif st.expect_atom_after_bond:
            p_ord = bond_min_order(st.pending_bond) if check_val else 1
            if check_val and v_max - p_ord < 0:
                extra_tokens = 999
            else:
                extra_tokens = max(
                    0,
                    _min_atoms_for_orders(
                        all_orders,
                        max_same,
                        first_cap=v_max - p_ord,
                        mid_cap=v_max - 2,
                        has_dot=has_dot,
                    )
                    - 1,
                )
        elif st.expect_atom_after_dot or st.expect_atom_after_open_paren or st.next_atom_id == 0:
            first_cap = v_max if (st.expect_atom_after_dot or st.next_atom_id == 0) else v_max - 1
            extra_tokens = max(
                0,
                _min_atoms_for_orders(
                    all_orders,
                    max_same,
                    first_cap=first_cap,
                    mid_cap=v_max - 2,
                    has_dot=has_dot,
                )
                - 1,
            )
        else:
            extra_tokens = _no_branch_prev_atom_extra(
                st,
                per_open,
                all_orders,
                v_max=v_max,
                has_dot=has_dot,
                check_simple=check_simple,
                check_val=check_val,
            )

    result = need_atom + extra_tokens + n_branches + n_rings
    p_ord = bond_min_order(st.pending_bond) if check_val else 1
    if (
        allow_free_open
        and st.expect_atom_after_bond
        and not (check_syntax and st.bond_started_branch)
        and st.prev_atom is not None
        and result > 2 + n_branches + n_rings
        and (not check_val or _rem_val(st, st.prev_atom) >= p_ord)
    ):
        free_labels = sorted(mask._ring_labels - set(st.open_rings))
        if free_labels:
            probe = mask.clone()
            probe.layers = active
            if probe.step(_fmt_rnum(free_labels[0])):
                result = min(
                    result,
                    1
                    + _min_tokens_to_close_impl(
                        probe,
                        active,
                        allow_free_open=False,
                        allow_nonsyntax=allow_nonsyntax,
                        allow_pop=allow_pop,
                    ),
                )

    if not check_syntax and allow_nonsyntax and result > min_floor:
        if (
            st.prev_atom is not None
            and (
                st.expect_atom_after_open_paren
                or (st.expect_atom_after_bond and st.pending_bond is not None)
            )
            and (not check_val or _rem_val(st, st.prev_atom) >= 1)
        ):
            probe = mask.clone()
            probe.layers = active
            probe._state.expect_atom_after_open_paren = False
            probe._state.expect_atom_after_bond = True
            probe._state.pending_bond = None
            result = min(
                result,
                1
                + _min_tokens_to_close_impl(
                    probe,
                    active,
                    allow_free_open=allow_free_open,
                    allow_nonsyntax=False,
                    allow_pop=False,
                ),
            )
        if (
            has_dot
            and st.prev_atom is not None
            and (st.expect_atom_after_bond or st.expect_atom_after_open_paren)
        ):
            probe = mask.clone()
            probe.layers = active
            probe._state.prev_atom = None
            probe._state.pending_bond = None
            probe._state.expect_atom_after_bond = False
            probe._state.expect_atom_after_open_paren = False
            probe._state.expect_atom_after_dot = True
            result = min(
                result,
                1
                + _min_tokens_to_close_impl(
                    probe,
                    active,
                    allow_free_open=False,
                    allow_nonsyntax=False,
                    allow_pop=False,
                ),
            )

    if (
        not check_syntax
        and allow_pop
        and result > min_floor
        and st.branch_stack
        and (
            st.expect_atom_after_bond or st.expect_atom_after_dot or st.expect_atom_after_open_paren
        )
    ):
        pop_probe = mask.clone()
        pop_probe.layers = active
        pops = 0
        first_pos: dict[int, int] = {}
        for idx, a in enumerate(st.branch_stack):
            first_pos.setdefault(a, idx)
        adj_map: dict[int, set[int]] = {}
        if check_simple and allow_free_open:
            for u, v in st.existing_edges:
                adj_map.setdefault(u, set()).add(v)
                adj_map.setdefault(v, set()).add(u)
        best_clear_len: dict[tuple[int, frozenset[int], frozenset[int]], int] = {}
        seen_anc: set[int] = {st.prev_atom} if st.prev_atom is not None else set()
        while pop_probe._state.branch_stack and result > min_floor:
            if not pop_probe.step(")"):
                break
            pops += 1
            anc = pop_probe._state.prev_atom
            if anc is not None and pop_probe._state.branch_stack:
                if anc in seen_anc:
                    continue
                rem_anc = max(0, _rem_val(st, anc)) if check_val else 0
                own_rings = (
                    frozenset(lbl for lbl, info in st.open_rings.items() if info.atom_id == anc)
                    if check_simple or check_val
                    else frozenset()
                )
                inelig = (
                    frozenset(
                        lbl
                        for lbl, info in st.open_rings.items()
                        if not _edge_eligible(st, info.atom_id, anc, True)
                    )
                    if check_simple
                    else frozenset()
                )
                sig = (rem_anc, own_rings, inelig)
                rem_len = len(pop_probe._state.branch_stack)
                if rem_len <= best_clear_len.get(sig, -1):
                    seen_anc.add(anc)
                    continue
                blockers = (
                    (adj_map.get(anc, set()) | {anc})
                    if (check_simple and allow_free_open)
                    else {anc}
                )
                clear_len = min((first_pos[b] for b in blockers if b in first_pos), default=rem_len)
                if clear_len > best_clear_len.get(sig, -1):
                    best_clear_len[sig] = clear_len
            if anc is not None:
                seen_anc.add(anc)
            cand = pops + _min_tokens_to_close_impl(
                pop_probe,
                active,
                allow_free_open=allow_free_open,
                allow_nonsyntax=True,
                allow_pop=False,
            )
            if cand < result:
                result = cand
    return result
