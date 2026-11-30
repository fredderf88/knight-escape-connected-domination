"""Asymptotic Bounds for Knights Escape Packing (Torus/Lattice Lower Bound & Local Discharging Upper Bound).

Author: Matthieu Paoli (Campaign V1)
Standalone, deterministic (seed=42) script producing:
  research/escape_packing/results/knights_asymptotic_results.json

Parts:
  3A. Constructive Lower Bound via Periodic Tori & Shifted Lattices:
      - Direct connected-wrapping CP-SAT model guaranteeing domination + non-zero winding cycle in Z^2.
      - Analytical baseline E = {(r,c): (r - 2c) mod 6 == 0} (c_N >= 5/6).
      - Sweep over cyclic shifted lattices (q=1, p=6..42), rectangular tori (4 <= p <= q <= 16),
        and 2D shifted lattices.
      - Explicit 50x50 and 100x100 board construction with minimal boundary-fringe repair,
        verified for both A375762 (border-exit) and A337722 (off-board exit).
  3B. Rigorous Upper Bound via Local Discharging LP & MILP (HiGHS + CP-SAT) on K x K windows (K=7, 9, 11, ...).
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
import json
import math
from pathlib import Path
import time
from typing import Any
import warnings

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

SEED = 42
NUM_WORKERS = 8
KNIGHT_DIRS: tuple[tuple[int, int], ...] = (
    (2, 1), (2, -1), (-2, 1), (-2, -1),
    (1, 2), (1, -2), (-1, 2), (-1, -2),
)

RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_PATH = RESULTS_DIR / "knights_asymptotic_results.json"


def reduce_lattice(r: int, c: int, p: int, q: int, s: int) -> tuple[int, int]:
    """Reduce (r, c) in Z^2 modulo lattice <(p, 0), (s, q)> into [0..p-1] x [0..q-1]."""
    m = c // q
    c_mod = c - m * q
    r_mod = (r - m * s) % p
    return r_mod, c_mod


def verify_periodic_motif(
    p: int,
    q: int,
    s: int,
    empty_cells: list[tuple[int, int]],
) -> tuple[bool, str, dict[str, Any]]:
    """Independently verify domination and non-zero-winding infinite component in Z^2."""
    eset = {(int(r), int(c)) for r, c in empty_cells}
    if not eset:
        return False, "Empty set is empty.", {}
    for r in range(p):
        for c in range(q):
            if (r, c) in eset:
                continue
            if not any(reduce_lattice(r + dr, c + dc, p, q, s) in eset for dr, dc in KNIGHT_DIRS):
                return False, f"Undominated cell {(r, c)} in fundamental domain.", {}

    visited: dict[tuple[int, int], tuple[int, int]] = {}
    winding_vectors: list[tuple[int, int]] = []
    components = 0
    for start in sorted(eset):
        if start in visited:
            continue
        components += 1
        visited[start] = start
        q_bfs = deque([(start, start[0], start[1])])
        comp_winds: set[tuple[int, int]] = set()
        while q_bfs:
            (r, c), lx, ly = q_bfs.popleft()
            for dr, dc in KNIGHT_DIRS:
                nlx, nly = lx + dr, ly + dc
                nb = reduce_lattice(nlx, nly, p, q, s)
                if nb not in eset:
                    continue
                if nb not in visited:
                    visited[nb] = (nlx, nly)
                    q_bfs.append((nb, nlx, nly))
                else:
                    ox, oy = visited[nb]
                    dx, dy = nlx - ox, nly - oy
                    if dx != 0 or dy != 0:
                        comp_winds.add((dx, dy))
        if not comp_winds:
            return False, f"Component starting at {start} has zero winding in Z^2 (finite island).", {}
        winding_vectors.extend(sorted(comp_winds))

    return True, "Valid dominating infinite-component periodic motif.", {
        "components": components,
        "sample_winding_vectors": [list(v) for v in winding_vectors[:6]],
    }


def solve_lattice_connected_wrapping(
    p: int,
    q: int,
    s: int,
    *,
    max_empty: int | None = None,
    time_limit_sec: float = 4.0,
) -> dict[str, Any]:
    """Find minimum-density dominating connected wrapping empty set on lattice <(p,0),(s,q)>."""
    t0 = time.perf_counter()
    cells = [(r, c) for r in range(p) for c in range(q)]
    n_cells = len(cells)

    model = cp_model.CpModel()
    e = {u: model.NewBoolVar(f"e_{u[0]}_{u[1]}") for u in cells}
    rank = {u: model.NewIntVar(0, n_cells - 1, f"rk_{u[0]}_{u[1]}") for u in cells}
    coord_bound = 2 * n_cells + 4
    lx = {u: model.NewIntVar(-coord_bound, coord_bound, f"lx_{u[0]}_{u[1]}") for u in cells}
    ly = {u: model.NewIntVar(-coord_bound, coord_bound, f"ly_{u[0]}_{u[1]}") for u in cells}

    # Vertex-transitivity: pin (0, 0) in empty set as spanning tree root
    root = (0, 0)
    model.Add(e[root] == 1)
    model.Add(rank[root] == 0)
    model.Add(lx[root] == 0)
    model.Add(ly[root] == 0)

    # Domination on every cell of fundamental domain
    for r, c in cells:
        dom = {(r, c)}
        for dr, dc in KNIGHT_DIRS:
            dom.add(reduce_lattice(r + dr, c + dc, p, q, s))
        model.Add(sum(e[w] for w in dom) >= 1)

    # Spanning tree rooted at (0, 0) with lifted Z^2 coordinates
    for u in cells:
        if u == root:
            continue
        ur, uc = u
        parents: list[cp_model.IntVar] = []
        for d_idx, (dr, dc) in enumerate(KNIGHT_DIRS):
            w = reduce_lattice(ur - dr, uc - dc, p, q, s)
            if w == u:
                continue
            par = model.NewBoolVar(f"par_{ur}_{uc}_{d_idx}")
            model.AddImplication(par, e[w])
            model.Add(rank[u] >= rank[w] + 1).OnlyEnforceIf(par)
            model.Add(lx[u] == lx[w] + dr).OnlyEnforceIf(par)
            model.Add(ly[u] == ly[w] + dc).OnlyEnforceIf(par)
            parents.append(par)
        model.Add(sum(parents) == e[u])

    # At least one non-zero winding cycle witness
    wraps: list[cp_model.IntVar] = []
    for u in cells:
        ur, uc = u
        for d_idx, (dr, dc) in enumerate(KNIGHT_DIRS):
            w = reduce_lattice(ur + dr, uc + dc, p, q, s)
            wr = model.NewBoolVar(f"wr_{ur}_{uc}_{d_idx}")
            model.AddImplication(wr, e[u])
            model.AddImplication(wr, e[w])
            dx_ne = model.NewBoolVar(f"dx_{ur}_{uc}_{d_idx}")
            dy_ne = model.NewBoolVar(f"dy_{ur}_{uc}_{d_idx}")
            model.Add(lx[u] + dr != lx[w]).OnlyEnforceIf(dx_ne)
            model.Add(ly[u] + dc != ly[w]).OnlyEnforceIf(dy_ne)
            model.AddBoolOr([dx_ne, dy_ne]).OnlyEnforceIf(wr)
            wraps.append(wr)
    model.Add(sum(wraps) >= 1)

    total_e = sum(e.values())
    if max_empty is not None:
        model.Add(total_e <= max_empty)
    model.Minimize(total_e)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = NUM_WORKERS
    solver.parameters.random_seed = SEED
    solver.parameters.max_time_in_seconds = float(time_limit_sec)
    status = solver.Solve(model)
    elapsed = time.perf_counter() - t0

    feasible = status in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    opt = status == cp_model.OPTIMAL
    empty_sol = [(r, c) for (r, c) in cells if feasible and solver.Value(e[(r, c)]) == 1]
    k_val = len(empty_sol) if feasible else None

    return {
        "p": p,
        "q": q,
        "s": s,
        "area": n_cells,
        "status": solver.StatusName(status),
        "optimal": opt,
        "feasible": feasible,
        "k_empty": k_val,
        "rho_empty": (k_val / n_cells) if k_val is not None else None,
        "c_lower": ((n_cells - k_val) / n_cells) if k_val is not None else None,
        "empty_cells": [list(u) for u in empty_sol],
        "elapsed_sec": round(elapsed, 4),
    }


def verify_finite_knight_board(
    n: int,
    knights: set[tuple[int, int]],
    *,
    border_is_exit: bool,
) -> tuple[bool, set[tuple[int, int]], set[tuple[int, int]]]:
    """Verify knight escape on n x n; return (ok, reachable_empty, trapped_knights)."""
    empty = {(r, c) for r in range(n) for c in range(n)} - knights
    if border_is_exit:
        reach = {p for p in empty if p[0] in (0, n - 1) or p[1] in (0, n - 1)}
    else:
        reach = {
            p
            for p in empty
            if any(not (0 <= p[0] + dr < n and 0 <= p[1] + dc < n) for dr, dc in KNIGHT_DIRS)
        }
    q = deque(reach)
    while q:
        r, c = q.popleft()
        for dr, dc in KNIGHT_DIRS:
            nb = (r + dr, c + dc)
            if nb in empty and nb not in reach:
                reach.add(nb)
                q.append(nb)

    trapped: set[tuple[int, int]] = set()
    for r, c in knights:
        is_exit = (
            (r in (0, n - 1) or c in (0, n - 1))
            if border_is_exit
            else any(not (0 <= r + dr < n and 0 <= c + dc < n) for dr, dc in KNIGHT_DIRS)
        )
        if not is_exit and not any((r + dr, c + dc) in reach for dr, dc in KNIGHT_DIRS):
            trapped.add((r, c))
    return (len(trapped) == 0), reach, trapped


def build_and_repair_finite_board(
    n: int,
    p: int,
    q: int,
    s: int,
    motif_empty: set[tuple[int, int]],
) -> dict[str, Any]:
    """Tile n x n with periodic motif and perform shortest-path boundary-fringe repair."""
    empty_tiled = {
        (r, c)
        for r in range(n)
        for c in range(n)
        if reduce_lattice(r, c, p, q, s) in motif_empty
    }
    knights = {(r, c) for r in range(n) for c in range(n)} - empty_tiled
    repaired_cells: list[tuple[int, int]] = []

    def dist_to_border(cell: tuple[int, int]) -> int:
        r, c = cell
        return min(r, n - 1 - r, c, n - 1 - c)

    # First repair for off-board exit (A337722, stricter near border corners), then border exit (A375762)
    for border_mode in (False, True):
        while True:
            ok, reach, trapped = verify_finite_knight_board(n, knights, border_is_exit=border_mode)
            if ok:
                break
            # Multi-source BFS from `reach` (or exit squares) through full board to find shortest opening path
            if border_mode:
                exit_squares = {(r, c) for r in range(n) for c in range(n) if r in (0, n - 1) or c in (0, n - 1)}
            else:
                exit_squares = {
                    (r, c)
                    for r in range(n)
                    for c in range(n)
                    if any(not (0 <= r + dr < n and 0 <= c + dc < n) for dr, dc in KNIGHT_DIRS)
                }
            # Targets are already-reachable empty cells OR exit squares
            seeds = list(reach | exit_squares)
            parent: dict[tuple[int, int], tuple[int, int] | None] = {cell: None for cell in seeds}
            # Cost = number of occupied squares opened along path (0-1 BFS)
            cost: dict[tuple[int, int], int] = {cell: (0 if cell in reach else 1) for cell in seeds}
            dq = deque(seeds)
            while dq:
                u = dq.popleft()
                ur, uc = u
                for dr, dc in KNIGHT_DIRS:
                    vr, vc = ur + dr, uc + dc
                    if not (0 <= vr < n and 0 <= vc < n):
                        continue
                    v = (vr, vc)
                    step_cost = 1 if v in knights else 0
                    new_c = cost[u] + step_cost
                    if v not in cost or new_c < cost[v]:
                        cost[v] = new_c
                        parent[v] = u
                        if step_cost == 0:
                            dq.appendleft(v)
                        else:
                            dq.append(v)

            # Pick trapped knight with smallest repair cost (tie-break closest to border)
            best_t = min(trapped, key=lambda t: (cost.get(t, 10**9), dist_to_border(t)))
            # Open the path from a neighbor of best_t back to reach/exit
            best_nb = min(
                (
                    (best_t[0] + dr, best_t[1] + dc)
                    for dr, dc in KNIGHT_DIRS
                    if 0 <= best_t[0] + dr < n and 0 <= best_t[1] + dc < n
                ),
                key=lambda nb: (cost.get(nb, 10**9), dist_to_border(nb)),
            )
            cur: tuple[int, int] | None = best_nb
            opened_any = False
            while cur is not None:
                if cur in knights:
                    knights.remove(cur)
                    repaired_cells.append(cur)
                    opened_any = True
                if cur in reach:
                    break
                cur = parent.get(cur)
            if not opened_any:
                raise RuntimeError(f"Fringe repair failed to make progress at n={n}, trapped={len(trapped)}")

    ok_edge, _, _ = verify_finite_knight_board(n, knights, border_is_exit=True)
    ok_off, _, _ = verify_finite_knight_board(n, knights, border_is_exit=False)
    if not (ok_edge and ok_off):
        raise RuntimeError(f"Finite {n}x{n} board failed post-repair verification!")

    max_fringe = max((dist_to_border(cell) for cell in repaired_cells), default=0)
    return {
        "n": n,
        "total_cells": n * n,
        "knights_count": len(knights),
        "empty_count": n * n - len(knights),
        "empirical_density": round(len(knights) / (n * n), 8),
        "repaired_cells_count": len(repaired_cells),
        "max_repair_border_distance": max_fringe,
        "verified_a375762_border_exit": ok_edge,
        "verified_a337722_offboard_exit": ok_off,
        "knights": sorted([list(p) for p in knights]),
    }


def solve_local_discharging(K: int, time_limit_sec: float = 120.0) -> dict[str, Any]:
    """Solve Local Discharging LP + MILP (HiGHS) + CP-SAT on a K x K window with core [2..K-3]^2."""
    cells = [(r, c) for r in range(K) for c in range(K)]
    cell_set = set(cells)
    core = [(r, c) for r in range(2, K - 2) for c in range(2, K - 2)]
    core_set = set(core)
    frame = [p for p in cells if p not in core_set]
    idx_of = {p: i for i, p in enumerate(cells)}
    N = len(cells)

    adj: dict[tuple[int, int], list[tuple[int, int]]] = {
        (r, c): [(r + dr, c + dc) for dr, dc in KNIGHT_DIRS if (r + dr, c + dc) in cell_set]
        for r, c in cells
    }
    arcs: list[tuple[tuple[int, int], tuple[int, int]]] = []
    arc_idx: dict[tuple[tuple[int, int], tuple[int, int]], int] = {}
    out_arcs: dict[tuple[int, int], list[int]] = {p: [] for p in cells}
    in_arcs: dict[tuple[int, int], list[int]] = {p: [] for p in cells}
    for u in cells:
        for v in adj[u]:
            a_id = len(arcs)
            arcs.append((u, v))
            arc_idx[(u, v)] = a_id
            out_arcs[u].append(a_id)
            in_arcs[v].append(a_id)

    A_num = len(arcs)
    core_arcs: list[tuple[tuple[int, int], tuple[int, int]]] = [
        (z, v) for z in core for v in adj[z]
    ]
    C_num = len(core)
    CA_num = len(core_arcs)

    # Variable layout:
    # x: [0..N-1], r: [N..2N-1], u: [2N..3N-1]
    # par: [3N..3N+A_num-1]
    # f: [3N+A_num..3N+2*A_num-1]
    # over_dom: [3N+2*A_num..3N+2*A_num+C_num-1]
    # cyc: [3N+2*A_num+C_num..3N+2*A_num+C_num+CA_num-1]
    off_x = 0
    off_r = N
    off_u = 2 * N
    off_par = 3 * N
    off_f = off_par + A_num
    off_over = off_f + A_num
    off_cyc = off_over + C_num
    n_vars = off_cyc + CA_num

    c_obj = np.zeros(n_vars, dtype=np.float64)
    for ci in range(C_num):
        c_obj[off_over + ci] = 1.0
    for z in core:
        c_obj[off_u + idx_of[z]] = 6.0
    for k_ca in range(CA_num):
        c_obj[off_cyc + k_ca] = 1.0

    integrality = np.zeros(n_vars, dtype=np.int32)
    integrality[: off_f] = 1

    m_big = float(N)
    lb_var = np.zeros(n_vars, dtype=np.float64)
    ub_var = np.ones(n_vars, dtype=np.float64)
    ub_var[off_f : off_over] = m_big
    ub_var[off_over :] = 16.0

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    con_lb: list[float] = []
    con_ub: list[float] = []

    def add_row(entries: list[tuple[int, float]], lo: float, hi: float) -> None:
        r_idx = len(con_lb)
        for col, val in entries:
            rows.append(r_idx)
            cols.append(col)
            vals.append(val)
        con_lb.append(lo)
        con_ub.append(hi)

    # 1) Partition: x[z] + r[z] + u[z] == 1
    for z in cells:
        zi = idx_of[z]
        add_row([(off_x + zi, 1.0), (off_r + zi, 1.0), (off_u + zi, 1.0)], 1.0, 1.0)

    # 2) Reachable cannot touch unreachable: r[z] + u[v] <= 1
    for (z, v) in arcs:
        add_row([(off_r + idx_of[z], 1.0), (off_u + idx_of[v], 1.0)], -np.inf, 1.0)

    # 3) Domination in core: x[z] <= sum_{v in adj[z]} r[v]
    for z in core:
        zi = idx_of[z]
        ent = [(off_x + zi, 1.0)] + [(off_r + idx_of[v], -1.0) for v in adj[z]]
        add_row(ent, -np.inf, 0.0)

    # 4) Parent rules
    for z in cells:
        zi = idx_of[z]
        ent = [(off_par + a_id, 1.0) for a_id in out_arcs[z]] + [(off_r + zi, -1.0)]
        if z in core_set:
            add_row(ent, 0.0, 0.0)
        else:
            add_row(ent, -np.inf, 0.0)

    for a_id, (z, v) in enumerate(arcs):
        add_row([(off_par + a_id, 1.0), (off_r + idx_of[v], -1.0)], -np.inf, 0.0)
        if (z, v) < (v, z):
            rev_id = arc_idx[(v, z)]
            add_row([(off_par + a_id, 1.0), (off_par + rev_id, 1.0)], -np.inf, 1.0)

    # 5) Flow acyclicity
    for a_id in range(A_num):
        add_row([(off_f + a_id, 1.0), (off_par + a_id, -m_big)], -np.inf, 0.0)

    for z in cells:
        zi = idx_of[z]
        flow_ent: list[tuple[int, float]] = []
        for a_id in out_arcs[z]:
            flow_ent.append((off_f + a_id, 1.0))
        for a_id in in_arcs[z]:
            flow_ent.append((off_f + a_id, -1.0))
        if z in core_set:
            flow_ent.append((off_r + zi, -1.0))
            add_row(flow_ent, 0.0, 0.0)
        else:
            # r[z] - M*(r[z] - sum_out par) <= out_f - in_f <= r[z]
            # Upper: out_f - in_f - r[z] <= 0
            add_row(flow_ent + [(off_r + zi, -1.0)], -np.inf, 0.0)
            # Lower: out_f - in_f + (M - 1)*r[z] - M*sum_out par >= 0
            low_ent = list(flow_ent) + [(off_r + zi, m_big - 1.0)]
            for a_id in out_arcs[z]:
                low_ent.append((off_par + a_id, -m_big))
            add_row(low_ent, 0.0, np.inf)

    # 6) Linearized waste in core
    for ci, z in enumerate(core):
        zi = idx_of[z]
        # over_dom[z] >= sum_{v in adj[z]} r[v] - 1 - 7*(r[z] + u[z])
        ent = [(off_over + ci, 1.0), (off_r + zi, 7.0), (off_u + zi, 7.0)]
        for v in adj[z]:
            ent.append((off_r + idx_of[v], -1.0))
        add_row(ent, -1.0, np.inf)

    for k_ca, (z, v) in enumerate(core_arcs):
        zi = idx_of[z]
        vi = idx_of[v]
        p_zv = arc_idx[(z, v)]
        p_vz = arc_idx[(v, z)]
        # cyc[z, v] >= r[z] + r[v] - 1 - par[z, v] - par[v, z]
        add_row(
            [
                (off_cyc + k_ca, 1.0),
                (off_r + zi, -1.0),
                (off_r + vi, -1.0),
                (off_par + p_zv, 1.0),
                (off_par + p_vz, 1.0),
            ],
            -1.0,
            np.inf,
        )

    A_mat = csc_matrix((vals, (rows, cols)), shape=(len(con_lb), n_vars))
    bounds_arr = list(zip(lb_var.tolist(), ub_var.tolist()))

    # 1) Exact LP relaxation
    t_lp = time.perf_counter()
    lp_res = linprog(
        c=c_obj,
        A_ub=None,
        b_ub=None,
        bounds=bounds_arr,
        method="highs",
        integrality=None,
    ) if False else None
    # linprog expects A_ub/A_eq; use milp with integrality=0 for LP or split A into eq/ub
    # Using scipy.optimize.milp with integrality=0 solves exact continuous LP via HiGHS!
    lp_start = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res_lp = milp(
            c=c_obj,
            integrality=np.zeros(n_vars, dtype=np.int32),
            bounds=Bounds(lb_var, ub_var),
            constraints=LinearConstraint(A_mat, np.array(con_lb), np.array(con_ub)),
            options={"presolve": True},
        )
    lp_elapsed = time.perf_counter() - lp_start
    lp_val = float(res_lp.fun) if res_lp.status == 0 and res_lp.fun is not None else None

    # 2) Exact Integer MILP via HiGHS
    milp_start = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res_milp = milp(
            c=c_obj,
            integrality=integrality,
            bounds=Bounds(lb_var, ub_var),
            constraints=LinearConstraint(A_mat, np.array(con_lb), np.array(con_ub)),
            options={
                "time_limit": float(time_limit_sec),
                "mip_rel_gap": 0.0,
                "mip_abs_gap": 0.0,
                "presolve": True,
                "random_seed": SEED,
            },
        )
    milp_elapsed = time.perf_counter() - milp_start
    milp_opt = bool(res_milp.status == 0)
    milp_ub = int(round(res_milp.fun)) if res_milp.x is not None and res_milp.fun is not None else None
    milp_lb = None
    if milp_opt and milp_ub is not None:
        milp_lb = milp_ub
    elif hasattr(res_milp, "mip_dual_bound") and res_milp.mip_dual_bound is not None and math.isfinite(res_milp.mip_dual_bound):
        milp_lb = int(math.ceil(float(res_milp.mip_dual_bound) - 1e-6))

    # 3) Independent CP-SAT check on same K x K local discharging formulation (rank acyclicity)
    cp_start = time.perf_counter()
    cp = cp_model.CpModel()
    x_v = {z: cp.NewBoolVar(f"x_{z[0]}_{z[1]}") for z in cells}
    r_v = {z: cp.NewBoolVar(f"r_{z[0]}_{z[1]}") for z in cells}
    u_v = {z: cp.NewBoolVar(f"u_{z[0]}_{z[1]}") for z in cells}
    rk_v = {z: cp.NewIntVar(0, N, f"rk_{z[0]}_{z[1]}") for z in cells}
    par_v = {(z, v): cp.NewBoolVar(f"p_{z[0]}_{z[1]}_{v[0]}_{v[1]}") for z, v in arcs}

    for z in cells:
        cp.Add(x_v[z] + r_v[z] + u_v[z] == 1)
    for z, v in arcs:
        cp.Add(r_v[z] + u_v[v] <= 1)
        cp.AddImplication(par_v[(z, v)], r_v[z])
        cp.AddImplication(par_v[(z, v)], r_v[v])
        cp.Add(rk_v[z] >= rk_v[v] + 1).OnlyEnforceIf(par_v[(z, v)])
        if (z, v) < (v, z):
            cp.Add(par_v[(z, v)] + par_v[(v, z)] <= 1)

    for z in cells:
        outs = [par_v[(z, v)] for v in adj[z]]
        if z in core_set:
            cp.Add(sum(outs) == r_v[z])
            cp.Add(sum(r_v[v] for v in adj[z]) >= x_v[z])
        else:
            cp.Add(sum(outs) <= r_v[z])

    over_v = {z: cp.NewIntVar(0, 8, f"ov_{z[0]}_{z[1]}") for z in core}
    cyc_v = {(z, v): cp.NewIntVar(0, 1, f"cy_{z[0]}_{z[1]}_{v[0]}_{v[1]}") for z, v in core_arcs}
    for z in core:
        cp.Add(over_v[z] >= sum(r_v[v] for v in adj[z]) - 1 - 7 * (r_v[z] + u_v[z]))
    for z, v in core_arcs:
        cp.Add(cyc_v[(z, v)] >= r_v[z] + r_v[v] - 1 - par_v[(z, v)] - par_v[(v, z)])

    obj_expr = sum(over_v.values()) + 6 * sum(u_v[z] for z in core) + sum(cyc_v.values())
    cp.Minimize(obj_expr)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = NUM_WORKERS
    solver.parameters.random_seed = SEED
    solver.parameters.max_time_in_seconds = float(time_limit_sec)
    cp_status = solver.Solve(cp)
    cp_elapsed = time.perf_counter() - cp_start
    cp_opt = cp_status == cp_model.OPTIMAL
    cp_feasible = cp_status in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    cp_ub = int(round(solver.ObjectiveValue())) if cp_feasible else None
    cp_lb = cp_ub if cp_opt else int(math.ceil(solver.BestObjectiveBound() - 1e-9))

    best_w_lb = max([v for v in (milp_lb, cp_lb) if v is not None], default=0)
    best_w_lb = max(0, best_w_lb)
    u_frac = Fraction(6, 7) - Fraction(best_w_lb, 7 * C_num)

    return {
        "K": K,
        "core_size": C_num,
        "core_side": K - 4,
        "lp_relaxation_bound": round(lp_val, 6) if lp_val is not None else None,
        "lp_elapsed_sec": round(lp_elapsed, 4),
        "highs_milp": {
            "status": "OPTIMAL" if milp_opt else ("TIME_LIMIT" if res_milp.status == 1 else f"STATUS_{res_milp.status}"),
            "optimal": milp_opt,
            "lb_dual": milp_lb,
            "ub_primal": milp_ub,
            "elapsed_sec": round(milp_elapsed, 4),
        },
        "cpsat": {
            "status": solver.StatusName(cp_status),
            "optimal": cp_opt,
            "lb_dual": cp_lb,
            "ub_primal": cp_ub,
            "elapsed_sec": round(cp_elapsed, 4),
        },
        "rigorous_w_lb": best_w_lb,
        "u_local_fraction": f"{u_frac.numerator}/{u_frac.denominator}",
        "u_local_decimal": float(u_frac),
        "improves_6_7": u_frac < Fraction(6, 7),
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()

    # --- PART 3A: Constructive Lower Bound ---
    print("=== PART 3A: Constructive Lower Bound via Periodic Tori & Shifted Lattices ===", flush=True)
    # 1. Analytical baseline
    baseline_empty = [(r, 0) for r in range(6) if r == 0]
    ok_base, msg_base, meta_base = verify_periodic_motif(6, 1, 2, baseline_empty)
    if not ok_base:
        raise RuntimeError(f"Analytical baseline failed: {msg_base}")
    best_cand: dict[str, Any] = {
        "family": "analytical_lattice",
        "p": 6, "q": 1, "s": 2, "area": 6, "k_empty": 1,
        "empty_cells": [[0, 0]],
        "rho_empty": 1 / 6,
        "c_lower": 5 / 6,
        "fraction_c_lower": "5/6",
        "verification": meta_base,
    }
    best_rho = Fraction(1, 6)
    print(f"  Baseline lattice (p=6, q=1, s=2): rho=1/6, c_N >= 5/6 = {5/6:.6f} | OK", flush=True)

    candidates_log: list[dict[str, Any]] = [best_cand]

    # 2. Cyclic shifted lattices: q=1, p=6..42, 1 <= s <= p//2
    print("  Scanning 1D cyclic shifted lattices (q=1, p=6..42)...", flush=True)
    for p in range(6, 43):
        max_k = int(best_rho * p)
        if max_k < 1:
            continue
        for s in range(1, p // 2 + 1):
            res = solve_lattice_connected_wrapping(p, 1, s, max_empty=max_k, time_limit_sec=2.0)
            if not res["feasible"]:
                continue
            k_val = int(res["k_empty"])
            rho = Fraction(k_val, p)
            if rho <= best_rho:
                ok_v, _, meta_v = verify_periodic_motif(p, 1, s, [tuple(u) for u in res["empty_cells"]])
                if ok_v:
                    c_frac = Fraction(p - k_val, p)
                    entry = {
                        "family": "cyclic_shifted_lattice",
                        "p": p, "q": 1, "s": s, "area": p, "k_empty": k_val,
                        "empty_cells": res["empty_cells"],
                        "rho_empty": float(rho),
                        "c_lower": float(c_frac),
                        "fraction_c_lower": f"{c_frac.numerator}/{c_frac.denominator}",
                        "status": res["status"],
                        "elapsed_sec": res["elapsed_sec"],
                        "verification": meta_v,
                    }
                    candidates_log.append(entry)
                    if rho < best_rho:
                        best_rho = rho
                        best_cand = entry
                        print(
                            f"    NEW BEST cyclic (p={p}, s={s}): k={k_val}/{p}, "
                            f"c_N >= {c_frac.numerator}/{c_frac.denominator} = {float(c_frac):.6f} ({res['status']})",
                            flush=True,
                        )

    # 3. Rectangular tori Z_p x Z_q (4 <= p <= q <= 16)
    rect_pairs: list[tuple[int, int]] = []
    for p in range(4, 17):
        for q in range(p, 17):
            if p * q <= 100 or (p == q and p in (10, 12, 14, 16)) or (p in (6, 7, 13, 14) or q in (13, 14)):
                rect_pairs.append((p, q))
    print(f"  Scanning {len(rect_pairs)} rectangular tori Z_p x Z_q (4 <= p <= q <= 16)...", flush=True)
    for p, q in rect_pairs:
        area = p * q
        max_k = int(best_rho * area)
        if max_k < 1:
            continue
        tlim = 6.0 if area <= 120 else 8.0
        res = solve_lattice_connected_wrapping(p, q, 0, max_empty=max_k, time_limit_sec=tlim)
        if not res["feasible"]:
            continue
        k_val = int(res["k_empty"])
        rho = Fraction(k_val, area)
        if rho <= best_rho:
            ok_v, _, meta_v = verify_periodic_motif(p, q, 0, [tuple(u) for u in res["empty_cells"]])
            if ok_v:
                c_frac = Fraction(area - k_val, area)
                entry = {
                    "family": "rectangular_torus",
                    "p": p, "q": q, "s": 0, "area": area, "k_empty": k_val,
                    "empty_cells": res["empty_cells"],
                    "rho_empty": float(rho),
                    "c_lower": float(c_frac),
                    "fraction_c_lower": f"{c_frac.numerator}/{c_frac.denominator}",
                    "status": res["status"],
                    "elapsed_sec": res["elapsed_sec"],
                    "verification": meta_v,
                }
                candidates_log.append(entry)
                if rho < best_rho:
                    best_rho = rho
                    best_cand = entry
                    print(
                        f"    NEW BEST torus Z_{p} x Z_{q}: k={k_val}/{area}, "
                        f"c_N >= {c_frac.numerator}/{c_frac.denominator} = {float(c_frac):.6f} ({res['status']})",
                        flush=True,
                    )

    # 4. 2D shifted lattices (p, q, s) with 3 <= p, q <= 10, pq <= 70
    print("  Scanning 2D shifted lattices (3 <= p, q <= 10, pq <= 70)...", flush=True)
    for p in range(3, 11):
        for q in range(3, 11):
            area = p * q
            if area > 70:
                continue
            max_k = int(best_rho * area)
            if max_k < 1:
                continue
            for s in range(1, p // 2 + 1):
                res = solve_lattice_connected_wrapping(p, q, s, max_empty=max_k, time_limit_sec=2.5)
                if not res["feasible"]:
                    continue
                k_val = int(res["k_empty"])
                rho = Fraction(k_val, area)
                if rho < best_rho:
                    ok_v, _, meta_v = verify_periodic_motif(p, q, s, [tuple(u) for u in res["empty_cells"]])
                    if ok_v:
                        best_rho = rho
                        c_frac = Fraction(area - k_val, area)
                        best_cand = {
                            "family": "2d_shifted_lattice",
                            "p": p, "q": q, "s": s, "area": area, "k_empty": k_val,
                            "empty_cells": res["empty_cells"],
                            "rho_empty": float(rho),
                            "c_lower": float(c_frac),
                            "fraction_c_lower": f"{c_frac.numerator}/{c_frac.denominator}",
                            "status": res["status"],
                            "elapsed_sec": res["elapsed_sec"],
                            "verification": meta_v,
                        }
                        candidates_log.append(best_cand)
                        print(
                            f"    NEW BEST 2D shifted (p={p}, q={q}, s={s}): k={k_val}/{area}, "
                            f"c_N >= {c_frac.numerator}/{c_frac.denominator} = {float(c_frac):.6f}",
                            flush=True,
                        )

    champ_p, champ_q, champ_s = best_cand["p"], best_cand["q"], best_cand["s"]
    champ_empty = {tuple(u) for u in best_cand["empty_cells"]}
    print(
        f"\n  CHAMPION PERIODIC MOTIF: {best_cand['family']} (p={champ_p}, q={champ_q}, s={champ_s}), "
        f"k={best_cand['k_empty']}/{best_cand['area']}, c_N >= {best_cand['fraction_c_lower']} = {best_cand['c_lower']:.8f}",
        flush=True,
    )

    # Explicit 50x50 and 100x100 finite-board constructions
    board_50 = build_and_repair_finite_board(50, champ_p, champ_q, champ_s, champ_empty)
    print(
        f"  50x50 finite board: knights={board_50['knights_count']}/2500 ({board_50['empirical_density']:.6f}), "
        f"repaired={board_50['repaired_cells_count']}, max_fringe={board_50['max_repair_border_distance']}",
        flush=True,
    )
    board_100 = build_and_repair_finite_board(100, champ_p, champ_q, champ_s, champ_empty)
    print(
        f"  100x100 finite board: knights={board_100['knights_count']}/10000 ({board_100['empirical_density']:.6f}), "
        f"repaired={board_100['repaired_cells_count']}, max_fringe={board_100['max_repair_border_distance']}",
        flush=True,
    )

    # --- PART 3B: Local Discharging LP & MILP Upper Bound ---
    print("\n=== PART 3B: Local Discharging LP & MILP Upper Bound (K = 7, 9, 11) ===", flush=True)
    discharging_rows: list[dict[str, Any]] = []
    best_u_frac = Fraction(6, 7)
    for K in (7, 9, 11):
        d_res = solve_local_discharging(K, time_limit_sec=120.0)
        discharging_rows.append(d_res)
        u_f = Fraction(d_res["u_local_fraction"])
        if u_f < best_u_frac:
            best_u_frac = u_f
        print(
            f"  K={K:2d} (core {K-4}x{K-4}={d_res['core_size']:2d}) | LP={d_res['lp_relaxation_bound']} | "
            f"HiGHS={d_res['highs_milp']['lb_dual']}..{d_res['highs_milp']['ub_primal']} ({d_res['highs_milp']['status']}, {d_res['highs_milp']['elapsed_sec']}s) | "
            f"CP-SAT={d_res['cpsat']['lb_dual']}..{d_res['cpsat']['ub_primal']} ({d_res['cpsat']['status']}, {d_res['cpsat']['elapsed_sec']}s) | "
            f"w_lb={d_res['rigorous_w_lb']} -> c_N <= {d_res['u_local_fraction']} = {d_res['u_local_decimal']:.8f}",
            flush=True,
        )

    # If K=11 still gave w_lb == 0, test K=13 to try breaking below 6/7
    if best_u_frac == Fraction(6, 7):
        print("  Testing K=13 (core 9x9=81) to probe w*_13 > 0...", flush=True)
        d_13 = solve_local_discharging(13, time_limit_sec=120.0)
        discharging_rows.append(d_13)
        u_f = Fraction(d_13["u_local_fraction"])
        if u_f < best_u_frac:
            best_u_frac = u_f
        print(
            f"  K=13 (core 9x9=81) | LP={d_13['lp_relaxation_bound']} | "
            f"HiGHS={d_13['highs_milp']['lb_dual']}..{d_13['highs_milp']['ub_primal']} ({d_13['highs_milp']['status']}) | "
            f"CP-SAT={d_13['cpsat']['lb_dual']}..{d_13['cpsat']['ub_primal']} ({d_13['cpsat']['status']}) | "
            f"w_lb={d_13['rigorous_w_lb']} -> c_N <= {d_13['u_local_fraction']} = {d_13['u_local_decimal']:.8f}",
            flush=True,
        )

    l_frac = Fraction(best_cand["fraction_c_lower"])
    payload = {
        "problem": "Knights Escape Packing Asymptotic Bounds c_N = lim a(n)/n^2",
        "author": "Matthieu Paoli",
        "seed": SEED,
        "naive_tree_upper_bound": {"fraction": "6/7", "decimal": 6 / 7},
        "lower_bound_champion": best_cand,
        "lower_bound_candidates_count": len(candidates_log),
        "lower_bound_notable_candidates": candidates_log[-10:],
        "finite_board_50": board_50,
        "finite_board_100": board_100,
        "local_discharging_windows": discharging_rows,
        "summary_interval": {
            "L_torus_fraction": f"{l_frac.numerator}/{l_frac.denominator}",
            "L_torus_decimal": float(l_frac),
            "U_local_fraction": f"{best_u_frac.numerator}/{best_u_frac.denominator}",
            "U_local_decimal": float(best_u_frac),
            "improves_6_7": best_u_frac < Fraction(6, 7),
            "elapsed_total_sec": round(time.perf_counter() - t_all, 3),
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(
        f"\nFINAL KNIGHTS ASYMPTOTIC INTERVAL: "
        f"[{l_frac.numerator}/{l_frac.denominator} ({float(l_frac):.6f}), "
        f"{best_u_frac.numerator}/{best_u_frac.denominator} ({float(best_u_frac):.6f})]",
        flush=True,
    )
    print(f"Saved results to {OUT_PATH}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
