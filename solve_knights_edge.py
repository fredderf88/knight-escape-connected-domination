"""Exact Laboratory for Knights to Border Escape Packing (OEIS A375762).

Author: Matthieu Paoli (Campaign V1)
Standalone, deterministic (seed=42) script producing:
  research/escape_packing/results/knights_edge_a375762_results.json

Rules (A375762, Walter Robinson 2024):
  Every knight on an n x n board must reach a border square (r in {0, n-1} or c in {0, n-1})
  by knight moves through empty squares (a knight already on the border takes 0 moves).

Parts:
  1. n = 1..10: Double independent exact certification without symmetry breaking:
     - OR-Tools CP-SAT (8 workers)
     - HiGHS MILP (aggregated single-commodity flow, zero optimality gap)
     Asserts exact match with published A375762 terms [1, 4, 8, 14, 20, 30, 41, 55] for n=1..8.
  2. n = 11..14: Exact CP-SAT with D_4 symmetry breaking (180s timeout per n, warm-started).
"""

from __future__ import annotations

from collections import deque
import json
import math
from pathlib import Path
import time
from typing import Any
import warnings

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

SEED = 42
NUM_WORKERS = 8
KNIGHT_DIRS: tuple[tuple[int, int], ...] = (
    (2, 1), (2, -1), (-2, 1), (-2, -1),
    (1, 2), (1, -2), (-1, 2), (-1, -2),
)
A375762_PUBLISHED_1_8 = [1, 4, 8, 14, 20, 30, 41, 55]

RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_PATH = RESULTS_DIR / "knights_edge_a375762_results.json"


def board_to_ascii(n: int, witness: list[list[int]], ch: str = "N") -> list[str]:
    """Render witness coordinates as an n-line ASCII grid."""
    pts = {(int(r), int(c)) for r, c in witness}
    return ["".join(ch if (r, c) in pts else "." for c in range(n)) for r in range(n)]


def verify_knight_edge_escape(n: int, witness: list[list[int]]) -> bool:
    """Verify every knight on n x n has a path of knight moves over empty squares to the border."""
    knights = {(int(r), int(c)) for r, c in witness}
    if len(knights) != len(witness) or any(not (0 <= r < n and 0 <= c < n) for r, c in knights):
        return False
    empty = {(r, c) for r in range(n) for c in range(n)} - knights
    reach = {p for p in empty if p[0] in (0, n - 1) or p[1] in (0, n - 1)}
    q = deque(reach)
    while q:
        r, c = q.popleft()
        for dr, dc in KNIGHT_DIRS:
            nb = (r + dr, c + dc)
            if nb in empty and nb not in reach:
                reach.add(nb)
                q.append(nb)
    for r, c in knights:
        if r not in (0, n - 1) and c not in (0, n - 1):
            if not any((r + dr, c + dc) in reach for dr, dc in KNIGHT_DIRS):
                return False
    return True


def _build_knight_edge_geometry(
    n: int,
) -> tuple[list[tuple[int, int]], dict[tuple[int, int], list[tuple[int, int]]], set[tuple[int, int]]]:
    cells = [(r, c) for r in range(n) for c in range(n)]
    cell_set = set(cells)
    adj: dict[tuple[int, int], list[tuple[int, int]]] = {}
    border: set[tuple[int, int]] = set()
    for r, c in cells:
        adj[(r, c)] = [(r + dr, c + dc) for dr, dc in KNIGHT_DIRS if (r + dr, c + dc) in cell_set]
        if r in (0, n - 1) or c in (0, n - 1):
            border.add((r, c))
    return cells, adj, border


def solve_knight_edge_cpsat(
    n: int,
    *,
    symmetry_break: bool = False,
    time_limit_sec: float = 180.0,
    hint_witness: list[list[int]] | None = None,
) -> dict[str, Any]:
    """Exact CP-SAT solver for A375762 (knights to border)."""
    t0 = time.perf_counter()
    cells, adj, border = _build_knight_edge_geometry(n)
    interior = [p for p in cells if p not in border]
    max_rank = max(1, len(interior))

    model = cp_model.CpModel()
    x = {p: model.NewBoolVar(f"x_{p[0]}_{p[1]}") for p in cells}
    reach = {p: model.NewBoolVar(f"r_{p[0]}_{p[1]}") for p in cells}
    rank = {p: model.NewIntVar(0, max_rank, f"d_{p[0]}_{p[1]}") for p in cells}

    if symmetry_break and n >= 2:
        sx = sum((2 * r - (n - 1)) * x[(r, c)] for r, c in cells)
        sy = sum((2 * c - (n - 1)) * x[(r, c)] for r, c in cells)
        model.Add(sx >= sy)
        model.Add(sy >= 0)

    for p in cells:
        if p in border:
            model.Add(reach[p] == 1 - x[p])
            model.Add(rank[p] == 0)
        else:
            model.Add(reach[p] + x[p] <= 1)
            parents: list[cp_model.IntVar] = []
            for q in adj[p]:
                par = model.NewBoolVar(f"par_{p[0]}_{p[1]}_{q[0]}_{q[1]}")
                model.AddImplication(par, reach[q])
                model.Add(rank[p] >= rank[q] + 1).OnlyEnforceIf(par)
                parents.append(par)
            model.Add(sum(parents) == reach[p])
            model.Add(sum(reach[q] for q in adj[p]) >= x[p])

    if hint_witness:
        hset = {(int(r), int(c)) for r, c in hint_witness}
        for p in cells:
            model.AddHint(x[p], 1 if p in hset else 0)

    model.Maximize(sum(x.values()))

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = NUM_WORKERS
    solver.parameters.random_seed = SEED
    solver.parameters.max_time_in_seconds = float(time_limit_sec)
    status = solver.Solve(model)
    elapsed = time.perf_counter() - t0

    opt = status == cp_model.OPTIMAL
    feasible = status in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    witness = [[r, c] for r, c in cells if feasible and solver.Value(x[(r, c)]) == 1]
    val = len(witness) if opt else None
    lb = len(witness) if feasible else None
    ub = val if opt else int(math.floor(solver.BestObjectiveBound() + 1e-9))

    if feasible and not verify_knight_edge_escape(n, witness):
        raise RuntimeError(f"CP-SAT knight-edge witness failed verification for n={n}")

    return {
        "n": n,
        "status": solver.StatusName(status),
        "optimal": opt,
        "value": val,
        "lb": lb,
        "ub": ub,
        "witness": witness,
        "elapsed_sec": round(elapsed, 4),
    }


def solve_knight_edge_highs_milp(n: int, time_limit_sec: float = 240.0) -> dict[str, Any]:
    """Independent HiGHS MILP solver (aggregated node-capacity flow, zero symmetry breaking)."""
    t0 = time.perf_counter()
    cells, adj, border = _build_knight_edge_geometry(n)
    interior = [p for p in cells if p not in border]
    idx_of = {p: i for i, p in enumerate(cells)}
    k = len(cells)
    m_big = float(max(1, len(interior)))

    arcs: list[tuple[tuple[int, int], tuple[int, int]]] = []
    out_arcs: dict[tuple[int, int], list[int]] = {p: [] for p in cells}
    in_arcs: dict[tuple[int, int], list[int]] = {p: [] for p in cells}
    for u in interior:
        for w in adj[u]:
            a_idx = len(arcs)
            arcs.append((u, w))
            out_arcs[u].append(a_idx)
            in_arcs[w].append(a_idx)

    num_arcs = len(arcs)
    n_vars = 2 * k + num_arcs
    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[:k] = -1.0

    integrality = np.zeros(n_vars, dtype=np.int32)
    integrality[k : 2 * k] = 1

    lb_var = np.zeros(n_vars, dtype=np.float64)
    ub_var = np.ones(n_vars, dtype=np.float64)
    ub_var[2 * k :] = m_big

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

    for v in cells:
        vi = idx_of[v]
        if v in border:
            add_row([(vi, 1.0), (k + vi, 1.0)], 1.0, 1.0)
        else:
            add_row([(vi, 1.0), (k + vi, 1.0)], -np.inf, 1.0)

    for v in interior:
        vi = idx_of[v]
        flow_entries: list[tuple[int, float]] = [(k + vi, -1.0)]
        for a_idx in out_arcs[v]:
            flow_entries.append((2 * k + a_idx, 1.0))
        for a_idx in in_arcs[v]:
            flow_entries.append((2 * k + a_idx, -1.0))
        add_row(flow_entries, 0.0, 0.0)

        out_cap: list[tuple[int, float]] = [(k + vi, -m_big)]
        for a_idx in out_arcs[v]:
            out_cap.append((2 * k + a_idx, 1.0))
        add_row(out_cap, -np.inf, 0.0)

        esc_entries: list[tuple[int, float]] = [(vi, 1.0), (k + vi, 1.0)]
        for u in adj[v]:
            esc_entries.append((k + idx_of[u], -1.0))
        add_row(esc_entries, -np.inf, 0.0)

    for w in cells:
        if not in_arcs[w]:
            continue
        cap = m_big if w in border else max(0.0, m_big - 1.0)
        in_cap: list[tuple[int, float]] = [(k + idx_of[w], -cap)]
        for a_idx in in_arcs[w]:
            in_cap.append((2 * k + a_idx, 1.0))
        add_row(in_cap, -np.inf, 0.0)

    A = csc_matrix((vals, (rows, cols)), shape=(len(con_lb), n_vars))
    constraints = LinearConstraint(A, np.array(con_lb), np.array(con_ub))
    bounds = Bounds(lb_var, ub_var)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = milp(
            c=c_obj,
            integrality=integrality,
            bounds=bounds,
            constraints=constraints,
            options={
                "time_limit": float(time_limit_sec),
                "mip_rel_gap": 0.0,
                "mip_abs_gap": 0.0,
                "presolve": True,
                "parallel": "on",
                "threads": NUM_WORKERS,
                "random_seed": SEED,
            },
        )
    elapsed = time.perf_counter() - t0
    opt = bool(res.status == 0)
    witness: list[list[int]] = []
    lb_val: int | None = None
    if res.x is not None:
        x_sol = res.x[:k]
        witness = [[r, c] for idx_c, (r, c) in enumerate(cells) if x_sol[idx_c] > 0.5]
        lb_val = len(witness)
        if not verify_knight_edge_escape(n, witness):
            raise RuntimeError(f"HiGHS knight-edge witness failed verification for n={n}")

    ub_val: int | None = None
    if opt and lb_val is not None:
        ub_val = lb_val
    elif hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None and math.isfinite(res.mip_dual_bound):
        ub_val = int(math.floor(-float(res.mip_dual_bound) + 1e-6))

    status_str = "OPTIMAL" if opt else ("TIME_LIMIT" if res.status == 1 else f"STATUS_{res.status}")
    return {
        "n": n,
        "status": status_str,
        "optimal": opt,
        "value": lb_val if opt else None,
        "lb": lb_val,
        "ub": ub_val,
        "witness": witness,
        "elapsed_sec": round(elapsed, 4),
    }


def lift_knight_witness(prev_n: int, prev_witness: list[list[int]]) -> list[list[int]]:
    """Lift a valid (n-1)x(n-1) knight-edge witness into n x n via greedy border completion."""
    n = prev_n + 1
    cand_set = {(int(r), int(c)) for r, c in prev_witness}
    new_border = [(r, n - 1) for r in range(n)] + [(n - 1, c) for c in range(n - 1)]
    # Start with new border empty so old border cells can exit, then greedily pack new border
    for cell in new_border:
        trial = sorted([list(p) for p in (cand_set | {cell})])
        if verify_knight_edge_escape(n, trial):
            cand_set.add(cell)
    cand = sorted([list(p) for p in cand_set])
    return cand if verify_knight_edge_escape(n, cand) else prev_witness


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    prev_witness: list[list[int]] = []

    print("=== A375762 Part 1: Double Certification (CP-SAT + HiGHS MILP, no symmetry), n=1..10 ===", flush=True)
    for n in range(1, 11):
        cp_res = solve_knight_edge_cpsat(n, symmetry_break=False, time_limit_sec=180.0)
        hg_res = solve_knight_edge_highs_milp(n, time_limit_sec=240.0)
        if not (cp_res["optimal"] and hg_res["optimal"] and cp_res["value"] == hg_res["value"]):
            raise RuntimeError(
                f"Double certification failed at n={n}: CP-SAT={cp_res['value']} ({cp_res['status']}), "
                f"HiGHS={hg_res['value']} ({hg_res['status']})"
            )
        val = int(cp_res["value"])
        if n <= 8 and val != A375762_PUBLISHED_1_8[n - 1]:
            raise RuntimeError(f"Mismatch with A375762 at n={n}: got {val}, expected {A375762_PUBLISHED_1_8[n - 1]}")
        prev_witness = cp_res["witness"]
        rows.append({
            "n": n,
            "value": val,
            "lb": val,
            "ub": val,
            "status": "OPTIMAL",
            "symmetry_breaking": False,
            "oeis_published": A375762_PUBLISHED_1_8[n - 1] if n <= 8 else None,
            "cpsat": {"value": cp_res["value"], "status": cp_res["status"], "elapsed_sec": cp_res["elapsed_sec"]},
            "highs": {"value": hg_res["value"], "status": hg_res["status"], "elapsed_sec": hg_res["elapsed_sec"]},
            "witness": cp_res["witness"],
            "ascii_grid": board_to_ascii(n, cp_res["witness"], "N"),
        })
        print(
            f"  n={n:2d} | a(n)={val:3d} | CP-SAT={cp_res['elapsed_sec']:6.3f}s | "
            f"HiGHS={hg_res['elapsed_sec']:6.3f}s | OK",
            flush=True,
        )

    print("\n=== A375762 Part 2: Extended Exact Search (CP-SAT with D4 symmetry breaking), n=11..14 ===", flush=True)
    for n in range(11, 15):
        hint = lift_knight_witness(n - 1, prev_witness) if prev_witness else None
        cp_res = solve_knight_edge_cpsat(
            n,
            symmetry_break=True,
            time_limit_sec=180.0,
            hint_witness=hint,
        )
        best_w = cp_res["witness"]
        if best_w:
            prev_witness = best_w
        rows.append({
            "n": n,
            "value": cp_res["value"],
            "lb": cp_res["lb"],
            "ub": cp_res["ub"],
            "status": cp_res["status"],
            "symmetry_breaking": True,
            "oeis_published": None,
            "cpsat": {"value": cp_res["value"], "lb": cp_res["lb"], "ub": cp_res["ub"], "status": cp_res["status"], "elapsed_sec": cp_res["elapsed_sec"]},
            "highs": None,
            "witness": best_w,
            "ascii_grid": board_to_ascii(n, best_w, "N") if best_w else [],
        })
        print(
            f"  n={n:2d} | status={cp_res['status']:10s} | val={cp_res['value']} [{cp_res['lb']}, {cp_res['ub']}] | "
            f"{cp_res['elapsed_sec']:7.3f}s",
            flush=True,
        )

    payload = {
        "problem": "OEIS A375762 Knights to Border Escape Packing",
        "author": "Matthieu Paoli",
        "seed": SEED,
        "published_1_8": A375762_PUBLISHED_1_8,
        "results": rows,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved A375762 results to {OUT_PATH}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
