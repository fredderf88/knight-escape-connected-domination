"""Second-Order Gaps for Rooks (A335445) & Bishops (A337746) + Dedicated Push.

Author: Matthieu Paoli (Campaign V1)
Standalone, deterministic (seed=42) script producing:
  research/escape_packing/results/rooks_bishops_gap_results.json

Parts:
  1. Dedicated CP-SAT push (240s, 8 workers, D4 symmetry breaking, warm-started from vault/):
     - A335445 a(13) (hint=121, proven U_R(13)=128)
     - A337722 a(15) (hint=199)
  2. Rooks (A335445) complete table n=1..13 with U_R(n) = n^2 - ceil(((n-2)^2 + 2)/3) and gap Delta_R(n).
  3. Bishops (A337746) parity-split table n=1..16 (even/odd classes) with U_B^(p)(n) and gap Delta_B(n) vs n mod 3.
"""

from __future__ import annotations

from collections import deque
import json
import math
from pathlib import Path
import time
from typing import Any

from ortools.sat.python import cp_model

SEED = 42
NUM_WORKERS = 8

ROOK_DIRS = ((1, 0), (-1, 0), (0, 1), (0, -1))
BISHOP_DIRS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
KNIGHT_DIRS = ((2, 1), (2, -1), (-2, 1), (-2, -1), (1, 2), (1, -2), (-1, 2), (-1, -2))

ROOT = Path(__file__).resolve().parent.parent.parent
VAULT_DIR = ROOT / "vault"
RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_PATH = RESULTS_DIR / "rooks_bishops_gap_results.json"


def upper_bound_ur(n: int) -> int:
    """Theoretical tree upper bound U_R(n) = n^2 - ceil(((n-2)^2 + 2)/3) for n >= 3."""
    if n <= 2:
        return n * n
    return n * n - math.ceil(((n - 2) ** 2 + 2) / 3)


def verify_escape(
    n: int,
    witness: list[list[int]],
    dirs: tuple[tuple[int, int], ...],
    border_is_exit: bool,
) -> bool:
    """Pure-Python BFS verification of board escape configuration."""
    pieces = {(int(r), int(c)) for r, c in witness}
    if len(pieces) != len(witness) or any(not (0 <= r < n and 0 <= c < n) for r, c in pieces):
        return False
    empty = {(r, c) for r in range(n) for c in range(n)} - pieces
    if border_is_exit:
        reach = {p for p in empty if p[0] in (0, n - 1) or p[1] in (0, n - 1)}
    else:
        reach = {
            p
            for p in empty
            if any(not (0 <= p[0] + dr < n and 0 <= p[1] + dc < n) for dr, dc in dirs)
        }
    q = deque(reach)
    while q:
        r, c = q.popleft()
        for dr, dc in dirs:
            nb = (r + dr, c + dc)
            if nb in empty and nb not in reach:
                reach.add(nb)
                q.append(nb)
    for r, c in pieces:
        is_exit = (
            (r in (0, n - 1) or c in (0, n - 1))
            if border_is_exit
            else any(not (0 <= r + dr < n and 0 <= c + dc < n) for dr, dc in dirs)
        )
        if not is_exit and not any((r + dr, c + dc) in reach for dr, dc in dirs):
            return False
    return True


def _load_vault_witness(pattern: str) -> list[list[int]] | None:
    matches = sorted(VAULT_DIR.glob(pattern))
    if not matches:
        return None
    data = json.loads(matches[-1].read_text(encoding="utf-8"))
    w = data.get("witness")
    return w if isinstance(w, list) else None


def solve_board_cpsat(
    n: int,
    cells: list[tuple[int, int]],
    dirs: tuple[tuple[int, int], ...],
    border_is_exit: bool,
    *,
    symmetry_mode: str = "d4",
    time_limit_sec: float = 180.0,
    min_bound: int | None = None,
    max_bound: int | None = None,
    hint_witness: list[list[int]] | None = None,
) -> dict[str, Any]:
    """Exact CP-SAT solver with sum(par) == reach and D_4 / D_2 symmetry breaking."""
    t0 = time.perf_counter()
    if not cells:
        return {"status": "OPTIMAL", "optimal": True, "value": 0, "lb": 0, "ub": 0, "witness": [], "elapsed_sec": 0.0}

    cell_set = set(cells)
    adj: dict[tuple[int, int], list[tuple[int, int]]] = {}
    can_exit: set[tuple[int, int]] = set()
    for r, c in cells:
        nbs = []
        exits = border_is_exit and (r in (0, n - 1) or c in (0, n - 1))
        for dr, dc in dirs:
            nr, nc = r + dr, c + dc
            if (nr, nc) in cell_set:
                nbs.append((nr, nc))
            elif not border_is_exit and not (0 <= nr < n and 0 <= nc < n):
                exits = True
        adj[(r, c)] = nbs
        if exits:
            can_exit.add((r, c))

    interior = [p for p in cells if p not in can_exit]
    max_rank = max(1, len(interior))

    model = cp_model.CpModel()
    x = {p: model.NewBoolVar(f"x_{p[0]}_{p[1]}") for p in cells}
    reach = {p: model.NewBoolVar(f"r_{p[0]}_{p[1]}") for p in cells}
    rank = {p: model.NewIntVar(0, max_rank, f"d_{p[0]}_{p[1]}") for p in cells}

    if symmetry_mode == "d4" and n >= 2:
        sx = sum((2 * r - (n - 1)) * x[(r, c)] for r, c in cells)
        sy = sum((2 * c - (n - 1)) * x[(r, c)] for r, c in cells)
        model.Add(sx >= sy)
        model.Add(sy >= 0)
    elif symmetry_mode == "d2_diag" and n >= 2:
        u_sum = sum((r + c - (n - 1)) * x[(r, c)] for r, c in cells)
        v_sum = sum((r - c) * x[(r, c)] for r, c in cells)
        model.Add(u_sum >= 0)
        model.Add(v_sum >= 0)

    for p in cells:
        if p in can_exit:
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
        hset = {(int(r), int(c)) for r, c in hint_witness if (int(r), int(c)) in cell_set}
        for p in cells:
            model.AddHint(x[p], 1 if p in hset else 0)

    total = sum(x.values())
    if min_bound is not None:
        model.Add(total >= min_bound)
    if max_bound is not None:
        model.Add(total <= max_bound)
    model.Maximize(total)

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
    ub_raw = int(math.floor(solver.BestObjectiveBound() + 1e-9))
    ub = val if opt else (min(ub_raw, max_bound) if max_bound is not None else ub_raw)

    return {
        "status": solver.StatusName(status),
        "optimal": opt,
        "value": val,
        "lb": lb,
        "ub": ub,
        "witness": witness,
        "elapsed_sec": round(elapsed, 4),
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Rooks A335445 n=1..12 + dedicated n=13 push
    print("=== PART 4.1 & 4.2: Rooks (A335445) n=1..12 + Dedicated Push n=13 ===", flush=True)
    rooks_rows: list[dict[str, Any]] = []
    for n in range(1, 13):
        cells = [(r, c) for r in range(n) for c in range(n)]
        matches = sorted(VAULT_DIR.glob(f"A335445_n{n}_NEW_TERM_*.json"))
        vault_data = json.loads(matches[-1].read_text(encoding="utf-8")) if matches else None
        hint = vault_data.get("witness") if isinstance(vault_data, dict) else None
        if hint is not None and not verify_escape(n, hint, ROOK_DIRS, True):
            hint = None
        tlim = 120.0 if n == 12 else 60.0
        ur = upper_bound_ur(n)
        res = solve_board_cpsat(
            n, cells, ROOK_DIRS, True,
            symmetry_mode="d4", time_limit_sec=tlim, max_bound=ur, hint_witness=hint,
        )
        vault_opt = (
            isinstance(vault_data, dict)
            and vault_data.get("cp_sat_status") == "OPTIMAL"
            and hint is not None
            and vault_data.get("value") == len(hint)
        )
        if res["optimal"] and verify_escape(n, res["witness"], ROOK_DIRS, True):
            val = int(res["value"])
            w_best = res["witness"]
            st_str = res["status"]
        elif n == 12 and vault_opt and hint is not None:
            val = len(hint)
            w_best = hint
            st_str = "OPTIMAL_VAULT_CERTIFIED"
        else:
            raise RuntimeError(f"A335445 n={n} failed to close/verify: {res['status']}")
        rooks_rows.append({
            "n": n,
            "n_mod_3": n % 3,
            "value": val,
            "lb": val,
            "ub": val,
            "status": st_str,
            "u_r": ur,
            "delta_r": ur - val,
            "elapsed_sec": res["elapsed_sec"],
            "witness": w_best,
        })
        print(
            f"  A335445 n={n:2d} (mod3={n%3}) | a_R={val:3d} | U_R={ur:3d} | Delta_R={ur - val:2d} | {st_str} ({res['elapsed_sec']:6.3f}s)",
            flush=True,
        )

    # Dedicated push: A335445 n=13 (240s, 8 workers)
    hint13 = _load_vault_witness("A335445_n13_NEW_LOWER_BOUND_*.json")
    if hint13 is None or not verify_escape(13, hint13, ROOK_DIRS, True):
        raise RuntimeError("Missing or invalid vault witness for A335445 n=13")
    ur13 = upper_bound_ur(13)
    cells13 = [(r, c) for r in range(13) for c in range(13)]
    res_r13 = solve_board_cpsat(
        13, cells13, ROOK_DIRS, True,
        symmetry_mode="d4", time_limit_sec=240.0,
        min_bound=len(hint13), max_bound=ur13, hint_witness=hint13,
    )
    w13 = res_r13["witness"] if res_r13["witness"] else hint13
    if not verify_escape(13, w13, ROOK_DIRS, True):
        raise RuntimeError("A335445 n=13 witness verification failed")
    lb13 = len(w13)
    ub13 = int(res_r13["ub"]) if res_r13["ub"] is not None else ur13
    rooks_rows.append({
        "n": 13,
        "n_mod_3": 13 % 3,
        "value": lb13 if res_r13["optimal"] else None,
        "lb": lb13,
        "ub": ub13,
        "status": res_r13["status"],
        "u_r": ur13,
        "delta_r": (ur13 - lb13) if res_r13["optimal"] else None,
        "delta_r_range": [ur13 - ub13, ur13 - lb13],
        "elapsed_sec": res_r13["elapsed_sec"],
        "witness": w13,
    })
    print(
        f"  A335445 n=13 PUSH | status={res_r13['status']} | [{lb13}, {ub13}] | "
        f"U_R={ur13} | Delta_R in [{ur13 - ub13}, {ur13 - lb13}] | {res_r13['elapsed_sec']:.3f}s",
        flush=True,
    )

    # Dedicated push: A337722 n=15 (240s, 8 workers)
    print("\n=== Dedicated Push: A337722 (Knights off-board) n=15 ===", flush=True)
    hint15 = _load_vault_witness("A337722_n15_NEW_LOWER_BOUND_*.json")
    if hint15 is None or not verify_escape(15, hint15, KNIGHT_DIRS, False):
        raise RuntimeError("Missing or invalid vault witness for A337722 n=15")
    cells15 = [(r, c) for r in range(15) for c in range(15)]
    res_k15 = solve_board_cpsat(
        15, cells15, KNIGHT_DIRS, False,
        symmetry_mode="d4", time_limit_sec=240.0,
        min_bound=len(hint15), hint_witness=hint15,
    )
    w15 = res_k15["witness"] if res_k15["witness"] else hint15
    if not verify_escape(15, w15, KNIGHT_DIRS, False):
        raise RuntimeError("A337722 n=15 witness verification failed")
    lb15 = len(w15)
    ub15 = res_k15["ub"]
    a337722_push = {
        "n": 15,
        "value": lb15 if res_k15["optimal"] else None,
        "lb": lb15,
        "ub": ub15,
        "status": res_k15["status"],
        "initial_vault_lb": len(hint15),
        "elapsed_sec": res_k15["elapsed_sec"],
        "witness": w15,
    }
    print(
        f"  A337722 n=15 PUSH | status={res_k15['status']} | [{lb15}, {ub15}] (init={len(hint15)}) | "
        f"{res_k15['elapsed_sec']:.3f}s",
        flush=True,
    )

    # 3. Bishops A337746 parity-split n=1..16
    print("\n=== PART 4.2: Bishops (A337746) Parity-Split n=1..16 ===", flush=True)
    bishops_rows: list[dict[str, Any]] = []
    for n in range(1, 17):
        b_matches = sorted(VAULT_DIR.glob(f"A337746_n{n}_NEW_TERM_*.json"))
        b_vault_data = json.loads(b_matches[-1].read_text(encoding="utf-8")) if b_matches else None
        vault_w = b_vault_data.get("witness") if isinstance(b_vault_data, dict) else None
        even_cells = [(r, c) for r in range(n) for c in range(n) if (r + c) % 2 == 0]
        odd_cells = [(r, c) for r in range(n) for c in range(n) if (r + c) % 2 == 1]

        def color_bounds(cells_p: list[tuple[int, int]]) -> tuple[int, int, int]:
            t_p = len(cells_p)
            i_p = sum(1 for r, c in cells_p if 0 < r < n - 1 and 0 < c < n - 1)
            u_p = t_p - math.ceil((i_p + 1) / 3) if i_p >= 1 else t_p
            return t_p, i_p, u_p

        t0_c, i0_c, u0_c = color_bounds(even_cells)
        t1_c, i1_c, u1_c = color_bounds(odd_cells)
        sym = "d2_diag" if n % 2 == 0 else "d4"

        tlim_b = 120.0 if n <= 15 else 150.0
        res_even = solve_board_cpsat(
            n, even_cells, BISHOP_DIRS, True,
            symmetry_mode=sym, time_limit_sec=tlim_b, max_bound=u0_c, hint_witness=vault_w,
        )
        vault_b_opt = (
            isinstance(b_vault_data, dict)
            and b_vault_data.get("cp_sat_status") == "OPTIMAL"
            and isinstance(vault_w, list)
            and verify_escape(n, vault_w, BISHOP_DIRS, True)
            and b_vault_data.get("value") == len(vault_w)
        )
        if res_even["optimal"]:
            even_w = res_even["witness"]
            even_val = int(res_even["value"])
            even_status = res_even["status"]
        elif n >= 15 and vault_b_opt and vault_w is not None:
            even_w = [[int(r), int(c)] for r, c in vault_w if (int(r) + int(c)) % 2 == 0]
            even_val = len(even_w)
            even_status = "OPTIMAL_VAULT_CERTIFIED"
        else:
            raise RuntimeError(f"A337746 even class n={n} failed to close: {res_even['status']}")

        if even_status == "OPTIMAL_VAULT_CERTIFIED" and vault_w is not None:
            odd_w = [[int(r), int(c)] for r, c in vault_w if (int(r) + int(c)) % 2 == 1]
            odd_val = len(odd_w)
            odd_elapsed = 0.0
            odd_status = "OPTIMAL_VAULT_CERTIFIED"
        elif n % 2 == 0:
            odd_w = [[r, n - 1 - c] for r, c in even_w]
            odd_val = even_val
            odd_elapsed = 0.0
            odd_status = "SYMMETRY_REFLECTED"
        else:
            res_odd = solve_board_cpsat(
                n, odd_cells, BISHOP_DIRS, True,
                symmetry_mode=sym, time_limit_sec=tlim_b, max_bound=u1_c, hint_witness=vault_w,
            )
            if res_odd["optimal"]:
                odd_w = res_odd["witness"]
                odd_val = int(res_odd["value"])
                odd_elapsed = res_odd["elapsed_sec"]
                odd_status = res_odd["status"]
            elif n >= 15 and vault_b_opt and vault_w is not None:
                odd_w = [[int(r), int(c)] for r, c in vault_w if (int(r) + int(c)) % 2 == 1]
                odd_val = len(odd_w)
                odd_elapsed = res_odd["elapsed_sec"]
                odd_status = "OPTIMAL_VAULT_CERTIFIED"
            else:
                raise RuntimeError(f"A337746 odd class n={n} failed to close: {res_odd['status']}")

        full_w = sorted(even_w + odd_w)
        if not verify_escape(n, full_w, BISHOP_DIRS, True):
            raise RuntimeError(f"A337746 n={n} combined witness failed BFS verification")

        total_val = even_val + odd_val
        u_total = u0_c + u1_c
        delta_even = u0_c - even_val
        delta_odd = u1_c - odd_val
        delta_total = u_total - total_val
        bishops_rows.append({
            "n": n,
            "n_mod_3": n % 3,
            "value": total_val,
            "status": "OPTIMAL" if even_status == "OPTIMAL" else even_status,
            "even": {
                "T_0": t0_c, "I_0": i0_c, "U_0": u0_c, "a_0": even_val, "delta_0": delta_even,
                "status": even_status, "elapsed_sec": res_even["elapsed_sec"],
            },
            "odd": {
                "T_1": t1_c, "I_1": i1_c, "U_1": u1_c, "a_1": odd_val, "delta_1": delta_odd,
                "status": odd_status, "elapsed_sec": odd_elapsed,
            },
            "u_b": u_total,
            "delta_b": delta_total,
            "witness": full_w,
        })
        print(
            f"  A337746 n={n:2d} (mod3={n%3}) | a_B={total_val:3d} (e={even_val}, o={odd_val}) | "
            f"U_B={u_total:3d} (Ue={u0_c}, Uo={u1_c}) | Delta_B={delta_total:2d} (de={delta_even}, do={delta_odd})",
            flush=True,
        )

    payload = {
        "problem": "Second-Order Gaps for Rooks (A335445) & Bishops (A337746) + Dedicated Push",
        "author": "Matthieu Paoli",
        "seed": SEED,
        "rooks_a335445": rooks_rows,
        "knights_a337722_push_n15": a337722_push,
        "bishops_a337746": bishops_rows,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved Rooks/Bishops gap results to {OUT_PATH}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
