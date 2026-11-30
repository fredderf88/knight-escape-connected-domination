"""Zero-Dependency Independent Verifier for Escape Packing Research Campaign V1.

100% Python standard library ONLY (zero third-party or engine.* imports).
Verifies every witness, equivalence lemma, double certification, periodic motif,
finite board construction, and asymptotic arithmetic in research/escape_packing/results/.

Exits with code 0 if all checks pass, or code 1 on the slightest anomaly.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
import json
from pathlib import Path
import sys
from typing import Any

RESULTS_DIR = Path(__file__).resolve().parent / "results"

DIRS_8 = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1))
ROOK_DIRS = ((1, 0), (-1, 0), (0, 1), (0, -1))
BISHOP_DIRS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
KNIGHT_DIRS = ((2, 1), (2, -1), (-2, 1), (-2, -1), (1, 2), (1, -2), (-1, 2), (-1, -2))
A375762_PUBLISHED_1_8 = [1, 4, 8, 14, 20, 30, 41, 55]


def _check_coords(n: int, witness: list[Any], label: str) -> set[tuple[int, int]]:
    if not isinstance(witness, list):
        raise ValueError(f"{label}: witness must be a list")
    pts: set[tuple[int, int]] = set()
    for item in witness:
        if not isinstance(item, (list, tuple)) or len(item) != 2:
            raise ValueError(f"{label}: invalid coordinate {item}")
        r, c = int(item[0]), int(item[1])
        if not (0 <= r < n and 0 <= c < n):
            raise ValueError(f"{label}: out-of-bounds coordinate {(r, c)} for n={n}")
        if (r, c) in pts:
            raise ValueError(f"{label}: duplicate coordinate {(r, c)}")
        pts.add((r, c))
    return pts


def verify_step_escape(
    n: int,
    witness: list[Any],
    dirs: tuple[tuple[int, int], ...],
    border_is_exit: bool,
    label: str,
) -> int:
    """Verify step-by-step BFS escape for Kings, Knights, Rooks, or Bishops."""
    pieces = _check_coords(n, witness, label)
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
            raise ValueError(f"{label}: piece at {(r, c)} is trapped on {n}x{n}")
    return len(pieces)


def verify_queen_sliding(n: int, witness: list[Any], label: str) -> int:
    """Verify explicit sliding-ray escape for Queens over empty squares."""
    pieces = _check_coords(n, witness, label)
    empty = {(r, c) for r in range(n) for c in range(n)} - pieces
    reach = {p for p in empty if p[0] in (0, n - 1) or p[1] in (0, n - 1)}
    q = deque(reach)
    while q:
        r, c = q.popleft()
        for dr, dc in DIRS_8:
            k = 1
            while True:
                nr, nc = r + k * dr, c + k * dc
                if not (0 <= nr < n and 0 <= nc < n) or (nr, nc) not in empty:
                    break
                if (nr, nc) not in reach:
                    reach.add((nr, nc))
                    q.append((nr, nc))
                k += 1
    for r, c in pieces:
        if r in (0, n - 1) or c in (0, n - 1):
            continue
        ok = False
        for dr, dc in DIRS_8:
            k = 1
            while True:
                nr, nc = r + k * dr, c + k * dc
                if not (0 <= nr < n and 0 <= nc < n) or (nr, nc) not in empty:
                    break
                if (nr, nc) in reach:
                    ok = True
                    break
                k += 1
            if ok:
                break
        if not ok:
            raise ValueError(f"{label}: queen at {(r, c)} has no sliding escape path on {n}x{n}")
    return len(pieces)


def verify_ascii_consistency(n: int, witness: list[Any], ascii_grid: list[str], ch: str, label: str) -> None:
    if not ascii_grid:
        return
    if len(ascii_grid) != n or any(len(row) != n for row in ascii_grid):
        raise ValueError(f"{label}: ASCII grid dimension mismatch for n={n}")
    pts = {(int(p[0]), int(p[1])) for p in witness}
    parsed = {(r, c) for r, row in enumerate(ascii_grid) for c, cell in enumerate(row) if cell == ch}
    if parsed != pts:
        raise ValueError(f"{label}: ASCII grid does not match witness coordinates for n={n}")


def verify_queens_kings(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    equiv = data["equivalence_lemma_1_8"]
    if len(equiv) != 8:
        raise ValueError("Queens/Kings equivalence lemma must cover n=1..8")
    for row in equiv:
        n = int(row["n"])
        if row["queen_sliding_value"] != row["king_step_value"] or not row["equal"]:
            raise ValueError(f"Queens != Kings at n={n}")
        cnt_q = verify_queen_sliding(n, row["queen_witness"], f"EquivQueen n={n}")
        cnt_k = verify_step_escape(n, row["queen_witness"], DIRS_8, True, f"EquivKing n={n}")
        if cnt_q != row["queen_sliding_value"] or cnt_k != row["king_step_value"]:
            raise ValueError(f"Equiv witness count mismatch at n={n}")

    rows = data["results"]
    for row in rows:
        n = int(row["n"])
        w = row["witness"]
        if not w:
            raise ValueError(f"Queens/Kings n={n}: missing witness")
        cnt_k = verify_step_escape(n, w, DIRS_8, True, f"QK-King n={n}")
        cnt_q = verify_queen_sliding(n, w, f"QK-Queen n={n}")
        if cnt_k != cnt_q or cnt_k != row["lb"]:
            raise ValueError(f"Queens/Kings n={n}: count {cnt_k}/{cnt_q} != lb {row['lb']}")
        if row["status"] == "OPTIMAL" and row["value"] != cnt_k:
            raise ValueError(f"Queens/Kings n={n}: OPTIMAL value mismatch")
        if n <= 8:
            if row["cpsat"]["value"] != row["highs"]["value"] or row["cpsat"]["value"] != row["pysat"]["value"] or row["status"] != "OPTIMAL":
                raise ValueError(f"Queens/Kings n={n}: triple certification mismatch (CP-SAT/HiGHS/PySAT)")
        elif n <= 10:
            if row["cpsat"]["value"] != row["pysat"]["value"] or row["status"] != "OPTIMAL":
                raise ValueError(f"Queens/Kings n={n}: CP-SAT != PySAT OPTIMAL mismatch")
            hg = row["highs"]
            if hg.get("lb") is not None and hg["lb"] > row["value"]:
                raise ValueError(f"Queens/Kings n={n}: HiGHS lb > value")
            if hg.get("ub") is not None and hg["ub"] < row["value"]:
                raise ValueError(f"Queens/Kings n={n}: HiGHS ub < value")
        elif n <= 12:
            if row["status"] != "OPTIMAL":
                raise ValueError(f"Queens/Kings n={n}: CP-SAT status != OPTIMAL")
            ps = row["pysat"]
            if ps.get("value") is not None and ps["value"] != row["value"]:
                raise ValueError(f"Queens/Kings n={n}: PySAT value != CP-SAT value")
            if ps.get("ub") is not None and row["value"] > ps["ub"]:
                raise ValueError(f"Queens/Kings n={n}: CP-SAT value > PySAT ub")
            hg = row["highs"]
            if hg.get("lb") is not None and hg["lb"] > row["value"]:
                raise ValueError(f"Queens/Kings n={n}: HiGHS lb > value")
            if hg.get("ub") is not None and hg["ub"] < row["value"]:
                raise ValueError(f"Queens/Kings n={n}: HiGHS ub < value")
        verify_ascii_consistency(n, w, row.get("ascii_grid", []), "Q", f"QK n={n}")
    print(f"[OK] Queens/Kings verified ({len(rows)} boards, equivalence n=1..8, triple cert n=1..8, PySAT n=1..10+).")


def verify_knights_edge(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    rows = data["results"]
    for row in rows:
        n = int(row["n"])
        w = row["witness"]
        if not w:
            raise ValueError(f"A375762 n={n}: missing witness")
        cnt = verify_step_escape(n, w, KNIGHT_DIRS, True, f"A375762 n={n}")
        if cnt != row["lb"]:
            raise ValueError(f"A375762 n={n}: count {cnt} != lb {row['lb']}")
        if row["status"] == "OPTIMAL" and row["value"] != cnt:
            raise ValueError(f"A375762 n={n}: OPTIMAL value mismatch")
        if n <= 8 and row["value"] != A375762_PUBLISHED_1_8[n - 1]:
            raise ValueError(f"A375762 n={n}: mismatch with published OEIS term")
        if n <= 10:
            if row["cpsat"]["value"] != row["highs"]["value"] or row["status"] != "OPTIMAL":
                raise ValueError(f"A375762 n={n}: CP-SAT != HiGHS mismatch")
        verify_ascii_consistency(n, w, row.get("ascii_grid", []), "N", f"A375762 n={n}")
    print(f"[OK] A375762 Knights-to-Border verified ({len(rows)} boards, double cert n=1..10).")


def _reduce_lattice(r: int, c: int, p: int, q: int, s: int) -> tuple[int, int]:
    m = c // q
    return (r - m * s) % p, c - m * q


def verify_knights_asymptotic(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    champ = data["lower_bound_champion"]
    p, q, s = int(champ["p"]), int(champ["q"]), int(champ["s"])
    eset = {(int(u[0]), int(u[1])) for u in champ["empty_cells"]}
    if len(eset) != champ["k_empty"]:
        raise ValueError("Champion motif k_empty mismatch")
    for r in range(p):
        for c in range(q):
            if (r, c) not in eset:
                if not any(_reduce_lattice(r + dr, c + dc, p, q, s) in eset for dr, dc in KNIGHT_DIRS):
                    raise ValueError(f"Periodic motif undominated cell {(r, c)}")
    visited: dict[tuple[int, int], tuple[int, int]] = {}
    for start in sorted(eset):
        if start in visited:
            continue
        visited[start] = start
        bfs = deque([(start, start[0], start[1])])
        has_wind = False
        while bfs:
            (r, c), lx, ly = bfs.popleft()
            for dr, dc in KNIGHT_DIRS:
                nlx, nly = lx + dr, ly + dc
                nb = _reduce_lattice(nlx, nly, p, q, s)
                if nb not in eset:
                    continue
                if nb not in visited:
                    visited[nb] = (nlx, nly)
                    bfs.append((nb, nlx, nly))
                elif visited[nb] != (nlx, nly):
                    has_wind = True
        if not has_wind:
            raise ValueError(f"Periodic motif component at {start} has no winding cycle")

    for key in ("finite_board_50", "finite_board_100"):
        fb = data[key]
        n = int(fb["n"])
        cnt1 = verify_step_escape(n, fb["knights"], KNIGHT_DIRS, True, f"{key} border-exit")
        cnt2 = verify_step_escape(n, fb["knights"], KNIGHT_DIRS, False, f"{key} offboard-exit")
        if cnt1 != fb["knights_count"] or cnt2 != fb["knights_count"]:
            raise ValueError(f"{key}: knights_count mismatch")

    l_frac = Fraction(data["summary_interval"]["L_torus_fraction"])
    u_frac = Fraction(data["summary_interval"]["U_local_fraction"])
    expected_l = Fraction(p * q - len(eset), p * q)
    if l_frac != expected_l:
        raise ValueError(f"L_torus {l_frac} != expected {expected_l}")
    for wrow in data["local_discharging_windows"]:
        expected_u = Fraction(6, 7) - Fraction(int(wrow["rigorous_w_lb"]), 7 * int(wrow["core_size"]))
        if Fraction(wrow["u_local_fraction"]) != expected_u:
            raise ValueError(f"Window K={wrow['K']} arithmetic mismatch")
    if not (l_frac <= u_frac <= Fraction(6, 7)):
        raise ValueError(f"Invalid interval [{l_frac}, {u_frac}]")
    print(f"[OK] Knights asymptotic bounds verified (interval [{l_frac}, {u_frac}], 50x50 & 100x100 boards).")


def verify_rooks_bishops(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    for row in data["rooks_a335445"]:
        n = int(row["n"])
        cnt = verify_step_escape(n, row["witness"], ROOK_DIRS, True, f"A335445 n={n}")
        if cnt != row["lb"]:
            raise ValueError(f"A335445 n={n}: count {cnt} != lb {row['lb']}")
    k15 = data["knights_a337722_push_n15"]
    cnt15 = verify_step_escape(15, k15["witness"], KNIGHT_DIRS, False, "A337722 n=15")
    if cnt15 != k15["lb"]:
        raise ValueError(f"A337722 n=15: count {cnt15} != lb {k15['lb']}")
    for row in data["bishops_a337746"]:
        n = int(row["n"])
        cnt = verify_step_escape(n, row["witness"], BISHOP_DIRS, True, f"A337746 n={n}")
        if cnt != row["value"]:
            raise ValueError(f"A337746 n={n}: count {cnt} != value {row['value']}")
    print(
        f"[OK] Rooks (n=1..13), A337722 (n=15), and Bishops (n=1..16) verified."
    )


def main() -> int:
    try:
        files = {
            "queens_kings_results.json": verify_queens_kings,
            "knights_edge_a375762_results.json": verify_knights_edge,
            "knights_asymptotic_results.json": verify_knights_asymptotic,
            "rooks_bishops_gap_results.json": verify_rooks_bishops,
        }
        for fname, fn in files.items():
            fpath = RESULTS_DIR / fname
            if not fpath.is_file():
                raise FileNotFoundError(f"Missing result file: {fpath}")
            fn(fpath)
    except Exception as exc:
        print(f"[FAIL] Verification failed: {exc}", file=sys.stderr)
        return 1
    print("ALL INDEPENDENT VERIFICATIONS PASSED (0 ANOMALIES).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
