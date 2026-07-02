"""Needleman-Wunsch (global) and Smith-Waterman (local) alignment.

Supports BOTH linear and affine gap penalty models.
Affine gaps use the Gotoh 3-matrix DP algorithm.
"""

import math
from typing import Callable, Tuple, Literal

GapModel = Literal["linear", "affine"]


def needleman_wunsch(
    seq1: str,
    seq2: str,
    scorer: Callable[[str, str], int],
    gap_model: GapModel = "linear",
    **gap_params,
) -> Tuple[str, str, int]:
    """Needleman-Wunsch global alignment.

    Parameters
    ----------
    seq1, seq2 : str
        Sequences to align.
    scorer : callable(a, b) -> int
        Function that returns the score for aligning character a with b.
    gap_model : 'linear' | 'affine'
    **gap_params :
        For linear: gap_penalty (int, default -2)
        For affine:  gap_open (int, default 5), gap_extend (int, default 1)
                     Both are positive; penalty = -(gap_open + gap_extend*(k-1)).

    Returns
    -------
    (aligned1, aligned2, score) — aligned strings (with '-') and total score.
    """
    # Filter scorer-related kwargs from gap_params
    gap_only = {k: v for k, v in gap_params.items()
                if k in ("gap_open", "gap_extend", "gap_penalty")}
    if gap_model == "affine":
        return _nw_affine(seq1, seq2, scorer, **gap_only)
    return _nw_linear(seq1, seq2, scorer, **gap_only)


def smith_waterman(
    seq1: str,
    seq2: str,
    scorer: Callable[[str, str], int],
    gap_model: GapModel = "linear",
    **gap_params,
) -> Tuple[str, str, int]:
    """Smith-Waterman local alignment.

    Parameters
    ----------
    Same as needleman_wunsch.
    """
    gap_only = {k: v for k, v in gap_params.items()
                if k in ("gap_open", "gap_extend", "gap_penalty")}
    if gap_model == "affine":
        return _sw_affine(seq1, seq2, scorer, **gap_only)
    return _sw_linear(seq1, seq2, scorer, **gap_only)


# ──────────────────────────── Linear gap helpers ─────────────────────────────

def _nw_linear(seq1, seq2, scorer, gap_penalty=-2):
    n, m = len(seq1), len(seq2)
    M = [[0] * (m + 1) for _ in range(n + 1)]
    trace = [[None] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        M[i][0] = gap_penalty * i
        trace[i][0] = "U"
    for j in range(1, m + 1):
        M[0][j] = gap_penalty * j
        trace[0][j] = "L"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = M[i - 1][j - 1] + scorer(seq1[i - 1], seq2[j - 1])
            up = M[i - 1][j] + gap_penalty
            left = M[i][j - 1] + gap_penalty
            best = max(diag, up, left)
            M[i][j] = best
            if best == diag:
                trace[i][j] = "D"
            elif best == up:
                trace[i][j] = "U"
            else:
                trace[i][j] = "L"

    # Traceback
    al1, al2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if trace[i][j] == "D":
            al1.append(seq1[i - 1])
            al2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif trace[i][j] == "U":
            al1.append(seq1[i - 1])
            al2.append("-")
            i -= 1
        else:
            al1.append("-")
            al2.append(seq2[j - 1])
            j -= 1

    return "".join(reversed(al1)), "".join(reversed(al2)), M[n][m]


def _sw_linear(seq1, seq2, scorer, gap_penalty=-2):
    n, m = len(seq1), len(seq2)
    M = [[0] * (m + 1) for _ in range(n + 1)]
    trace = [[None] * (m + 1) for _ in range(n + 1)]
    max_score, max_pos = 0, (0, 0)

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = M[i - 1][j - 1] + scorer(seq1[i - 1], seq2[j - 1])
            up = M[i - 1][j] + gap_penalty
            left = M[i][j - 1] + gap_penalty
            best = max(0, diag, up, left)
            M[i][j] = best
            if best == 0:
                trace[i][j] = None
            elif best == diag:
                trace[i][j] = "D"
            elif best == up:
                trace[i][j] = "U"
            else:
                trace[i][j] = "L"

            if best > max_score:
                max_score = best
                max_pos = (i, j)

    # Traceback from max position
    al1, al2 = [], []
    i, j = max_pos
    while i > 0 and j > 0 and M[i][j] > 0:
        if trace[i][j] == "D":
            al1.append(seq1[i - 1])
            al2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif trace[i][j] == "U":
            al1.append(seq1[i - 1])
            al2.append("-")
            i -= 1
        elif trace[i][j] == "L":
            al1.append("-")
            al2.append(seq2[j - 1])
            j -= 1
        else:
            break

    return "".join(reversed(al1)), "".join(reversed(al2)), max_score


# ──────────────────────────── Affine gap helpers ────────────────────────────

NEG_INF = -10**9


def _nw_affine(seq1, seq2, scorer, gap_open=5, gap_extend=1):
    """Needleman-Wunsch with affine gap penalties (Gotoh algorithm).

    Three matrices:
      M[i][j]  — s1[i] aligned with s2[j]
      Ix[i][j] — s1[i] aligned with a gap in s2   (gap in sequence 2)
      Iy[i][j] — s2[j] aligned with a gap in s1   (gap in sequence 1)
    """
    n, m = len(seq1), len(seq2)
    M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Ix = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Iy = [[NEG_INF] * (m + 1) for _ in range(n + 1)]

    # Trace matrices store the source state and direction
    # Value: (source_matrix, i_delta, j_delta) where source is 'M', 'Ix', 'Iy'
    trace_M = [[None] * (m + 1) for _ in range(n + 1)]
    trace_Ix = [[None] * (m + 1) for _ in range(n + 1)]
    trace_Iy = [[None] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0

    # Initialize first row/col for gaps at the start
    for i in range(1, n + 1):
        Ix[i][0] = -(gap_open + gap_extend * (i - 1))
        if i == 1:
            trace_Ix[i][0] = ("M", -1, 0)  # open gap from M[0][0]
        else:
            trace_Ix[i][0] = ("Ix", -1, 0)  # extend gap

    for j in range(1, m + 1):
        Iy[0][j] = -(gap_open + gap_extend * (j - 1))
        if j == 1:
            trace_Iy[0][j] = ("M", 0, -1)  # open gap from M[0][0]
        else:
            trace_Iy[0][j] = ("Iy", 0, -1)  # extend gap

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = scorer(seq1[i - 1], seq2[j - 1])

            # M[i][j]: match/mismatch — can come from any matrix at [i-1][j-1]
            from_M = M[i - 1][j - 1] + s
            from_X = Ix[i - 1][j - 1] + s
            from_Y = Iy[i - 1][j - 1] + s
            best_M = max(from_M, from_X, from_Y)
            M[i][j] = best_M
            if best_M == from_M:
                trace_M[i][j] = ("M", -1, -1)
            elif best_M == from_X:
                trace_M[i][j] = ("Ix", -1, -1)
            else:
                trace_M[i][j] = ("Iy", -1, -1)

            # Ix[i][j]: gap in s2 — s1[i-1] extends/starts a gap in s2
            open_gap = M[i - 1][j] - gap_open
            extend_gap = Ix[i - 1][j] - gap_extend
            best_Ix = max(open_gap, extend_gap)
            Ix[i][j] = best_Ix
            if best_Ix == open_gap:
                trace_Ix[i][j] = ("M", -1, 0)
            else:
                trace_Ix[i][j] = ("Ix", -1, 0)

            # Iy[i][j]: gap in s1 — s2[j-1] extends/starts a gap in s1
            open_gap = M[i][j - 1] - gap_open
            extend_gap = Iy[i][j - 1] - gap_extend
            best_Iy = max(open_gap, extend_gap)
            Iy[i][j] = best_Iy
            if best_Iy == open_gap:
                trace_Iy[i][j] = ("M", 0, -1)
            else:
                trace_Iy[i][j] = ("Iy", 0, -1)

    # Best ending state at (n, m)
    best_score = max(M[n][m], Ix[n][m], Iy[n][m])
    if best_score == M[n][m]:
        state = "M"
    elif best_score == Ix[n][m]:
        state = "Ix"
    else:
        state = "Iy"

    al1, al2 = [], []
    i, j = n, m

    while i > 0 or j > 0:
        if state == "M":
            if i == 0 or j == 0:
                # Fallback: fill remaining with gaps
                while i > 0:
                    al1.append(seq1[i - 1])
                    al2.append("-")
                    i -= 1
                while j > 0:
                    al1.append("-")
                    al2.append(seq2[j - 1])
                    j -= 1
                break

            t = trace_M[i][j]
            if t is None:
                break
            src, di, dj = t
            al1.append(seq1[i - 1])
            al2.append(seq2[j - 1])
            i += di
            j += dj
            state = src

        elif state == "Ix":
            if i == 0:
                break
            t = trace_Ix[i][j]
            if t is None:
                break
            src, di, dj = t
            al1.append(seq1[i - 1])
            al2.append("-")
            i += di
            j += dj
            state = src

        elif state == "Iy":
            if j == 0:
                break
            t = trace_Iy[i][j]
            if t is None:
                break
            src, di, dj = t
            al1.append("-")
            al2.append(seq2[j - 1])
            i += di
            j += dj
            state = src

    return "".join(reversed(al1)), "".join(reversed(al2)), best_score


def _sw_affine(seq1, seq2, scorer, gap_open=5, gap_extend=1):
    """Smith-Waterman with affine gap penalties."""
    n, m = len(seq1), len(seq2)
    M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Ix = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Iy = [[NEG_INF] * (m + 1) for _ in range(n + 1)]

    trace_M = [[None] * (m + 1) for _ in range(n + 1)]
    trace_Ix = [[None] * (m + 1) for _ in range(n + 1)]
    trace_Iy = [[None] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0
    for i in range(n + 1):
        M[i][0] = 0
        Ix[i][0] = NEG_INF
    for j in range(m + 1):
        M[0][j] = 0
        Iy[0][j] = NEG_INF

    max_score, max_state, max_pos = 0, "M", (0, 0)

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = scorer(seq1[i - 1], seq2[j - 1])

            # Ix
            from_M_ix = M[i - 1][j] - gap_open
            from_X_ix = Ix[i - 1][j] - gap_extend
            best_Ix = max(from_M_ix, from_X_ix)
            Ix[i][j] = best_Ix
            trace_Ix[i][j] = ("M", -1, 0) if best_Ix == from_M_ix else ("Ix", -1, 0)

            # Iy
            from_M_iy = M[i][j - 1] - gap_open
            from_Y_iy = Iy[i][j - 1] - gap_extend
            best_Iy = max(from_M_iy, from_Y_iy)
            Iy[i][j] = best_Iy
            trace_Iy[i][j] = ("M", 0, -1) if best_Iy == from_M_iy else ("Iy", 0, -1)

            # M
            from_M_m = M[i - 1][j - 1] + s
            from_X_m = Ix[i - 1][j - 1] + s
            from_Y_m = Iy[i - 1][j - 1] + s
            best_M = max(0, from_M_m, from_X_m, from_Y_m)
            M[i][j] = best_M
            if best_M == 0:
                trace_M[i][j] = None
            elif best_M == from_M_m:
                trace_M[i][j] = ("M", -1, -1)
            elif best_M == from_X_m:
                trace_M[i][j] = ("Ix", -1, -1)
            else:
                trace_M[i][j] = ("Iy", -1, -1)

            if M[i][j] > max_score:
                max_score = M[i][j]
                max_state = "M"
                max_pos = (i, j)
            if Ix[i][j] > max_score:
                max_score = Ix[i][j]
                max_state = "Ix"
                max_pos = (i, j)
            if Iy[i][j] > max_score:
                max_score = Iy[i][j]
                max_state = "Iy"
                max_pos = (i, j)

    # Traceback
    al1, al2 = [], []
    i, j = max_pos
    state = max_state

    while i >= 0 and j >= 0:
        if state == "M":
            if i == 0 or j == 0 or M[i][j] <= 0:
                break
            t = trace_M[i][j]
            if t is None:
                break
            src, di, dj = t
            al1.append(seq1[i - 1])
            al2.append(seq2[j - 1])
            i += di
            j += dj
            state = src

        elif state == "Ix":
            if i == 0:
                break
            t = trace_Ix[i][j]
            if t is None:
                break
            src, di, dj = t
            al1.append(seq1[i - 1])
            al2.append("-")
            i += di
            j += dj
            state = src

        elif state == "Iy":
            if j == 0:
                break
            t = trace_Iy[i][j]
            if t is None:
                break
            src, di, dj = t
            al1.append("-")
            al2.append(seq2[j - 1])
            i += di
            j += dj
            state = src

    return "".join(reversed(al1)), "".join(reversed(al2)), max_score
