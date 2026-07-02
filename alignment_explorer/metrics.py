"""Alignment quality metrics."""

from typing import List, Tuple, Dict


def percent_identity(aligned1: str, aligned2: str) -> float:
    """Percentage of positions where both aligned sequences have the same
    non-gap character.

    Returns a float between 0.0 and 100.0.
    """
    if len(aligned1) != len(aligned2):
        raise ValueError("Aligned sequences must have equal length.")
    matches = sum(1 for a, b in zip(aligned1, aligned2) if a == b and a != "-")
    total = sum(1 for a, b in zip(aligned1, aligned2) if a != "-" or b != "-")
    if total == 0:
        return 0.0
    return (matches / total) * 100.0


def gap_stats(aligned1: str, aligned2: str) -> Dict[str, int]:
    """Return gap statistics for an alignment.

    Returns dict with keys:
      num_gaps_in_seq1 : number of gap runs in sequence 1
      num_gaps_in_seq2 : number of gap runs in sequence 2
      max_gap_length  : longest contiguous gap
      total_gaps      : total gap characters
    """
    if len(aligned1) != len(aligned2):
        raise ValueError("Aligned sequences must have equal length.")

    def count_gap_runs(seq: str) -> Tuple[int, int, int]:
        runs = 0
        max_len = 0
        current = 0
        total = 0
        for ch in seq:
            if ch == "-":
                total += 1
                current += 1
            else:
                if current > 0:
                    runs += 1
                    max_len = max(max_len, current)
                current = 0
        if current > 0:
            runs += 1
            max_len = max(max_len, current)
        return runs, max_len, total

    r1, mx1, t1 = count_gap_runs(aligned1)
    r2, mx2, t2 = count_gap_runs(aligned2)

    return {
        "num_gaps_in_seq1": r1,
        "num_gaps_in_seq2": r2,
        "max_gap_length": max(mx1, mx2),
        "total_gaps": t1 + t2,
    }


def coverage(aligned1: str, aligned2: str) -> Tuple[float, float]:
    """Fraction of each sequence covered by non-gap positions.

    Returns (coverage1, coverage2) as floats between 0 and 1.
    """
    if len(aligned1) != len(aligned2):
        raise ValueError("Aligned sequences must have equal length.")
    cov1 = sum(1 for c in aligned1 if c != "-") / len(aligned1) if aligned1 else 1.0
    cov2 = sum(1 for c in aligned2 if c != "-") / len(aligned2) if aligned2 else 1.0
    return cov1, cov2


def alignment_summary(aligned1: str, aligned2: str, score: int) -> Dict:
    """Full alignment summary with all quality metrics."""
    stats = gap_stats(aligned1, aligned2)
    cov1, cov2 = coverage(aligned1, aligned2)
    return {
        "score": score,
        "percent_identity": round(percent_identity(aligned1, aligned2), 2),
        "alignment_length": len(aligned1),
        "num_gaps_in_seq1": stats["num_gaps_in_seq1"],
        "num_gaps_in_seq2": stats["num_gaps_in_seq2"],
        "max_gap_length": stats["max_gap_length"],
        "total_gaps": stats["total_gaps"],
        "coverage_seq1": round(cov1, 4),
        "coverage_seq2": round(cov2, 4),
    }
