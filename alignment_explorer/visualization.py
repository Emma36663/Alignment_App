"""Alignment visualization helpers.

Provides color-coded alignment formatting and side-by-side comparison.
Uses ANSI terminal codes for console output and HTML/CSS for Colab.
"""

from typing import List, Tuple, Optional


def format_alignment_colored(
    aligned1: str,
    aligned2: str,
    block_width: int = 60,
    mode: str = "ansi",  # "ansi", "html", or "plain"
) -> str:
    """Return a color-coded representation of the alignment.

    Colors:
      - Green  : match (identical non-gap)
      - Red    : mismatch (different non-gap)
      - Gray   : gap in either sequence

    Parameters
    ----------
    aligned1, aligned2 : str
        Aligned sequences (equal length).
    block_width : int
        Characters per line before wrapping.
    mode : 'ansi' | 'html' | 'plain'
        Output format.

    Returns
    -------
    str with color codes.
    """
    if len(aligned1) != len(aligned2):
        raise ValueError("Aligned sequences must have equal length.")

    lines = []
    for start in range(0, len(aligned1), block_width):
        end = min(start + block_width, len(aligned1))
        a = aligned1[start:end]
        b = aligned2[start:end]
        match_line = _build_match_line(a, b)

        if mode == "ansi":
            line1 = "".join(
                _ansi_char(ch, "match") if ch != "-" and (a[i] == b[i])
                else _ansi_char(ch, "mismatch") if ch != "-"
                else _ansi_char(ch, "gap")
                for i, ch in enumerate(a)
            )
            line2 = "".join(
                _ansi_char(ch, "match") if ch != "-" and (a[i] == b[i])
                else _ansi_char(ch, "mismatch") if ch != "-"
                else _ansi_char(ch, "gap")
                for i, ch in enumerate(b)
            )
        elif mode == "html":
            line1 = "".join(
                f'<span style="color:green;font-weight:bold">{ch}</span>'
                if ch != "-" and (a[i] == b[i])
                else f'<span style="color:red;font-weight:bold">{ch}</span>' if ch != "-"
                else f'<span style="color:gray">{ch}</span>'
                for i, ch in enumerate(a)
            )
            line2 = "".join(
                f'<span style="color:green;font-weight:bold">{ch}</span>'
                if ch != "-" and (a[i] == b[i])
                else f'<span style="color:red;font-weight:bold">{ch}</span>' if ch != "-"
                else f'<span style="color:gray">{ch}</span>'
                for i, ch in enumerate(b)
            )
        else:  # plain
            line1 = a
            line2 = b

        if mode in ("ansi", "html"):
            lines.extend([line1, match_line, line2, ""])
        else:
            lines.extend([line1, line2, ""])

    return "\n".join(lines).rstrip()


def _build_match_line(a: str, b: str) -> str:
    """Build a line of '|' (match), ' ' (mismatch), ' ' (gap)."""
    def symbol(i):
        if a[i] == "-" or b[i] == "-":
            return " "
        return "|" if a[i] == b[i] else " "
    return "".join(symbol(i) for i in range(len(a)))


def _ansi_char(ch: str, kind: str) -> str:
    colors = {
        "match": "\033[32m",    # green
        "mismatch": "\033[31m", # red
        "gap": "\033[90m",      # gray
    }
    reset = "\033[0m"
    return f"{colors.get(kind, '')}{ch}{reset}"


def compare_two_alignments(
    result1: Tuple[str, str, int],
    result2: Tuple[str, str, int],
    label1: str = "Alignment 1",
    label2: str = "Alignment 2",
    mode: str = "ansi",
    block_width: int = 60,
) -> str:
    """Display two alignments side by side for comparison.

    Parameters
    ----------
    result1, result2 : (aligned1, aligned2, score)
    label1, label2 : str
    mode : 'ansi' | 'html' | 'plain'
    """
    al1_a, al1_b, sc1 = result1
    al2_a, al2_b, sc2 = result2

    parts = []
    parts.append(f"{'='*70}")
    parts.append(f"  {label1} (score={sc1})")
    parts.append(f"{'='*70}")
    parts.append(format_alignment_colored(al1_a, al1_b, block_width, mode))
    parts.append("")
    parts.append(f"{'='*70}")
    parts.append(f"  {label2} (score={sc2})")
    parts.append(f"{'='*70}")
    parts.append(format_alignment_colored(al2_a, al2_b, block_width, mode))
    return "\n".join(parts)


def display_scoring_matrix(matrix_name: str) -> str:
    """Display the scoring matrix in a formatted table (text output).

    This is a placeholder for when matrices are large; in the Colab
    notebook we use Heatmaps via matplotlib.
    """
    from alignment_explorer.scoring import BLOSUM62, PAM250

    matrix = {"blosum62": BLOSUM62, "pam250": PAM250}.get(matrix_name.lower())
    if matrix is None:
        return f"Unknown matrix: {matrix_name}"

    aa_order = "ARNDCQEGHILKMFPSTWYV"
    lines = []
    header = "   " + "  ".join(f"{aa:>3}" for aa in aa_order)
    lines.append(header)
    for a in aa_order:
        row = f"{a:>3}"
        for b in aa_order:
            key = (a, b)
            val = matrix.get(key, matrix.get((b, a), 0))
            row += f"{val:>4}"
        lines.append(row)
    return "\n".join(lines)
