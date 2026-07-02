"""Tests for visualization module."""

from alignment_explorer.visualization import (
    format_alignment_colored,
    compare_two_alignments,
    display_scoring_matrix,
)


class TestFormatAlignmentColored:
    def test_html_mode_has_spans(self):
        result = format_alignment_colored("ACGT", "ACGT", mode="html")
        assert "span" in result
        assert "green" in result

    def test_plain_mode_no_tags(self):
        result = format_alignment_colored("ACGT", "ACGT", mode="plain")
        assert "ACGT" in result
        assert "span" not in result

    def test_ansi_mode_has_codes(self):
        result = format_alignment_colored("ACGT", "ACGT", mode="ansi")
        assert "\033" in result

    def test_mismatch_is_red(self):
        result = format_alignment_colored("A", "C", mode="html")
        assert "red" in result

    def test_gap_is_gray(self):
        result = format_alignment_colored("A-", "AC", mode="html")
        assert "gray" in result


class TestCompareTwoAlignments:
    def test_returns_string_with_labels(self):
        r1 = ("ACGT", "ACGT", 4)
        r2 = ("AC-T", "ACGT", 2)
        out = compare_two_alignments(r1, r2, "Good", "Bad", mode="plain")
        assert "Good" in out
        assert "Bad" in out
        assert "score=4" in out
        assert "score=2" in out


class TestDisplayScoringMatrix:
    def test_blosum62_display(self):
        result = display_scoring_matrix("blosum62")
        assert "A" in result
        assert len(result) > 100

    def test_pam250_display(self):
        result = display_scoring_matrix("pam250")
        assert "A" in result
        assert len(result) > 100

    def test_unknown_matrix(self):
        result = display_scoring_matrix("nonexistent")
        assert "Unknown" in result
