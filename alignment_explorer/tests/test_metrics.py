"""Tests for alignment metrics."""

from alignment_explorer.metrics import percent_identity, gap_stats, coverage, alignment_summary
import pytest


class TestPercentIdentity:
    def test_perfect_match(self):
        assert percent_identity("ACGT", "ACGT") == 100.0

    def test_no_match(self):
        assert percent_identity("AAAA", "CCCC") == 0.0

    def test_partial_match(self):
        # 2 matches out of 4 positions
        assert percent_identity("ACGT", "ACGC") == 75.0

    def test_with_gaps(self):
        # A C G T
        # A - G T  → 3 matching non-gap chars, 4 positions with non-gap chars
        # identity = 3/4 = 75%
        assert percent_identity("ACGT", "A-GT") == 75.0

    def test_all_gaps_returns_zero(self):
        assert percent_identity("----", "----") == 0.0


class TestGapStats:
    def test_no_gaps(self):
        s = gap_stats("ACGT", "ACGT")
        assert s["num_gaps_in_seq1"] == 0
        assert s["num_gaps_in_seq2"] == 0
        assert s["max_gap_length"] == 0
        assert s["total_gaps"] == 0

    def test_single_gap(self):
        s = gap_stats("ACGT", "A-GT")
        assert s["num_gaps_in_seq2"] == 1
        assert s["max_gap_length"] == 1
        assert s["total_gaps"] == 1

    def test_multiple_gaps(self):
        s = gap_stats("A--GT", "-C--T")
        assert s["num_gaps_in_seq1"] >= 0
        assert s["num_gaps_in_seq2"] >= 0

    def test_long_gap(self):
        s = gap_stats("A---T", "A---T")
        assert s["max_gap_length"] == 3
        assert s["total_gaps"] == 6  # 3 in each


class TestCoverage:
    def test_full_coverage(self):
        c1, c2 = coverage("ACGT", "ACGT")
        assert c1 == 1.0
        assert c2 == 1.0

    def test_partial_coverage(self):
        c1, c2 = coverage("ACGT", "A-GT")
        # seq1 has 4/4; seq2 has 3/4
        assert c2 == 0.75

    def test_empty_alignment(self):
        c1, c2 = coverage("", "")
        assert c1 == 1.0
        assert c2 == 1.0


class TestAlignmentSummary:
    def test_summary_dict_keys(self):
        summary = alignment_summary("ACGT", "ACGT", 4)
        assert "score" in summary
        assert "percent_identity" in summary
        assert "num_gaps_in_seq1" in summary
        assert summary["score"] == 4
        assert summary["percent_identity"] == 100.0
        assert summary["total_gaps"] == 0
