"""Tests for scoring functions."""

import pytest
from alignment_explorer.scoring import (
    identity_score,
    titv_dna_score,
    blosum62_score,
    pam250_score,
    gap_cost_linear,
    gap_cost_affine,
    BLOSUM62,
    PAM250,
)


class TestIdentityScore:
    def test_match_returns_match_value(self):
        assert identity_score("A", "A", match=1, mismatch=-1) == 1
        assert identity_score("G", "G", match=2, mismatch=-1) == 2

    def test_mismatch_returns_mismatch_value(self):
        assert identity_score("A", "G", match=1, mismatch=-1) == -1
        assert identity_score("C", "T", match=1, mismatch=-2) == -2


class TestTiTvDnaScore:
    def test_match(self):
        assert titv_dna_score("A", "A") == 1
        assert titv_dna_score("C", "C") == 1

    def test_transition(self):
        # A<->G (purines)
        assert titv_dna_score("A", "G") == -1
        assert titv_dna_score("G", "A") == -1
        # C<->T (pyrimidines)
        assert titv_dna_score("C", "T") == -1
        assert titv_dna_score("T", "C") == -1

    def test_transversion(self):
        # purine <-> pyrimidine
        assert titv_dna_score("A", "C") == -2
        assert titv_dna_score("A", "T") == -2
        assert titv_dna_score("G", "C") == -2
        assert titv_dna_score("G", "T") == -2


class TestBlosum62:
    def test_known_scores(self):
        assert blosum62_score("A", "A") == 4
        assert blosum62_score("W", "W") == 11
        assert blosum62_score("C", "C") == 9
        assert blosum62_score("A", "R") == -1

    def test_case_insensitive(self):
        assert blosum62_score("a", "A") == 4
        assert blosum62_score("Trp", "Trp")  # uses T, not full name

    def test_unknown_character_returns_penalty(self):
        # 'J' is not a standard amino acid in BLOSUM62
        result = blosum62_score("J", "A")
        assert result <= -1


class TestPam250:
    def test_known_scores(self):
        assert pam250_score("A", "A") == 2
        assert pam250_score("W", "W") == 17
        assert pam250_score("C", "C") == 12
        assert pam250_score("A", "R") == -2

    def test_case_insensitive(self):
        assert pam250_score("a", "A") == 2

    def test_unknown_character_returns_penalty(self):
        result = pam250_score("J", "A")
        assert result == -4


class TestGapCostLinear:
    def test_zero_gap(self):
        assert gap_cost_linear(0, -2) == 0

    def test_single_gap(self):
        assert gap_cost_linear(1, -2) == -2
        assert gap_cost_linear(1, -3) == -3

    def test_long_gap(self):
        assert gap_cost_linear(3, -2) == -6
        assert gap_cost_linear(5, -1) == -5

    def test_negative_length_raises(self):
        with pytest.raises(ValueError):
            gap_cost_linear(-1, -2)


class TestGapCostAffine:
    def test_zero_gap(self):
        assert gap_cost_affine(0, gap_open=5, gap_extend=1) == 0

    def test_single_gap_length_1(self):
        # gap(1) = -(5 + 1 * 0) = -5
        assert gap_cost_affine(1, gap_open=5, gap_extend=1) == -5

    def test_gap_length_2(self):
        # gap(2) = -(5 + 1 * 1) = -6
        assert gap_cost_affine(2, gap_open=5, gap_extend=1) == -6

    def test_long_gap(self):
        # gap(5) = -(5 + 1 * 4) = -9
        assert gap_cost_affine(5, gap_open=5, gap_extend=1) == -9

    def test_one_gap_vs_two_gaps_affine(self):
        """GATCCAG example motivation:
        One gap of length 2:  -(5 + 1*1) = -6
        Two gaps of length 1: 2 * -(5 + 1*0) = -10
        Affine penalties prefer one longer gap over two short ones.
        """
        one_gap_2 = gap_cost_affine(2, gap_open=5, gap_extend=1)  # -6
        two_gaps_1 = 2 * gap_cost_affine(1, gap_open=5, gap_extend=1)  # -10
        assert one_gap_2 > two_gaps_1  # less penalty = higher score

    def test_one_gap_vs_two_gaps_linear(self):
        """Linear gap: one gap of 2 costs the same as two gaps of 1."""
        one_gap_2 = gap_cost_linear(2, gap_penalty=-2)  # -4
        two_gaps_1 = 2 * gap_cost_linear(1, gap_penalty=-2)  # -4
        assert one_gap_2 == two_gaps_1

    def test_negative_length_raises(self):
        with pytest.raises(ValueError):
            gap_cost_affine(-1, gap_open=5, gap_extend=1)
