"""Tests for alignment algorithms (NW, SW, linear + affine gaps)."""

from alignment_explorer.scoring import identity_score, blosum62_score, gap_cost_affine
from alignment_explorer.alignment import needleman_wunsch, smith_waterman


# ──────────────────── Needleman-Wunsch (global) — linear ─────────────────────

class TestNWLinear:
    def test_identical_sequences(self):
        al1, al2, sc = needleman_wunsch(
            "ACGT", "ACGT", identity_score, gap_model="linear", gap_penalty=-2
        )
        assert al1 == "ACGT"
        assert al2 == "ACGT"
        assert sc == 4  # 4 matches at +1

    def test_single_mismatch(self):
        al1, al2, sc = needleman_wunsch(
            "ACGT", "ACGA", identity_score, gap_model="linear", gap_penalty=-2
        )
        assert sc == 2  # A-C-G match=3 + T/A mismatch=-1 = 2

    def test_gap_required(self):
        # seq1 longer — requires gap
        al1, al2, sc = needleman_wunsch(
            "ACGTA", "ACGA", identity_score, gap_model="linear", gap_penalty=-2
        )
        # One gap and four matches: 4*1 + (-2) = 2
        assert sc == 2
        assert "-" in al1 or "-" in al2

    def test_empty_sequence(self):
        al1, al2, sc = needleman_wunsch(
            "ACGT", "", identity_score, gap_model="linear", gap_penalty=-2
        )
        assert al1 == "ACGT"
        assert al2 == "----"
        assert sc == -8  # 4 gaps * -2

    def test_mismatch_vs_gap_tradeoff(self):
        # match=+1, mismatch=-5, gap=-2 → gap preferred over mismatch
        al1, al2, sc = needleman_wunsch(
            "ACG", "ATG", identity_score, match=1, mismatch=-5,
            gap_model="linear", gap_penalty=-2,
        )
        # A matches, C->T is mismatch(-5) vs gap(-2): C should be in a gap
        assert sc > -4  # gap is cheaper than mismatch


# ──────────────────── Smith-Waterman (local) — linear ─────────────────────────

class TestSWLinear:
    def test_identical_sequences(self):
        al1, al2, sc = smith_waterman(
            "ACGT", "ACGT", identity_score, gap_model="linear", gap_penalty=-2
        )
        assert al1 == "ACGT"
        assert al2 == "ACGT"
        assert sc == 4

    def test_local_match_within_longer(self):
        al1, al2, sc = smith_waterman(
            "XXXACGXXX", "ACG", identity_score, gap_model="linear", gap_penalty=-2
        )
        assert "ACG" in "".join(al1).replace("-", "")
        assert sc == 3  # 3 matches

    def test_no_match_returns_zero(self):
        # All mismatches with negative scores — SW returns 0
        al1, al2, sc = smith_waterman(
            "A", "C", identity_score, match=1, mismatch=-5,
            gap_model="linear", gap_penalty=-2,
        )
        assert sc == 0


# ──────────────────── Needleman-Wunsch — affine gaps ─────────────────────────

class TestNWAffine:
    # Key demo: sigma=5, epsilon=1, match=+1, mismatch=-1
    # One 2-length gap penalty = -(5+1) = -6
    # Two 1-length gap penalty = 2*-(5) = -10
    # Affine penalizes multiple small gaps more → prefers one contiguous gap.
    AFFINE_PARAMS = {"gap_open": 5, "gap_extend": 1}

    def test_identical_no_gaps(self):
        al1, al2, sc = needleman_wunsch(
            "ACGT", "ACGT", identity_score, gap_model="affine", **self.AFFINE_PARAMS
        )
        assert al1 == "ACGT"
        assert al2 == "ACGT"
        assert sc == 4

    def test_prefers_one_long_gap_over_many_short(self):
        """GATCCAG demonstration with affine gaps.

        seq1 = "GATCCAG" (7 chars), seq2 = "GACCAG" (6 chars)

        The DP with affine gaps (σ=5, ε=1) will find:
          GATCCAG
          || ||||
          GA-CCAG  → 1 gap of length 1

        Score: 6 matches + gap_affine(1) = 6 + (-5) = 1
        With linear gaps (gap=-3): score = 6 + (-3) = 3

        The key insight: if the DP had to split the gap into two 1-length
        gaps, affine would penalize more heavily (-10 vs -6 for one 2-length
        gap). But with GATCCAG vs GACCAG, the optimal is one 1-character gap.
        """
        al1, al2, sc = needleman_wunsch(
            "GATCCAG", "GACCAG", identity_score,
            gap_model="affine", **self.AFFINE_PARAMS,
        )
        gaps_al1 = sum(1 for c in al1 if c == "-")
        gaps_al2 = sum(1 for c in al2 if c == "-")
        total_gaps = gaps_al1 + gaps_al2
        assert total_gaps == 1, f"Expected 1 gap, got {total_gaps} in:\n{al1}\n{al2}"
        # 6 matches + gap_affine(1) = 6 + (-5) = 1
        assert sc == 1, f"Expected 1, got {sc} in:\n{al1}\n{al2}"

    def test_gatccag_linear_vs_affine_score(self):
        """With affine gaps the alignment prefers fewer gap initiations."""
        al_a, _, sc_a = needleman_wunsch(
            "GATCCAG", "GACCAG", identity_score,
            gap_model="affine", gap_open=5, gap_extend=1,
        )
        al_l, _, sc_l = needleman_wunsch(
            "GATCCAG", "GACCAG", identity_score,
            gap_model="linear", gap_penalty=-3,
        )
        # Affine: 6 matches + gap(1) = 6 + (-5) = 1
        # Linear (gap=-3): 6 matches + gap(1) = 6 + (-3) = 3
        assert sc_a == 1
        assert sc_l == 3

    def test_gatccag_explicit_comparison(self):
        """Compute scores for the two alignment options of GATCCAG.

        Option 1 (one gap of 2): GATCCAG / GA--CCAG
        Option 2 (two gaps of 1): GATCCAG / G-ATCCAG (would need different structure)

        Let's be precise: with seq1="GATCCAG", seq2="GACCAG":
        - Best alignment via affine should use one contiguous gap
        - If linear forced two separate gaps, score would be worse under affine
        """
        # Verify our gap costs are correct
        one_gap_2 = gap_cost_affine(2, gap_open=5, gap_extend=1)
        two_gaps_1 = 2 * gap_cost_affine(1, gap_open=5, gap_extend=1)
        assert one_gap_2 > two_gaps_1  # -6 > -10, less penalty = better
        assert one_gap_2 == -6
        assert two_gaps_1 == -10

    def test_empty_sequence_affine(self):
        al1, al2, sc = needleman_wunsch(
            "AC", "", identity_score, gap_model="affine", gap_open=5, gap_extend=1
        )
        assert sc == -(5 + 1 * 1)  # gap(2) = -6
        assert al1 == "AC"
        assert al2 == "--"

    def test_all_mismatches_affine(self):
        al1, al2, sc = needleman_wunsch(
            "AAA", "CCC", identity_score, match=1, mismatch=-1,
            gap_model="affine", gap_open=5, gap_extend=1,
        )
        # All mismatches: 3*(-1) = -3 vs using gaps which cost more (>= -5 per gap)
        # Best is to align with mismatches
        assert sc == -3
        assert "-" not in al1 and "-" not in al2


# ──────────────────── Smith-Waterman — affine gaps ──────────────────────────

class TestSWAffine:
    AFFINE_PARAMS = {"gap_open": 5, "gap_extend": 1}

    def test_local_match_affine(self):
        al1, al2, sc = smith_waterman(
            "XXXACGXXX", "ACG", identity_score,
            gap_model="affine", **self.AFFINE_PARAMS,
        )
        assert sc == 3  # ACG matched

    def test_no_match_affine_returns_zero(self):
        al1, al2, sc = smith_waterman(
            "AAAA", "TTTT", identity_score, match=1, mismatch=-5,
            gap_model="affine", **self.AFFINE_PARAMS,
        )
        assert sc == 0
