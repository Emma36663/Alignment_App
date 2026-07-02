"""Tests for presets module."""

from alignment_explorer.presets import (
    PRESET_SEQUENCES,
    get_preset,
    GOOD_DNA_PARAMS,
    BAD_DNA_PARAMS_GAP_HAPPY,
    BAD_DNA_PARAMS_NO_GAPS,
    GOOD_AFFINE_PARAMS,
    BAD_AFFINE_PARAMS,
    HBB_HUMAN_DNA,
    HBB_MOUSE_DNA,
    SARSCoV_SPIKE_DNA,
    SARSCoV2_SPIKE_DNA,
    SARSCoV_SPIKE_PROTEIN,
    SARSCoV2_SPIKE_PROTEIN,
    GATCCAG_SEQ1,
    GATCCAG_SEQ2,
)


class TestSequencePresets:
    def test_hbb_human_dna_length(self):
        assert 400 < len(HBB_HUMAN_DNA) < 500

    def test_hbb_mouse_dna_length(self):
        assert 400 < len(HBB_MOUSE_DNA) < 500

    def test_sars_cov_spike_dna_length(self):
        assert len(SARSCoV_SPIKE_DNA) > 100

    def test_sars_cov2_spike_dna_length(self):
        assert len(SARSCoV2_SPIKE_DNA) > 100

    def test_spike_proteins_have_reasonable_length(self):
        # ~1400 bp DNA → ~470 amino acids
        assert 400 < len(SARSCoV_SPIKE_PROTEIN) < 500
        assert 400 < len(SARSCoV2_SPIKE_PROTEIN) < 500

    def test_gatccag_sequences(self):
        assert GATCCAG_SEQ1 == "GATCCAG"
        assert GATCCAG_SEQ2 == "GACCAG"

    def test_get_preset(self):
        assert get_preset("HBB Human DNA") == HBB_HUMAN_DNA
        assert get_preset("NONEXISTENT") == ""

    def test_preset_sequences_dict_has_all_keys(self):
        expected = [
            "HBB Human DNA",
            "HBB Mouse DNA",
            "SARS-CoV Spike DNA",
            "SARS-CoV-2 Spike DNA",
            "SARS-CoV Spike Protein",
            "SARS-CoV-2 Spike Protein",
            "GATCCAG (seq1)",
            "GATCCAG (seq2)",
        ]
        for key in expected:
            assert key in PRESET_SEQUENCES


class TestParameterPresets:
    def test_good_dna_params(self):
        assert GOOD_DNA_PARAMS["match"] == 1
        assert GOOD_DNA_PARAMS["mismatch"] == -1
        assert GOOD_DNA_PARAMS["gap_model"] == "linear"

    def test_bad_gap_happy_params(self):
        assert abs(BAD_DNA_PARAMS_GAP_HAPPY["gap_penalty"]) < 1  # very small

    def test_bad_no_gaps_params(self):
        assert BAD_DNA_PARAMS_NO_GAPS["gap_penalty"] == -10
        assert BAD_DNA_PARAMS_NO_GAPS["mismatch"] == -5

    def test_good_affine_params(self):
        assert GOOD_AFFINE_PARAMS["gap_open"] > GOOD_AFFINE_PARAMS["gap_extend"]
        assert GOOD_AFFINE_PARAMS["gap_model"] == "affine"

    def test_bad_affine_params(self):
        # gap_extend > gap_open — doesn't distinguish gap structure well
        assert BAD_AFFINE_PARAMS["gap_open"] < BAD_AFFINE_PARAMS["gap_extend"]
