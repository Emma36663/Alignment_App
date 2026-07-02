"""Flask web app for the Alignment Explorer.

Run with:  python website/app.py
Then open: http://127.0.0.1:5000
"""

import sys
import os
from functools import partial

from flask import Flask, render_template, request

# Make the alignment_explorer package importable
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from alignment_explorer import (
    identity_score,
    titv_dna_score,
    blosum62_score,
    pam250_score,
    needleman_wunsch,
    smith_waterman,
    format_alignment_colored,
    alignment_summary,
    PRESET_SEQUENCES,
)

app = Flask(__name__)

MAX_SEQ_LENGTH = 5000

# Preset pairs: label → (seq1_key, seq2_key) in PRESET_SEQUENCES
PRESET_PAIRS = {
    "HBB Human vs Mouse DNA": ("HBB Human DNA", "HBB Mouse DNA"),
    "SARS-CoV vs SARS-CoV-2 Spike DNA": ("SARS-CoV Spike DNA", "SARS-CoV-2 Spike DNA"),
    "SARS-CoV vs SARS-CoV-2 Spike Protein": ("SARS-CoV Spike Protein", "SARS-CoV-2 Spike Protein"),
    "GATCCAG example": ("GATCCAG (seq1)", "GATCCAG (seq2)"),
}

# Build a JS-friendly mapping: label → [seq1, seq2]
PRESET_PAIRS_JSON = {
    label: [PRESET_SEQUENCES[k1], PRESET_SEQUENCES[k2]]
    for label, (k1, k2) in PRESET_PAIRS.items()
}


def _get_scorer(scoring, match, mismatch, transition, transversion):
    """Build a scorer callable from the form parameters."""
    if scoring == "identity":
        return partial(identity_score, match=match, mismatch=mismatch)
    elif scoring == "titv":
        return partial(
            titv_dna_score,
            match=match,
            transition=transition,
            transversion=transversion,
        )
    elif scoring == "blosum62":
        return blosum62_score
    elif scoring == "pam250":
        return pam250_score
    else:
        return partial(identity_score, match=match, mismatch=mismatch)


def _parse_int(value, default):
    """Parse a string to int, returning default on failure."""
    try:
        return int(value)
    except (ValueError, TypeError):
        return default


@app.route("/", methods=["GET", "POST"])
def index():
    """Single route: GET shows the form, POST runs alignment and returns results."""
    context = {
        "preset_pairs_json": PRESET_PAIRS_JSON,
        "error": None,
        "summary": None,
        "alignment_html": None,
        "form": {},
    }

    if request.method == "POST":
        seq1 = request.form.get("seq1", "").strip()
        seq2 = request.form.get("seq2", "").strip()
        alignment_type = request.form.get("alignment_type", "global")
        gap_model = request.form.get("gap_model", "linear")
        scoring = request.form.get("scoring", "identity")

        # --- preserve form values for re-display ---
        context["form"] = {
            "seq1": seq1,
            "seq2": seq2,
            "alignment_type": alignment_type,
            "gap_model": gap_model,
            "scoring": scoring,
        }

        # --- validation ---
        if not seq1 or not seq2:
            context["error"] = "Both sequences must be non-empty."
            return render_template("index.html", **context)

        if len(seq1) > MAX_SEQ_LENGTH or len(seq2) > MAX_SEQ_LENGTH:
            context["error"] = (
                f"Sequences must be at most {MAX_SEQ_LENGTH} characters each."
            )
            return render_template("index.html", **context)

        # --- parse scoring parameters ---
        match = _parse_int(request.form.get("match"), 1)
        mismatch = _parse_int(request.form.get("mismatch"), -1)
        transition = _parse_int(request.form.get("transition"), -1)
        transversion = _parse_int(request.form.get("transversion"), -2)

        context["form"].update({
            "match": request.form.get("match", "1"),
            "mismatch": request.form.get("mismatch", "-1"),
            "transition": request.form.get("transition", "-1"),
            "transversion": request.form.get("transversion", "-2"),
        })

        scorer = _get_scorer(scoring, match, mismatch, transition, transversion)

        # --- parse gap parameters ---
        if gap_model == "affine":
            gap_open = _parse_int(request.form.get("gap_open"), 5)
            gap_extend = _parse_int(request.form.get("gap_extend"), 1)
            gap_params = {"gap_open": gap_open, "gap_extend": gap_extend}
            context["form"]["gap_open"] = request.form.get("gap_open", "5")
            context["form"]["gap_extend"] = request.form.get("gap_extend", "1")
        else:
            gap_penalty = _parse_int(request.form.get("gap_penalty"), -2)
            gap_params = {"gap_penalty": gap_penalty}
            context["form"]["gap_penalty"] = request.form.get("gap_penalty", "-2")

        # --- run alignment ---
        align_func = needleman_wunsch if alignment_type == "global" else smith_waterman
        try:
            aligned1, aligned2, score = align_func(
                seq1, seq2, scorer, gap_model, **gap_params
            )
        except Exception as e:
            context["error"] = f"Alignment failed: {e}"
            return render_template("index.html", **context)

        # --- produce output ---
        context["summary"] = alignment_summary(aligned1, aligned2, score)
        context["alignment_html"] = format_alignment_colored(
            aligned1, aligned2, mode="html"
        )

    return render_template("index.html", **context)


if __name__ == "__main__":
    app.run(debug=True)
