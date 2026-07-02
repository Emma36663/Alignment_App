# Plan: Flask Web App for Alignment Explorer

## Context

The existing `alignment_explorer/` package is a fully functioning Python library for sequence alignment (Needleman-Wunsch, Smith-Waterman, linear/affine gaps). The user wants a local website to run it. All new code goes in `website/` — zero changes to existing files.

## Approach

Use **Flask** — it's Python-based so the web app can directly `import alignment_explorer`, and `visualization.py` already produces HTML output.

## Files to Create

```
website/
├── plan.md                # This file
├── app.py                  # Flask server + routes + helpers
├── templates/
│   └── index.html          # Single-page: form + results
└── static/
    └── style.css           # Minimal styling
```

No other files needed.

## app.py Design

- **Single route**: `GET /` shows the form; `POST /` runs alignment and returns results
- **sys.path setup**: Add parent dir so `alignment_explorer` can be imported
- **Key mappings**:
  - `functools.partial(identity_score, match=m, mismatch=mm)` for identity scorer
  - `functools.partial(titv_dna_score, match=m, transition=ti, transversion=tv)` for Ti/Tv
  - `blosum62_score` / `pam250_score` used directly (no partial needed)
  - `needleman_wunsch(seq1, seq2, scorer, gap_model, **gap_params)` for global
  - `smith_waterman(seq1, seq2, scorer, gap_model, **gap_params)` for local
- **Reuse**: `format_alignment_colored(aligned1, aligned2, mode="html")` for colored output
- **Reuse**: `alignment_summary(aligned1, aligned2, score)` for metrics
- **Preset pairs**: Map human-readable labels to sequence key pairs from `PRESET_SEQUENCES`
- **Validation**: Empty sequences, >5000 chars cutoff, non-integer params

## index.html Design

- Form with: preset selector, textareas for sequences, radio buttons for global/local and linear/affine, scoring function dropdown, dynamic parameter fields
- Results section: colored alignment in `<pre>` with `|safe` filter, metrics summary table
- Minimal JS: toggle parameter visibility based on selections, auto-fill from preset selector

## Verification

1. Run `python website/app.py`
2. Open browser to `http://127.0.0.1:5000`
3. Test: load GATCCAG preset with linear gaps → see two separate gaps
4. Test: load GATCCAG preset with affine gaps → see one long gap (demonstrating the key concept)
5. Test custom sequences, different scoring functions, both alignment types
6. Test error cases: empty sequences, non-numeric params
