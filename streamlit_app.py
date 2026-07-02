"""Alignment Explorer — Streamlit Web App
Deployable on Streamlit Community Cloud (free).
"""
import sys
import os
import random
import numpy as np
import streamlit as st

# Make the alignment_explorer package importable
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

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

# ── Page config ────────────────────────────────────────────────────
st.set_page_config(
    page_title="Alignment Explorer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Preset pairs ───────────────────────────────────────────────────
PRESET_PAIRS = {
    "HBB Human vs Mouse DNA": ("HBB Human DNA", "HBB Mouse DNA"),
    "SARS-CoV vs SARS-CoV-2 Spike DNA": ("SARS-CoV Spike DNA", "SARS-CoV-2 Spike DNA"),
    "SARS-CoV vs SARS-CoV-2 Spike Protein": ("SARS-CoV Spike Protein", "SARS-CoV-2 Spike Protein"),
    "GATCCAG example": ("GATCCAG (seq1)", "GATCCAG (seq2)"),
}

# ── Custom CSS ─────────────────────────────────────────────────────
st.markdown("""
<style>
.stApp { background: linear-gradient(180deg, #ecfeff 0%, #f0fdfa 30%, #f5fdfc 60%, #f8fafc 100%); }
h1 { color: #0f172a !important; }
.stButton > button {
    background: linear-gradient(135deg, #14b8a6, #0d9488) !important;
    color: white !important;
    border: none !important;
    font-weight: 700 !important;
    padding: 0.6rem 2rem !important;
    border-radius: 8px !important;
}
.stButton > button:hover {
    background: linear-gradient(135deg, #0d9488, #0f766e) !important;
    box-shadow: 0 4px 14px rgba(13,148,136,0.3) !important;
}
.aln-match { color: #0d9488; font-weight: 700; }
.aln-mism { color: #e11d48; font-weight: 700; }
.aln-gap { color: #94a3b8; }
pre.aln-block {
    background: #ffffff;
    border: 1px solid #ccfbf1;
    border-radius: 12px;
    padding: 20px 24px;
    font-size: 14px;
    line-height: 1.8;
    font-family: "JetBrains Mono", "Fira Code", monospace;
    overflow-x: auto;
    box-shadow: 0 4px 24px rgba(13,148,136,0.08);
}
</style>
""", unsafe_allow_html=True)

# ── Header ─────────────────────────────────────────────────────────
st.title("🧬 Sequence Alignment Explorer")
st.markdown(
    "Needleman-Wunsch (global) & Smith-Waterman (local) alignment "
    "with linear & affine gap penalties. Bioinformatics Lab."
)

# ── Sidebar: Settings ──────────────────────────────────────────────
with st.sidebar:
    st.header("⚙️ Alignment Settings")

    alignment_type = st.radio(
        "Alignment Type",
        ["global", "local"],
        format_func=lambda x: f"Global (Needleman-Wunsch)" if x == "global" else "Local (Smith-Waterman)",
    )

    st.divider()

    gap_model = st.radio(
        "Gap Model",
        ["linear", "affine"],
        format_func=lambda x: "Linear" if x == "linear" else "Affine",
    )

    if gap_model == "linear":
        gap_penalty = st.slider("Gap Penalty", -20, 0, -2)
    else:
        gap_open = st.slider("Gap Open (σ)", 1, 30, 5)
        gap_extend = st.slider("Gap Extend (ε)", 0, 10, 1)

    st.divider()

    scoring = st.selectbox(
        "Scoring Function",
        ["identity", "titv", "blosum62", "pam250"],
        format_func=lambda x: {
            "identity": "Identity (Match/Mismatch)",
            "titv": "Ti/Tv DNA",
            "blosum62": "BLOSUM62 (Protein)",
            "pam250": "PAM250 (Protein)",
        }[x],
    )

    if scoring == "identity":
        match = st.slider("Match Score", 1, 10, 1)
        mismatch = st.slider("Mismatch Score", -10, 0, -1)
    elif scoring == "titv":
        transition = st.slider("Transition Score", -10, 0, -1)
        transversion = st.slider("Transversion Score", -10, 0, -2)

    st.divider()

    run_synonymous = st.checkbox("Run synonymous/non-synonymous analysis", value=False)
    run_significance = st.checkbox("Run statistical significance test", value=False)
    if run_significance:
        num_shuffles = st.slider("Number of Shuffles", 10, 500, 100)
    dark_mode = st.checkbox("Dark mode plots", value=False)

# ── Main: Sequence Input ───────────────────────────────────────────
col1, col2 = st.columns(2)

with col1:
    st.subheader("Sequence 1")
    seq1 = st.text_area(
        "seq1",
        value="",
        placeholder="Enter sequence 1...",
        height=120,
        label_visibility="collapsed",
    )
with col2:
    st.subheader("Sequence 2")
    seq2 = st.text_area(
        "seq2",
        value="",
        placeholder="Enter sequence 2...",
        height=120,
        label_visibility="collapsed",
    )

# Preset selector
preset_choice = st.selectbox(
    "Load Preset",
    ["-- Choose a preset pair --"] + list(PRESET_PAIRS.keys()),
)

if preset_choice != "-- Choose a preset pair --":
    k1, k2 = PRESET_PAIRS[preset_choice]
    # Use session state to update
    st.session_state["preset_seq1"] = PRESET_SEQUENCES[k1]
    st.session_state["preset_seq2"] = PRESET_SEQUENCES[k2]

# Apply preset values if available
if "preset_seq1" in st.session_state and not seq1:
    seq1 = st.session_state["preset_seq1"]
if "preset_seq2" in st.session_state and not seq2:
    seq2 = st.session_state["preset_seq2"]

# Wire preset values into the text areas
if "preset_seq1" in st.session_state:
    del st.session_state["preset_seq1"]
    st.rerun()  # This will fill text areas on next run
if "preset_seq2" in st.session_state:
    del st.session_state["preset_seq2"]
    st.rerun()

col_a, col_b, col_c = st.columns([2, 1, 2])
with col_b:
    run_btn = st.button("▶ Run Alignment", use_container_width=True)

# ── Run Alignment ──────────────────────────────────────────────────
if run_btn:
    if not seq1 or not seq2:
        st.error("Please enter both sequences.")
    elif len(seq1) > 5000 or len(seq2) > 5000:
        st.error("Sequences must be at most 5,000 characters each.")
    else:
        seq1 = seq1.strip().upper()
        seq2 = seq2.strip().upper()

        # Build scorer
        if scoring == "identity":
            scorer_fn = lambda a, b: identity_score(a, b, match=match, mismatch=mismatch)
        elif scoring == "titv":
            scorer_fn = lambda a, b: titv_dna_score(a, b, transition=transition, transversion=transversion)
        elif scoring == "blosum62":
            scorer_fn = blosum62_score
        elif scoring == "pam250":
            scorer_fn = pam250_score
        else:
            scorer_fn = lambda a, b: identity_score(a, b, match=1, mismatch=-1)

        # Gap parameters
        if gap_model == "linear":
            gap_kwargs = {"gap_penalty": gap_penalty}
        else:
            gap_kwargs = {"gap_open": gap_open, "gap_extend": gap_extend}

        # Run alignment
        with st.spinner("Running alignment..."):
            try:
                align_func = needleman_wunsch if alignment_type == "global" else smith_waterman
                al1, al2, score = align_func(seq1, seq2, scorer_fn, gap_model=gap_model, **gap_kwargs)
            except Exception as e:
                st.error(f"Alignment failed: {e}")
                st.stop()

        # ── Results ────────────────────────────────────────────────
        st.divider()
        st.header("📊 Results")

        summary = alignment_summary(al1, al2, score)

        # Metrics cards
        m1, m2, m3, m4 = st.columns(4)
        with m1:
            st.metric("Alignment Score", score)
        with m2:
            pct_id = summary.get("percent_identity", 0)
            st.metric("Percent Identity", f"{pct_id:.2f}%")
        with m3:
            st.metric("Alignment Length", len(al1))
        with m4:
            st.metric("Type", "Global (NW)" if alignment_type == "global" else "Local (SW)")

        # Detailed metrics in expander
        with st.expander("Detailed Metrics", expanded=True):
            mt1, mt2 = st.columns(2)
            with mt1:
                st.markdown("**Alignment Statistics**")
                metrics_data = {
                    "Score": score,
                    "Percent Identity": f"{pct_id:.2f}%",
                    "Alignment Length": len(al1),
                    "Original Length Seq1": summary.get("orig_len1", len(seq1)),
                    "Original Length Seq2": summary.get("orig_len2", len(seq2)),
                    "Matches": summary.get("matches", "N/A"),
                    "Mismatches": summary.get("mismatches", "N/A"),
                    "Gaps in Seq1": summary.get("total_gaps_in_seq1", "N/A"),
                    "Gaps in Seq2": summary.get("total_gaps_in_seq2", "N/A"),
                    "Max Gap Length": summary.get("max_gap_length", "N/A"),
                }
                for k, v in metrics_data.items():
                    st.markdown(f"**{k}:** {v}")
            with mt2:
                st.markdown("**Configuration**")
                st.markdown(f"- **Alignment:** {'Needleman-Wunsch' if alignment_type == 'global' else 'Smith-Waterman'}")
                st.markdown(f"- **Gap Model:** {gap_model.capitalize()}")
                st.markdown(f"- **Scoring:** {scoring.upper()}")
                if scoring == "identity":
                    st.markdown(f"- **Match:** {match}, **Mismatch:** {mismatch}")
                elif scoring == "titv":
                    st.markdown(f"- **Transition:** {transition}, **Transversion:** {transversion}")
                if gap_model == "linear":
                    st.markdown(f"- **Gap Penalty:** {gap_penalty}")
                else:
                    st.markdown(f"- **Gap Open:** {gap_open}, **Gap Extend:** {gap_extend}")

        # ── Alignment Visualization ─────────────────────────────────
        st.subheader("🔬 Alignment Visualization")
        format_mode = "html" if alignment_type == "global" else "html"
        alignment_html = format_alignment_colored(al1, al2, block_width=80, mode="html")
        st.markdown(f'<pre class="aln-block">{alignment_html}</pre>', unsafe_allow_html=True)

        # ── Synonymous / Non-synonymous Analysis ────────────────────
        if run_synonymous:
            st.divider()
            st.subheader("🧬 Synonymous / Non-synonymous Analysis")
            with st.spinner("Analyzing..."):
                try:
                    from alignment_explorer_version_5.app import count_syn_nonsyn
                    syn_result = count_syn_nonsyn(al1, al2)
                    if syn_result:
                        s1, s2, s3 = st.columns(3)
                        with s1:
                            st.metric("Synonymous", syn_result.get("synonymous", 0))
                        with s2:
                            st.metric("Non-synonymous", syn_result.get("nonsynonymous", 0))
                        with s3:
                            dnds = syn_result.get("dN_dS", 0)
                            st.metric("dN/dS", f"{dnds:.4f}")
                        if "details" in syn_result:
                            with st.expander("Codon Details"):
                                for d in syn_result["details"]:
                                    st.markdown(
                                        f"Pos {d.get('pos')}: `{d.get('codon1')}` → `{d.get('codon2')}` "
                                        f"| {d.get('aa1')} → {d.get('aa2')} | "
                                        f"{'Synonymous' if d.get('synonymous') else 'Non-synonymous'}"
                                    )
                except (ImportError, ModuleNotFoundError):
                    st.info("Synonymous analysis not available in web deployment. "
                            "Run the notebook (`alignment_explorer_v5.ipynb`) for full analysis.")

        # ── Statistical Significance ────────────────────────────────
        if run_significance:
            st.divider()
            st.subheader("📈 Statistical Significance")

            progress_bar = st.progress(0)
            status_text = st.empty()

            # Run shuffling
            scores = []
            seq2_list = list(seq2)
            for i in range(num_shuffles):
                random.shuffle(seq2_list)
                shuffled = "".join(seq2_list)
                try:
                    _, _, s = align_func(seq1, shuffled, scorer_fn, gap_model=gap_model, **gap_kwargs)
                    scores.append(s)
                except Exception:
                    continue
                progress_bar.progress((i + 1) / num_shuffles)
                status_text.text(f"Shuffling... {i + 1}/{num_shuffles}")

            if scores:
                arr = np.array(scores)
                mean_score = np.mean(arr)
                std_score = np.std(arr)
                z_score = (score - mean_score) / std_score if std_score > 0 else float("inf")
                p_value = np.sum(arr >= score) / len(arr)

                sig1, sig2, sig3, sig4 = st.columns(4)
                with sig1:
                    st.metric("Observed Score", score)
                with sig2:
                    st.metric("Mean (Shuffled)", f"{mean_score:.1f}")
                with sig3:
                    st.metric("Z-Score", f"{z_score:.2f}")
                with sig4:
                    st.metric("p-value", f"{p_value:.4f}",
                              delta="Significant" if p_value < 0.05 else "Not Significant",
                              delta_color="off")

                # Histogram
                import matplotlib.pyplot as plt
                if dark_mode:
                    plt.style.use('dark_background')
                    fig, ax = plt.subplots(figsize=(10, 4))
                    ax.hist(arr, bins=30, color='#4FC3F7', edgecolor='white', alpha=0.8)
                    ax.axvline(x=score, color='#EF5350', linewidth=2.5, linestyle='--',
                               label=f'Observed = {score}')
                    ax.set_xlabel('Alignment Score', color='#e0e0e0')
                    ax.set_ylabel('Frequency', color='#e0e0e0')
                    ax.set_title('Score Distribution from Shuffled Sequences', color='#e0e0e0', fontweight='bold')
                    ax.legend()
                    ax.tick_params(colors='#e0e0e0')
                else:
                    fig, ax = plt.subplots(figsize=(10, 4))
                    ax.hist(arr, bins=30, color='#4472C4', edgecolor='white', alpha=0.8)
                    ax.axvline(x=score, color='#CC0000', linewidth=2.5, linestyle='--',
                               label=f'Observed = {score}')
                    ax.set_xlabel('Alignment Score')
                    ax.set_ylabel('Frequency')
                    ax.set_title('Score Distribution from Shuffled Sequences', fontweight='bold')
                    ax.legend()

                ax.grid(axis='y', alpha=0.3)
                plt.tight_layout()
                st.pyplot(fig)

                if p_value < 0.05:
                    st.success(f"✅ Result is **statistically significant** (p = {p_value:.4f} < 0.05)")
                else:
                    st.warning(f"⚠️ Result is **not statistically significant** (p = {p_value:.4f})")

                progress_bar.empty()
                status_text.empty()

# ── Footer ─────────────────────────────────────────────────────────
st.divider()
st.caption(
    "Alignment Explorer | Needleman-Wunsch & Smith-Waterman | "
    "BLOSUM62 & PAM250 | Linear & Affine Gaps | "
    "[GitHub](https://github.com/Emma36663/Alignment_App)"
)
