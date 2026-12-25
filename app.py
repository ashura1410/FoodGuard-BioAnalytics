import io
import pandas as pd
import plotly.express as px
import streamlit as st
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.SeqUtils.ProtParam import ProteinAnalysis

try:
    from src.scorer import screen_sequence
    HAS_SCORER = True
except Exception:
    screen_sequence = None
    HAS_SCORER = False

st.set_page_config(page_title="FoodGuard BioAnalytics", layout="wide")
st.title("FoodGuard-BioAnalytics: In-Silico Allergen & FSSAI Compliance Screener")
st.markdown("**Bioinformatics • Food Safety (FSSAI / FAO-WHO Codex) • Data Analytics**")

# Local alignment fallback (quick screening, not full BLASTp)
aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 2
aligner.mismatch_score = -1


def _fallback_analyze_protein(seq_record, ref_records):
    seq_str = str(seq_record.seq).upper()
    clean_seq = "".join(aa for aa in seq_str if aa in "ACDEFGHIKLMNPQRSTVWY")
    analysed_seq = ProteinAnalysis(clean_seq) if clean_seq else None

    mol_weight = round(analysed_seq.molecular_weight() / 1000, 2) if analysed_seq else 0.0
    isoelectric_pt = round(analysed_seq.isoelectric_point(), 2) if analysed_seq else 0.0
    gravy = round(analysed_seq.gravy(), 3) if analysed_seq else 0.0

    best_match = "None"
    max_identity = 0.0

    for ref in ref_records:
        ref_str = str(ref.seq).upper()
        alignments = aligner.align(seq_str, ref_str)
        if alignments:
            top_aln = alignments[0]
            matches = sum(a == b for a, b in zip(top_aln[0], top_aln[1]))
            identity = round((matches / max(len(ref_str), 1)) * 100, 2)
            if identity > max_identity:
                max_identity = identity
                best_match = ref.id

    if max_identity >= 35.0:
        risk_status = "HIGH RISK (Allergen Match)"
        fssai_action = "Mandatory Bold Allergen Labelling (FSSAI Reg 2020)"
    elif max_identity >= 20.0:
        risk_status = "MODERATE (Cross-Reactivity Check)"
        fssai_action = "In-Vitro ELISA / Pepsin Digestibility Assay Required"
    else:
        risk_status = "SAFE (No Significant Homology)"
        fssai_action = "Cleared for Standard Formulation"

    return {
        "Sample_ID": seq_record.id,
        "Length_aa": len(seq_str),
        "Mol_Weight_kDa": mol_weight,
        "Isoelectric_Point_pI": isoelectric_pt,
        "Hydrophobicity_GRAVY": gravy,
        "Closest_Allergen_Match": best_match,
        "Sequence_Identity_%": max_identity,
        "Risk_Classification": risk_status,
        "FSSAI_Regulatory_Action": fssai_action,
    }


def analyze_protein(seq_record, ref_records):
    if HAS_SCORER and callable(screen_sequence):
        try:
            res = screen_sequence(seq_record, ref_records)
            if isinstance(res, dict) and "Sample_ID" in res:
                return res
        except Exception:
            pass
    return _fallback_analyze_protein(seq_record, ref_records)


@st.cache_data(show_spinner=False)
def load_records_from_bytes(raw_bytes: bytes):
    return list(SeqIO.parse(io.StringIO(raw_bytes.decode("utf-8")), "fasta"))


@st.cache_data(show_spinner=False)
def load_records_from_path(path: str):
    return list(SeqIO.parse(path, "fasta"))


st.sidebar.header("1. Upload FASTA Sequences")
ref_file = st.sidebar.file_uploader("Upload Reference Allergens (.fasta)", type=["fasta", "fa"])
sample_file = st.sidebar.file_uploader("Upload Test Food Ingredients (.fasta)", type=["fasta", "fa"])

if ref_file and sample_file:
    ref_records = load_records_from_bytes(ref_file.getvalue())
    sample_records = load_records_from_bytes(sample_file.getvalue())
else:
    st.sidebar.info("Using built-in sample datasets. Upload custom .fasta files above to test new sequences.")
    ref_records = load_records_from_path("data/reference_allergens.fasta")
    sample_records = load_records_from_path("data/sample_ingredients.fasta")

results = [analyze_protein(sample, ref_records) for sample in sample_records]
df = pd.DataFrame(results)

col1, col2, col3 = st.columns(3)
col1.metric("Samples", len(df))
col2.metric("High flags", int(df["Risk_Classification"].str.contains("HIGH RISK").sum()))
col3.metric("Low / clear", int(df["Risk_Classification"].str.contains("SAFE").sum()))

chart_col1, chart_col2 = st.columns(2)
with chart_col1:
    fig_bar = px.bar(
        df,
        x="Sample_ID",
        y="Sequence_Identity_%",
        color="Risk_Classification",
        title="Identity vs 35% cutoff",
        color_discrete_map={
            "HIGH RISK (Allergen Match)": "#EF553B",
            "MODERATE (Cross-Reactivity Check)": "#FFA15A",
            "SAFE (No Significant Homology)": "#00CC96",
        },
    )
    fig_bar.add_hline(y=35.0, line_dash="dash", line_color="red", annotation_text="35%")
    fig_bar.update_xaxes(tickangle=-25)
    fig_bar.update_layout(height=420, margin=dict(b=90))
    st.plotly_chart(fig_bar, width="stretch")

with chart_col2:
    fig_scatter = px.scatter(
        df,
        x="Mol_Weight_kDa",
        y="Isoelectric_Point_pI",
        size="Length_aa",
        color="Risk_Classification",
        hover_name="Sample_ID",
        title="MW vs pI",
    )
    fig_scatter.update_layout(height=420, margin=dict(b=70))
    st.plotly_chart(fig_scatter, width="stretch")

st.subheader("Results table")
st.dataframe(df, width="stretch")

csv_data = df.to_csv(index=False).encode("utf-8")
st.download_button(
    label="Download CSV",
    data=csv_data,
    file_name="screening_results.csv",
    mime="text/csv",
)
