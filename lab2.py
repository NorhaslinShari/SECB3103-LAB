import os
import sys
from html import escape

import pandas as pd
import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

from A1.app import render_task5_page
from Lab3.tab1 import render_genome_tab
from Lab3.tab2 import render_matching_tab
from Lab3.tab3 import render_report_tab

st.set_page_config(page_title="SECB3103 Course App", layout="wide")

PAGES = [
    "Protein Analysis",
    "Pairwise Alignment",
    "Sequence Matching",
    "Assignment 1: PPI & Conservation",
]


CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@400;500;700&display=swap');

h2, h3, p, label, button, input { font-family: 'IBM Plex Sans', sans-serif; }
.block-container { max-width: 1150px; padding-top: 3.5rem; }

[data-testid="stSidebar"] { background: #0B3B47; }
[data-testid="stSidebar"] h1,
[data-testid="stSidebar"] label p { color: #FFFFFF; }

[data-testid="stMetric"] {
    background: rgba(15, 118, 110, .08); border: 1px solid rgba(15, 118, 110, .3);
    border-radius: 12px; padding: .9rem 1rem;
}
.stButton button { border-radius: 8px; padding: .5rem 1.6rem; font-weight: 600; }
.stButton button[kind="primary"] { background: #0F766E; border-color: #0F766E; color: #FFFFFF; }
.stTabs [data-baseweb="tab"] { padding: .5rem 1.2rem; }

.aln {
    background: #FFFFFF; color: #16323A; border: 1px solid #D5E3E6; border-radius: 12px;
    padding: 1rem; overflow-x: auto; margin-bottom: 1rem;
    font-family: 'IBM Plex Mono', monospace; line-height: 1.6;
}
.aln-block { white-space: nowrap; margin-bottom: .9rem; }
.aln span { display: inline-block; width: 1.4em; text-align: center; }
.aln .m { background: #BFE8D4; }
.aln .x { background: #FCE3A8; }
.aln .g { background: #F6C6C2; }
</style>
"""


def alignment_view(a1: str, a2: str, width: int = 50) -> None:
    """Colour each column: match, mismatch or gap."""
    kinds = ["g" if "-" in (x, y) else "m" if x == y else "x" for x, y in zip(a1, a2)]

    def row(seq: str, start: int) -> str:
        return "".join(
            f'<span class="{k}">{escape(c)}</span>'
            for c, k in zip(seq[start:start + width], kinds[start:start + width])
        )

    blocks = "".join(
        f'<div class="aln-block">{row(a1, i)}<br>{row(a2, i)}</div>'
        for i in range(0, len(a1), width)
    )
    st.markdown(f'<div class="aln">{blocks}</div>', unsafe_allow_html=True)

    c1, c2, c3 = st.columns(3)
    c1.metric("Matches", kinds.count("m"))
    c2.metric("Mismatches", kinds.count("x"))
    c3.metric("Gaps", kinds.count("g"))


# Lab 1 · Protein Analysis
def retrieve_data(protein_id: str):
    Entrez.email = "norhaslinshari05@gmail.com"
    with Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text") as handle:
        return SeqIO.read(handle, "fasta")


def get_basic_analysis(sequence):
    seq_analysis = ProteinAnalysis(str(sequence))
    return (
        len(sequence),
        seq_analysis.count_amino_acids(),
        seq_analysis.molecular_weight(),
        seq_analysis.isoelectric_point(),
    )


def render_protein_analysis_page() -> None:
    st.title("Lab 1 · Protein Analysis")

    protein_id = st.text_input("Enter UniProt / NCBI Protein ID").strip()
    if not st.button("Retrieve", type="primary"):
        return

    if not protein_id:
        st.warning("Please enter a protein ID.")
        return

    with st.spinner("Fetching protein record..."):
        data = retrieve_data(protein_id)
        length, composition, mol_w, pi = get_basic_analysis(data.seq)

    col1, col2 = st.columns([2, 1.5])

    with col1:
        st.subheader("Retrieved Protein")
        st.write("**Name:**", data.name)
        st.write("**Description:**", data.description)
        st.code(str(data.seq), language="text")

    with col2:
        st.subheader("Basic Protein Analysis")
        m1, m2 = st.columns(2)
        m1.metric("Length (aa)", f"{length:,}")
        m2.metric("Molecular Weight", f"{mol_w:,.2f}")
        st.metric("Isoelectric Point (pI)", f"{pi:.2f}")
        st.bar_chart(pd.Series(composition, name="Count"), color="#0F766E")



# Lab 2 · Pairwise Sequence Alignment
def global_alignment(seq1: str, seq2: str, match: int, mismatch: int, gap: int):
    rows, cols = len(seq1) + 1, len(seq2) + 1
    matrix = [[0] * cols for _ in range(rows)]

    for i in range(rows):
        matrix[i][0] = i * gap
    for j in range(cols):
        matrix[0][j] = j * gap

    for i in range(1, rows):
        for j in range(1, cols):
            diag = matrix[i - 1][j - 1] + (match if seq1[i - 1] == seq2[j - 1] else mismatch)
            matrix[i][j] = max(diag, matrix[i - 1][j] + gap, matrix[i][j - 1] + gap)

    i, j = len(seq1), len(seq2)
    align1, align2 = "", ""
    path = [(i, j)]

    while i > 0 or j > 0:
        current = matrix[i][j]
        if i > 0 and j > 0:
            expected = matrix[i - 1][j - 1] + (match if seq1[i - 1] == seq2[j - 1] else mismatch)
            if current == expected:
                align1 = seq1[i - 1] + align1
                align2 = seq2[j - 1] + align2
                i -= 1
                j -= 1
                path.append((i, j))
                continue

        if i > 0 and current == matrix[i - 1][j] + gap:
            align1 = seq1[i - 1] + align1
            align2 = "-" + align2
            i -= 1
        else:
            align1 = "-" + align1
            align2 = seq2[j - 1] + align2
            j -= 1
        path.append((i, j))

    return matrix[-1][-1], align1, align2, matrix, path


def local_alignment(seq1: str, seq2: str, match: int, mismatch: int, gap: int):
    rows, cols = len(seq1) + 1, len(seq2) + 1
    matrix = [[0] * cols for _ in range(rows)]
    max_score = max_i = max_j = 0

    for i in range(1, rows):
        for j in range(1, cols):
            diag = matrix[i - 1][j - 1] + (match if seq1[i - 1] == seq2[j - 1] else mismatch)
            score = max(0, diag, matrix[i - 1][j] + gap, matrix[i][j - 1] + gap)
            matrix[i][j] = score
            if score > max_score:
                max_score, max_i, max_j = score, i, j

    i, j = max_i, max_j
    align1, align2 = "", ""
    path = [(i, j)]

    while i > 0 and j > 0 and matrix[i][j] != 0:
        current = matrix[i][j]
        expected = matrix[i - 1][j - 1] + (match if seq1[i - 1] == seq2[j - 1] else mismatch)
        if current == expected:
            align1 = seq1[i - 1] + align1
            align2 = seq2[j - 1] + align2
            i -= 1
            j -= 1
        elif current == matrix[i - 1][j] + gap:
            align1 = seq1[i - 1] + align1
            align2 = "-" + align2
            i -= 1
        else:
            align1 = "-" + align1
            align2 = seq2[j - 1] + align2
            j -= 1
        path.append((i, j))

    return max_score, align1, align2, matrix, path


def create_path_matrix(matrix, path) -> pd.DataFrame:
    path_set = set(path)
    display = [
        [f"[{val}]" if (i, j) in path_set else str(val) for j, val in enumerate(row)]
        for i, row in enumerate(matrix)
    ]
    return pd.DataFrame(display)


def render_pairwise_alignment_page() -> None:
    st.title("Lab 2 · Pairwise Sequence Alignment")

    left, right = st.columns(2)
    seq1 = left.text_input("Sequence 1").strip().upper()
    seq2 = right.text_input("Sequence 2").strip().upper()
    align_type = st.radio("Alignment Type", ["Global", "Local"], horizontal=True)

    c1, c2, c3 = st.columns(3)
    match = c1.number_input("Match Score", value=2)
    mismatch = c2.number_input("Mismatch Score", value=-1)
    gap = c3.number_input("Gap Penalty", value=-2)

    if not st.button("Run Alignment", type="primary"):
        return

    if not seq1 or not seq2:
        st.warning("Please enter both sequences.")
        return

    align_fn = global_alignment if align_type == "Global" else local_alignment
    score, a1, a2, matrix, path = align_fn(seq1, seq2, match, mismatch, gap)

    st.metric("Alignment Score", score)
    st.subheader("Aligned Sequences")
    alignment_view(a1, a2)

    t_mat, t_path = st.tabs(["Scoring Matrix", "Backtrace Path"])
    with t_mat:
        st.dataframe(pd.DataFrame(matrix), use_container_width=True)
    with t_path:
        st.dataframe(create_path_matrix(matrix, path), use_container_width=True)


# Lab 3 · Sequence Matching
def render_sequence_matching_page() -> None:
    st.title("Lab 3 · Sequence Matching")
    tab1, tab2, tab3 = st.tabs(["Genome", "Matching", "Report"])

    with tab1:
        render_genome_tab()
    with tab2:
        render_matching_tab()
    with tab3:
        render_report_tab()



# Main Navigation
st.markdown(CSS, unsafe_allow_html=True)
st.sidebar.title("SECB3103")
page = st.sidebar.selectbox("Select Module", PAGES)

if page == "Protein Analysis":
    render_protein_analysis_page()
elif page == "Pairwise Alignment":
    render_pairwise_alignment_page()
elif page == "Sequence Matching":
    render_sequence_matching_page()
elif page == "Assignment 1: PPI & Conservation":
    render_task5_page()