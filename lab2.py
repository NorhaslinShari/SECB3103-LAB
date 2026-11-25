import streamlit as st
import pandas as pd
from Bio import Entrez
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis


# From Lab 1
def retrieve_data(id):
    Entrez.email = "norhaslinshari05@gmail.com"
    handle = Entrez.efetch(db='protein', id=id, rettype='fasta', retmode='text')

    record = SeqIO.read(handle, 'fasta')

    return record

def get_basic_analysis(sequence):
    seq_analysis = ProteinAnalysis(str(sequence))

    length = len(sequence)
    amino_acid_composition = seq_analysis.count_amino_acids()
    molecular_weight = seq_analysis.molecular_weight()
    isoelectric_point = seq_analysis.isoelectric_point()

    return length, amino_acid_composition, molecular_weight, isoelectric_point

# For Lab 2
def global_alignment(seq1, seq2, match, mismatch, gap):

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = [[0 for _ in range(cols)]
              for _ in range(rows)]

    for i in range(rows):
        matrix[i][0] = i * gap

    for j in range(cols):
        matrix[0][j] = j * gap

    for i in range(1, rows):
        for j in range(1, cols):

            if seq1[i - 1] == seq2[j - 1]:
                diag = matrix[i - 1][j - 1] + match
            else:
                diag = matrix[i - 1][j - 1] + mismatch

            up = matrix[i - 1][j] + gap
            left = matrix[i][j - 1] + gap

            matrix[i][j] = max(diag, up, left)

    score = matrix[-1][-1]

    i = len(seq1)
    j = len(seq2)

    align1 = ""
    align2 = ""

    path = [(i, j)]

    while i > 0 or j > 0:

        current = matrix[i][j]

        if i > 0 and j > 0:

            if seq1[i - 1] == seq2[j - 1]:
                expected = matrix[i - 1][j - 1] + match
            else:
                expected = matrix[i - 1][j - 1] + mismatch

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

    return score, align1, align2, matrix, path

def local_alignment(seq1, seq2, match, mismatch, gap):

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = [[0 for _ in range(cols)]
              for _ in range(rows)]

    max_score = 0
    max_i = 0
    max_j = 0

    for i in range(1, rows):
        for j in range(1, cols):

            if seq1[i - 1] == seq2[j - 1]:
                diag = matrix[i - 1][j - 1] + match
            else:
                diag = matrix[i - 1][j - 1] + mismatch

            up = matrix[i - 1][j] + gap
            left = matrix[i][j - 1] + gap

            matrix[i][j] = max(0, diag, up, left)

            if matrix[i][j] > max_score:
                max_score = matrix[i][j]
                max_i = i
                max_j = j

    i = max_i
    j = max_j

    align1 = ""
    align2 = ""

    path = [(i, j)]

    while i > 0 and j > 0 and matrix[i][j] != 0:

        current = matrix[i][j]

        if seq1[i - 1] == seq2[j - 1]:
            expected = matrix[i - 1][j - 1] + match
        else:
            expected = matrix[i - 1][j - 1] + mismatch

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

def create_path_matrix(matrix, path):

    display = []

    for i in range(len(matrix)):
        row = []

        for j in range(len(matrix[0])):

            if (i, j) in path:
                row.append(f"[{matrix[i][j]}]")
            else:
                row.append(str(matrix[i][j]))

        display.append(row)

    return pd.DataFrame(display)

# lab 1 page 
page = st.sidebar.selectbox(
    "Select Module",
    ["Protein Analysis", "Pairwise Alignment"]
)
if page == "Protein Analysis":
    st.title('🧬 Lab 1 - Protein Analysis')

    protein_id = st.text_input('Enter Uniprot ID')
    retrieve = st.button('Retrieve')

    if retrieve:
        if protein_id != "":
            data = retrieve_data(protein_id)
            length, composition, mol_w, pi = get_basic_analysis(data.seq)

            col1, col2 = st.columns([2,1.5])

            with col1:
                st.subheader("Retrieved Protein")

                st.write("Name:", data.name)
                st.write("Description:", data.description)
                st.write("Sequence:", str(data.seq))

            with col2:
                st.subheader('Basic Protein Analysis')

                st.write("Sequence Length:", str(length))
                st.write("Amino Acid Composition:", str(composition))
                st.write("Molecular Weight:", str(mol_w))
                st.write("Isoelectric Point:", str(pi))
        else:
            st.warning('Please enter Uniprot ID')

else:
    st.title("🧬 Lab 2 - Pairwise Sequence Alignment")

    seq1 = st.text_input("Sequence 1").upper()
    seq2 = st.text_input("Sequence 2").upper()

    align_type = st.radio(
        "Alignment Type",
        ["Global", "Local"]
    )

    col1, col2, col3 = st.columns(3)

    with col1:
        match = st.number_input(
            "Match Score",
            value=2
        )

    with col2:
        mismatch = st.number_input(
            "Mismatch Score",
            value=-1
        )

    with col3:
        gap = st.number_input(
            "Gap Penalty",
            value=-2
        )

    run = st.button("Run Alignment")

    if run:

        if seq1 and seq2:

            if align_type == "Global":

                score, a1, a2, matrix, path = \
                    global_alignment(
                        seq1,
                        seq2,
                        match,
                        mismatch,
                        gap
                    )

            else:

                score, a1, a2, matrix, path = \
                    local_alignment(
                        seq1,
                        seq2,
                        match,
                        mismatch,
                        gap
                    )

            st.subheader("Alignment Score")
            st.success(score)

            st.subheader("Aligned Sequences")

            st.text(a1)
            st.text(a2)

            st.subheader("Scoring Matrix")

            st.dataframe(
                pd.DataFrame(matrix),
                use_container_width=True
            )

            st.subheader("Backtrace Path")

            st.dataframe(
                create_path_matrix(matrix, path),
                use_container_width=True
            )

        else:
            st.warning("Please enter both sequences.")
    




