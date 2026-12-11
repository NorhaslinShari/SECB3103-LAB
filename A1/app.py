import glob
import json
import math
import os
import sys
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
from scipy.stats import spearmanr
import streamlit as st

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
A1_DIR = (
    os.path.abspath(os.path.join(BASE_DIR, ".."))
    if os.path.basename(BASE_DIR).lower() == "src"
    else BASE_DIR
)
DATA_DIR = os.path.join(A1_DIR, "data")
SRC_DIR = os.path.join(A1_DIR, "src")

for path in (A1_DIR, SRC_DIR):
    if path not in sys.path:
        sys.path.insert(0, path)

from task2 import build_msa, column_entropy, conservation_score, extract_sequences, sp_score
from task3 import generate_network, get_centralities

MAX_LOG2_20 = math.log2(20)
SEED_PROTEIN = "GSK3B"
SEED_DIGIT = "9"


def latest_file(pattern):
    files = sorted(glob.glob(pattern))
    return files[-1] if files else None


def per_column_conservation(aligned_seqs):
    """Return list of per-column conservation values (log2(20) - entropy) for columns with <= 50% gaps."""
    if not aligned_seqs:
        return []
    aln_len = len(aligned_seqs[0])
    num_seqs = len(aligned_seqs)
    scores = []
    for col_idx in range(aln_len):
        col = [seq[col_idx] for seq in aligned_seqs if col_idx < len(seq)]
        gap_count = sum(1 for ch in col if ch == "-")
        if gap_count / max(num_seqs, 1) > 0.5:
            scores.append(None)
        else:
            ent = column_entropy(col)
            scores.append(round(MAX_LOG2_20 - ent, 4))
    return scores


@st.cache_data
def load_pipeline_data(seed_protein=SEED_PROTEIN):
    net_path = latest_file(os.path.join(DATA_DIR, "network", "network_*.json"))
    prot_path = latest_file(os.path.join(DATA_DIR, "processed", "valid_proteins_*.json"))
    partner_path = latest_file(os.path.join(DATA_DIR, "*", f"{seed_protein}_*.json"))
    t2_path = os.path.join(A1_DIR, "task2_results.csv")
    t3_path = os.path.join(A1_DIR, "task3_centralities.csv")

    network_df = (
        pd.DataFrame(json.load(open(net_path, encoding="utf-8")))
        if net_path
        else pd.DataFrame()
    )
    proteins = json.load(open(prot_path, encoding="utf-8")) if prot_path else []

    graph = generate_network(network_df, all_proteins=proteins or None)

    if t3_path and os.path.exists(t3_path):
        cent_df = pd.read_csv(t3_path, index_col=0)
    else:
        cent_df = get_centralities(graph)

    if t2_path and os.path.exists(t2_path):
        cons_df = pd.read_csv(t2_path)
    else:
        rows = []
        for p in proteins:
            fam_path = latest_file(os.path.join(DATA_DIR, "families", f"{p}_*.json"))
            if fam_path:
                seqs = extract_sequences(json.load(open(fam_path, encoding="utf-8")))
                aln = build_msa(seqs)
                rows.append(
                    {
                        "family": os.path.basename(fam_path),
                        "protein": p,
                        "sp_score": sp_score(aln),
                        "conservation_score": round(conservation_score(aln), 4),
                    }
                )
        cons_df = pd.DataFrame(rows)

    if not cons_df.empty and "protein" not in cons_df.columns:
        if "family" in cons_df.columns:
            cons_df["protein"] = cons_df["family"].astype(str).str.split("_").str[0]
        else:
            cons_df["protein"] = pd.NA

    merged = cent_df.reset_index().rename(
        columns={cent_df.index.name or "index": "protein"}
    )
    if not cons_df.empty:
        available_cols = [
            c for c in ["protein", "sp_score", "conservation_score"] if c in cons_df.columns
        ]
        merged = merged.merge(cons_df[available_cols], on="protein", how="left")

    return network_df, proteins, graph, merged, {
        "network_file": os.path.basename(net_path) if net_path else "N/A",
        "proteins_file": os.path.basename(prot_path) if prot_path else "N/A",
        "partner_file": os.path.basename(partner_path) if partner_path else "N/A",
    }


@st.cache_data
def compute_family_msa(protein_name):
    fam_path = latest_file(os.path.join(DATA_DIR, "families", f"{protein_name}_*.json"))
    if not fam_path:
        return [], [], 0, 0.0
    data = json.load(open(fam_path, encoding="utf-8"))
    species = list(data.keys()) if isinstance(data, dict) else [f"Seq_{i+1}" for i in range(len(data))]
    seqs = extract_sequences(data)
    aln = build_msa(seqs)
    col_scores = per_column_conservation(aln)
    return list(zip(species, aln)), col_scores, sp_score(aln), conservation_score(aln)


def render_task5_page():
    st.title("Are Well-Connected Proteins Well Conserved?")
    st.caption(
        "SECB3103 Assignment 1 — PPI Network Centrality vs. Sequence Conservation"
    )

    st.success(
        f"**Seed Entered:** `{SEED_PROTEIN}` (Selected from matric number last digit `{SEED_DIGIT}`)"
    )

    network_df, proteins, graph, df, meta = load_pipeline_data(SEED_PROTEIN)

    if df.empty or graph.number_of_nodes() == 0:
        st.error("Missing pipeline data files under A1/data or A1/. Run Tasks 1–3 first.")
        return

    # Section 1: Seed & Retrieved PPI Data
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Seed Entered", SEED_PROTEIN)
    m2.metric("Validated Proteins", len(proteins) if proteins else graph.number_of_nodes())
    m3.metric("Network Nodes", graph.number_of_nodes())
    m4.metric("Network Edges", graph.number_of_edges())

    st.caption(
        f"Cached files — Network: `{meta['network_file']}` | "
        f"Proteins: `{meta['proteins_file']}` | Partner snapshot: `{meta['partner_file']}`"
    )
    if proteins:
        st.write("**Selected 21 Proteins **", ", ".join(proteins))

    with st.expander("View Retrieved STRING Sub-Network Interaction Table (score >= 0.7)"):
        if not network_df.empty:
            st.dataframe(network_df, use_container_width=True)
        else:
            st.info("No interaction table JSON found; edges shown in graph were built from available data.")

    # Section 2: Interaction Network & Centrality Measures
    st.subheader("2. Interaction Network & Centrality Measures")
    col_net, col_tbl = st.columns([1, 1.3])

    with col_net:
        fig, ax = plt.subplots(figsize=(5, 4.5))
        pos = nx.spring_layout(graph, seed=42)
        deg_lookup = df.set_index("protein")["degree"].to_dict()
        sizes = [300 + 1200 * float(deg_lookup.get(n, 0.0)) for n in graph.nodes()]
        nx.draw(
            graph,
            pos,
            ax=ax,
            with_labels=True,
            node_size=sizes,
            node_color="#3B82F6",
            font_size=7,
            font_color="white",
            edge_color="#94A3B8",
            width=1.0,
        )
        ax.set_title(f"{SEED_PROTEIN} Sub-Network ({graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges)")
        st.pyplot(fig)

    with col_tbl:
        st.dataframe(df.set_index("protein").round(4), use_container_width=True)
        st.markdown(
            "- **Degree**: Direct interaction partners (local hubs).\n"
            "- **Betweenness**: Shortest-path bridging role between proteins.\n"
            "- **Closeness**: Average proximity/reach to all other network proteins.\n"
            "- **Eigenvector**: Influence from connections to well-connected nodes.\n"
            "- **PageRank**: Recursive importance across network links."
        )

    # Section 3: Sequence Alignment & Conservation
    st.subheader("3. Sequence Alignment & Conservation")
    protein_options = df["protein"].dropna().tolist()
    selected_protein = st.selectbox("Choose a protein family to inspect:", protein_options)
    aligned_rows, col_scores, fam_sp, fam_cons = compute_family_msa(selected_protein)

    c1, c2, c3 = st.columns(3)
    c1.metric("Family SP Score", fam_sp)
    c2.metric("Mean Conservation Score", f"{fam_cons:.4f}")
    c3.metric("Aligned Length (aa/gaps)", len(aligned_rows[0][1]) if aligned_rows else 0)

    if aligned_rows:
        aln_df = pd.DataFrame(aligned_rows, columns=["Species / Entry", "Aligned Sequence"])
        st.dataframe(aln_df, use_container_width=True, hide_index=True)

        valid_cols = [(idx + 1, val) for idx, val in enumerate(col_scores) if val is not None]
        if valid_cols:
            col_df = pd.DataFrame(valid_cols, columns=["Column (1-indexed)", "Conservation (bits)"])
            fig_col, ax_col = plt.subplots(figsize=(7, 2.8))
            ax_col.plot(col_df["Column (1-indexed)"], col_df["Conservation (bits)"], color="#0F3D75", linewidth=1.2)
            ax_col.set_xlabel("Alignment Column (<= 50% gaps)")
            ax_col.set_ylabel("Conservation (bits)")
            ax_col.set_title(f"Per-Column Conservation — {selected_protein}")
            st.pyplot(fig_col)

    # Section 4: Correlation Analysis & Biological Interpretation
    st.subheader("4. Correlation Analysis & Biological Interpretation")
    metrics = ["degree", "betweenness", "closeness", "eigenvector", "pagerank"]
    corr_rows = []
    for m in metrics:
        sub = df[[m, "conservation_score"]].dropna()
        if len(sub) >= 3:
            rho, pval = spearmanr(sub[m], sub["conservation_score"])
            corr_rows.append({
                "Centrality": m.capitalize(),
                "Spearman ρ": round(float(rho), 4),
                "p-value": round(float(pval), 4),
            })

    if corr_rows:
        st.markdown("**Spearman Rank Correlation Across All Five Centralities vs. Conservation Score:**")
        st.dataframe(pd.DataFrame(corr_rows).set_index("Centrality"), use_container_width=True)

    metric = st.selectbox(
        "Select centrality measure for scatter plot:",
        metrics,
    )

    fig2, ax2 = plt.subplots(figsize=(6, 3.8))
    ax2.scatter(df[metric], df["conservation_score"], color="#0F3D75")
    for _, row in df.iterrows():
        if pd.notna(row[metric]) and pd.notna(row["conservation_score"]):
            ax2.annotate(
                row["protein"],
                (row[metric], row["conservation_score"]),
                fontsize=7,
                xytext=(3, 2),
                textcoords="offset points",
            )
    ax2.set_xlabel(metric.capitalize())
    ax2.set_ylabel("Conservation Score")
    ax2.set_title(f"Conservation Score vs. {metric.capitalize()}")
    st.pyplot(fig2)

    st.markdown(
        "**Biological Interpretation (≤ 200 words):**\n"
        "In this 21-protein GSK3B interaction sub-network, higher network centrality does not automatically guarantee "
        "substantially higher sequence conservation across orthologues—Spearman correlations across the five centralities are "
        "weak to moderate and depend on which centrality metric is examined. While core signalling proteins like GSK3B and "
        "CTNNB1 occupy central hub/bridging positions, conservation reflects evolutionary constraint across the selected species "
        "rather than network degree alone. Two reasons this relationship may not hold in general are: (1) **functional "
        "redundancy and paralogy/isoforms**, where related family members or alternative pathways compensate for a protein "
        "even if sequence divergence occurs; and (2) **bias and incompleteness in PPI/orthologue sampling**, because "
        "STRING interaction density reflects study bias and high-confidence thresholds (`>= 0.7`), while filtering to 21 "
        "proteins and specific species can exclude key partners or alter apparent connectivity."
    )


if __name__ == "__main__":
    st.set_page_config(page_title="PPI & Conservation Explorer", layout="wide")
    render_task5_page()