import glob
import json
import os
import networkx as nx
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.join(BASE_DIR, "..")

 
def generate_network(dataframe, all_proteins=None):
    """
    Build and return a NetworkX Graph from a STRING interaction DataFrame.
    Optionally ensures all proteins in `all_proteins` are present as nodes.
    """
    graph = nx.Graph()

    if all_proteins:
        for protein in all_proteins:
            graph.add_node(protein)

    if dataframe is None or dataframe.empty:
        return graph

    for _, row in dataframe.iterrows():
        u = str(row.get("preferredName_A", "")).strip()
        v = str(row.get("preferredName_B", "")).strip()

        if not u or not v or u == v:
            continue

        score = row.get("score", 1.0)
        try:
            score = float(score)
        except (TypeError, ValueError):
            score = 1.0

        # Keep the highest score if duplicate pairs appear
        if graph.has_edge(u, v):
            if score > graph[u][v].get("score", 0.0):
                graph[u][v]["score"] = score
                graph[u][v]["weight"] = score
        else:
            graph.add_edge(u, v, score=score, weight=score)

    return graph


def get_centralities(network_graph):
    """
    Compute Degree, Betweenness, Closeness, Eigenvector, and PageRank
    centrality measures for every protein in `network_graph`.
    Returns a pandas DataFrame indexed by protein.
    """
    if network_graph is None or network_graph.number_of_nodes() == 0:
        return pd.DataFrame(
            columns=["degree", "betweenness", "closeness", "eigenvector", "pagerank"]
        )

    degree_c = nx.degree_centrality(network_graph)
    betweenness_c = nx.betweenness_centrality(network_graph, normalized=True)
    closeness_c = nx.closeness_centrality(network_graph)

    try:
        eigenvector_c = nx.eigenvector_centrality(
            network_graph, max_iter=1000, tol=1e-06
        )
    except nx.PowerIterationFailedConvergence:
        eigenvector_c = nx.eigenvector_centrality_numpy(network_graph)

    try:
        pagerank_c = nx.pagerank(network_graph, alpha=0.85)
    except Exception:
        pagerank_c = {node: 0.0 for node in network_graph.nodes()}

    df = pd.DataFrame(
        {
            "protein": list(network_graph.nodes()),
            "degree": [degree_c.get(n, 0.0) for n in network_graph.nodes()],
            "betweenness": [betweenness_c.get(n, 0.0) for n in network_graph.nodes()],
            "closeness": [closeness_c.get(n, 0.0) for n in network_graph.nodes()],
            "eigenvector": [eigenvector_c.get(n, 0.0) for n in network_graph.nodes()],
            "pagerank": [pagerank_c.get(n, 0.0) for n in network_graph.nodes()],
        }
    ).set_index("protein")

    return df


def load_latest_json(pattern):
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No files matching: {pattern}")
    with open(files[-1], "r", encoding="utf-8") as f:
        return json.load(f)


if __name__ == "__main__":
    network_data = load_latest_json(
        os.path.join(PROJECT_DIR, "data", "network", "network_*.json")
    )
    network_df = pd.DataFrame(network_data)

    try:
        valid_proteins = load_latest_json(
            os.path.join(PROJECT_DIR, "data", "processed", "valid_proteins_*.json")
        )
    except FileNotFoundError:
        valid_proteins = None

    G = generate_network(network_df, all_proteins=valid_proteins)
    print(f"Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")

    centralities_df = get_centralities(G)
    print("\nCentrality measures:")
    print(centralities_df.round(4))

    output_csv = os.path.join(PROJECT_DIR, "task3_centralities.csv")
    centralities_df.to_csv(output_csv)
    print(f"\nSaved centralities to {output_csv}")