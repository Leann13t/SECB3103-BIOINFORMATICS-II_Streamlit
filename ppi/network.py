"""Task 3: network and centralities."""
import networkx as nx
import pandas as pd

MEASURES = ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]


def generate_network(dataframe):
    """Undirected graph with one edge per interaction (score kept as an attribute)."""
    graph = nx.Graph()
    for a, b, score in zip(dataframe["preferredName_A"],
                           dataframe["preferredName_B"], dataframe["score"]):
        if a != b:
            graph.add_edge(a, b, score=float(score))
    return graph


def get_centralities(network_graph):
    """The five measures for every protein (unweighted: each edge passed the cut-off)."""
    results = {
        "Degree": nx.degree_centrality(network_graph),
        "Betweenness": nx.betweenness_centrality(network_graph),
        "Closeness": nx.closeness_centrality(network_graph),
        "Eigenvector": nx.eigenvector_centrality(network_graph, max_iter=1000),
        "PageRank": nx.pagerank(network_graph, weight=None),
    }
    table = pd.DataFrame(results)[MEASURES]
    table.index.name = "Protein"
    return table.sort_values("Degree", ascending=False, kind="stable")
