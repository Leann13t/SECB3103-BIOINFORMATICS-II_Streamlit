"""Streamlit page: Are well-connected proteins well conserved?"""
import html

import matplotlib.pyplot as plt
import networkx as nx
import streamlit as st

from ppi.msa import column_conservation
from ppi.network import MEASURES
from ppi.pipeline import interpret, run_pipeline

SEEDS = ["CDK2", "PCNA", "KRAS", "MAPK1", "CASP3",
         "SOD1", "RAC1", "RAD51", "BCL2", "GSK3B"]  # position = matric digit

MEANING = {
    "Degree": "Many interaction partners (a hub).",
    "Betweenness": "Lies on many shortest paths: a connector between parts of the network.",
    "Closeness": "Few steps from every other protein.",
    "Eigenvector": "Connected to proteins that are themselves well connected.",
    "PageRank": "Important by its own links and by those of its neighbours.",
}

RESIDUE_GROUPS = {"AVLIMFWC": "#9ec5fe", "KR": "#f5a3a3", "DE": "#d9a6e8",
                  "STNQ": "#a8dfa8", "G": "#f8c291", "P": "#f6e58d", "HY": "#9be0e0"}
COLOURS = {aa: colour for group, colour in RESIDUE_GROUPS.items() for aa in group}


def alignment_html(alignment, labels, start, end):
    """Coloured, monospaced view of one window of the alignment."""
    width = max(len(label) for label in labels)
    lines = [" " * width + f"  columns {start + 1}-{end}"]
    for label, row in zip(labels, alignment):
        cells = "".join(
            f'<span style="background:{COLOURS[c]};color:#111">{c}</span>' if c in COLOURS
            else html.escape(c)
            for c in row[start:end])
        lines.append(f"{html.escape(label.ljust(width))}  {cells}")
    return ('<pre style="overflow-x:auto;font-size:13px;line-height:1.4">'
            + "\n".join(lines) + "</pre>")


def draw_network(graph, seed, conservation):
    figure, axis = plt.subplots(figsize=(9, 7))
    position = nx.spring_layout(graph, seed=42, k=0.9)
    nodes = list(graph.nodes)
    nx.draw_networkx_edges(graph, position, ax=axis, alpha=0.25)
    drawn = nx.draw_networkx_nodes(
        graph, position, nodelist=nodes, ax=axis, cmap="viridis",
        node_color=[conservation.loc[n, "Conservation"] for n in nodes],
        node_size=[150 + 40 * graph.degree[n] for n in nodes],
        edgecolors=["red" if n == seed else "white" for n in nodes], linewidths=2)
    for node, (x, y) in position.items():
        axis.text(x, y + 0.07, node, ha="center", fontsize=8)
    figure.colorbar(drawn, ax=axis, label="Conservation (bits)", shrink=0.7)
    axis.set_axis_off()
    return figure


def show_ppi(result):
    graph = result["graph"]
    left, middle, right = st.columns(3)
    left.metric("Nodes", graph.number_of_nodes())
    middle.metric("Edges", graph.number_of_edges())
    right.metric("Data retrieved", result["retrieved"])
    figure = draw_network(graph, result["seed"], result["conservation"])
    st.pyplot(figure)
    plt.close(figure)
    st.caption("Node size: number of partners. Colour: conservation. Red ring: seed.")
    st.subheader("Interactions among the selected proteins (score ≥ 0.7)")
    st.dataframe(result["interactions"], hide_index=True)
    with st.expander(f"All partners of {result['seed']} returned by STRING"):
        st.dataframe(result["partners"], hide_index=True)
    if result["skipped"]:
        st.caption("Skipped (failed the UniProt rule): " + ", ".join(result["skipped"]))


def show_centralities(result):
    table = result["centralities"]
    st.dataframe(table.style.background_gradient(cmap="Blues").format("{:.3f}"))
    measure = st.selectbox("Rank proteins by", MEASURES, key="ppi_rank")
    st.write(MEANING[measure])
    ranked = table[measure].sort_values(ascending=False).reset_index()
    st.bar_chart(ranked, x="Protein", y=measure, sort=False)
    others = ranked[ranked["Protein"] != result["seed"]]
    if not others.empty:
        top = others.iloc[0]
        st.info(f"Highest {measure.lower()} apart from the seed: **{top['Protein']}** "
                f"({top[measure]:.3f}). The seed {result['seed']} is linked to every "
                "protein here because they were chosen as its partners.")


def show_conservation(result):
    gene = st.selectbox("Protein", list(result["families"]), key="ppi_gene")
    family = result["families"][gene]
    alignment = result["alignments"][gene]
    row = result["conservation"].loc[gene]
    left, middle, right = st.columns(3)
    left.metric("Conservation (bits, max 4.32)", f"{row['Conservation']:.3f}")
    middle.metric("Sequences", int(row["Sequences"]))
    right.metric("Sum-of-pairs score", int(row["SP score"]))

    length = len(alignment[0])
    values = column_conservation(alignment)
    st.subheader("Per-column conservation")
    figure, axis = plt.subplots(figsize=(10, 3))
    axis.bar(range(1, length + 1), [float("nan") if v is None else v for v in values],
             width=1.0)
    axis.set_xlim(0.5, length + 0.5)
    axis.set_ylim(0, 4.45)  # fixed scale (maximum is 4.32), so proteins compare fairly
    axis.set_xlabel("Column")
    axis.set_ylabel("Conservation (bits)")
    st.pyplot(figure)
    plt.close(figure)
    st.caption("Columns with more than 50% gaps are left blank and excluded from the mean.")

    st.subheader("Alignment")
    window = 60
    block = st.number_input(f"Block (of {(length - 1) // window + 1})", 1,
                            (length - 1) // window + 1, 1, key=f"ppi_block_{gene}")
    start = (block - 1) * window
    labels = [f"{m['species']} {m['accession']}" for m in family]
    st.html(alignment_html(alignment, labels, start, min(start + window, length)))
    fasta = "".join(f">{m['accession']} {m['species']} {gene}\n{seq}\n"
                    for m, seq in zip(family, alignment))
    st.download_button("Download alignment (FASTA)", fasta, f"{gene}_msa.fasta")


def show_analysis(result):
    measure = st.selectbox("Centrality measure", MEASURES, key="ppi_scatter")
    merged = result["conservation"][["Conservation", "Sequences"]].join(result["centralities"])
    figure, axis = plt.subplots(figsize=(8, 5))
    points = axis.scatter(merged[measure], merged["Conservation"],
                          c=merged["Sequences"], cmap="plasma", s=60)
    for name, row in merged.iterrows():
        axis.annotate(name, (row[measure], row["Conservation"]), fontsize=8,
                      xytext=(3, 3), textcoords="offset points")
    axis.set_xlabel(f"{measure} centrality")
    axis.set_ylabel("Conservation (bits)")
    figure.colorbar(points, ax=axis, label="Sequences in family")
    st.pyplot(figure)
    plt.close(figure)

    st.subheader("Spearman correlation with conservation")
    st.dataframe(result["correlations"].style.format(
        {"Spearman rho": "{:.3f}", "p-value": "{:.3g}"}))
    st.subheader("Answer to the biologist")
    st.markdown(interpret(result["correlations"]))
    with st.expander("Species in each family"):
        st.dataframe(result["conservation"])


def render():
    st.title("Are well-connected proteins well conserved?")
    seed = st.selectbox("Seed protein (last digit of matric number)", SEEDS,
                        index=SEEDS.index("RAD51"),
                        format_func=lambda g: f"{SEEDS.index(g)} - {g}", key="ppi_seed")
    if st.button("Retrieve and analyse", type="primary", key="ppi_run"):
        with st.status("Running pipeline...", expanded=False) as status:
            try:
                st.session_state["ppi_result"] = run_pipeline(
                    seed, progress=lambda text: status.update(label=text))
                status.update(label="Done", state="complete")
            except Exception as error:  # show network or data problems on the page
                st.session_state.pop("ppi_result", None)
                status.update(label="Failed", state="error")
                st.error(f"{type(error).__name__}: {error}")

    result = st.session_state.get("ppi_result")
    if result is None or result["seed"] != seed:
        st.info("Choose a seed and press the button. The first run downloads data and "
                "aligns sequences; later runs read from the local cache.")
        return
    if len(result["families"]) < 21:
        st.warning(f"Only {len(result['families'])} proteins qualified (21 expected).")

    tabs = st.tabs(["PPI data", "Centrality", "Conservation", "Analysis"])
    for tab, show in zip(tabs, [show_ppi, show_centralities, show_conservation, show_analysis]):
        with tab:
            show(result)


render()