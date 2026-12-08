"""Seed protein -> data, alignments, network, centralities, correlations."""
import pandas as pd
from scipy.stats import spearmanr

from . import data, msa, network


def run_pipeline(seed, progress=lambda text: None):
    progress(f"STRING: partners of {seed}")
    partners = data.retrieve_ppi_string(seed)
    if partners.empty:
        raise ValueError(f"STRING returned no partners for {seed} at score >= {data.MIN_SCORE}.")
    families, skipped = data.select_proteins(seed, partners, progress)
    proteins = list(families)

    progress("STRING: interactions among the selected proteins")
    interactions = data.retrieve_network(proteins)

    alignments, rows = {}, []
    for number, (gene, family) in enumerate(families.items(), 1):
        progress(f"Aligning {gene} ({number}/{len(families)})")
        alignment = msa.cached_msa([m["sequence"] for m in family])
        alignments[gene] = alignment
        rows.append({"Protein": gene,
                     "Conservation": msa.conservation_score(alignment),
                     "Sequences": len(family),
                     "Species": ", ".join(m["species"] for m in family),
                     "Alignment length": len(alignment[0]),
                     "SP score": msa.sp_score(alignment)})
    conservation = pd.DataFrame(rows).set_index("Protein")

    graph = network.generate_network(interactions)
    graph.add_nodes_from(proteins)
    centralities = network.get_centralities(graph)

    return {"seed": seed, "partners": partners, "skipped": skipped,
            "families": families, "interactions": interactions,
            "alignments": alignments, "conservation": conservation,
            "graph": graph, "centralities": centralities,
            "correlations": correlate(conservation, centralities),
            "retrieved": partners.attrs.get("retrieved", "unknown")}


def correlate(conservation, centralities):
    """Spearman correlation of conservation against each centrality measure."""
    merged = conservation[["Conservation"]].join(centralities).dropna()
    rows = []
    for measure in network.MEASURES:
        rho, p = spearmanr(merged[measure], merged["Conservation"])
        rows.append({"Measure": measure, "Spearman rho": float(rho),
                     "p-value": float(p), "n": len(merged)})
    return pd.DataFrame(rows).set_index("Measure")


def interpret(correlations):
    """A short answer built from the computed numbers (under 200 words)."""
    rho = correlations["Spearman rho"]
    n = int(correlations["n"].iloc[0])
    significant = correlations[correlations["p-value"] < 0.05]
    span = f"Spearman rho ranges from {rho.min():.2f} to {rho.max():.2f} (n = {n})"
    if significant.empty:
        answer = (f"**No clear evidence.** {span}, and none of the five measures reaches p < 0.05. "
                  "In this network, better-connected proteins are not demonstrably more conserved.")
    else:
        up = [m for m, r in significant["Spearman rho"].items() if r > 0]
        down = [m for m, r in significant["Spearman rho"].items() if r < 0]
        found = []
        if up:
            found.append(f"more central proteins tend to be **more** conserved by {', '.join(up)}")
        if down:
            found.append(f"more central proteins tend to be **less** conserved by {', '.join(down)}")
        strength = "For all five measures" if len(significant) == 5 else f"For {len(significant)} of five measures"
        answer = f"**{strength} there is an association** (p < 0.05): {'; '.join(found)}. {span}."
    reasons = (
        "Why this may not hold in general:\n"
        "1. **Selection bias.** All proteins are high-confidence partners of one seed, so the seed "
        "is a hub by construction and 21 related proteins do not represent the whole interactome.\n"
        "2. **Unequal families.** Each family has a different set of species. A mammals-only family "
        "looks more conserved than one that includes fish or fly, whatever its connectivity.")
    return f"{answer}\n\n{reasons}"
