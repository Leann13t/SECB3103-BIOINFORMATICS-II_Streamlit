"""Task 1: retrieve data from STRING and UniProt, with an on-disk cache."""
import hashlib
import json
import time
from datetime import date
from pathlib import Path

import pandas as pd
import requests

CACHE_DIR = Path(__file__).resolve().parent.parent / "ppi_cache"
STRING_API = "https://string-db.org/api/json/"
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"
CALLER = "secb3103_assignment1"
HUMAN = 9606
MIN_SCORE = 0.7
MIN_SPECIES = 3
MAX_HUMAN_LENGTH = 1000
N_PARTNERS = 20

SPECIES = {
    9606: "Human",
    10090: "Mouse",
    10116: "Rat",
    9913: "Bovine",
    9031: "Chicken",
    8355: "African clawed frog",
    7955: "Zebrafish",
    7227: "Fruit fly",
}

SCORE_COLUMNS = ["preferredName_A", "preferredName_B", "score", "escore", "dscore",
                 "tscore", "ascore", "pscore", "nscore", "fscore",
                 "stringId_A", "stringId_B"]


def cached_get(url, params):
    """GET a JSON response. A saved copy is used if there is one (works offline)."""
    key = hashlib.sha256(json.dumps([url, params], sort_keys=True).encode()).hexdigest()[:20]
    path = CACHE_DIR / "responses" / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))

    time.sleep(1)  # STRING asks for one second between requests
    response = requests.get(url, params=params, timeout=60)
    response.raise_for_status()
    record = {"url": url, "params": params,
              "retrieved": date.today().isoformat(), "data": response.json()}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record), encoding="utf-8")
    return record


def _interaction_table(rows):
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(columns=SCORE_COLUMNS)
    return df[[c for c in SCORE_COLUMNS if c in df.columns]]


def retrieve_ppi_string(target_protein):
    """Human partners of target_protein with combined score >= 0.7, highest first."""
    record = cached_get(STRING_API + "interaction_partners", {
        "identifiers": target_protein, "species": HUMAN,
        "required_score": int(MIN_SCORE * 1000), "limit": 500,
        "caller_identity": CALLER})
    df = _interaction_table(record["data"])
    if not df.empty:
        df = df[df["score"] >= MIN_SCORE]
        # A stable sort keeps STRING's own order among equal scores.
        df = df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)
    df.attrs["retrieved"] = record["retrieved"]
    return df


def retrieve_network(proteins):
    """All interactions among the given proteins at the same cut-off."""
    record = cached_get(STRING_API + "network", {
        "identifiers": "\r".join(proteins),  # sent as %0D
        "species": HUMAN, "required_score": int(MIN_SCORE * 1000),
        "caller_identity": CALLER})
    df = _interaction_table(record["data"])
    if not df.empty:
        wanted = {p.upper() for p in proteins}
        keep = (df["preferredName_A"].str.upper().isin(wanted)
                & df["preferredName_B"].str.upper().isin(wanted)
                & (df["score"] >= MIN_SCORE))
        df = df[keep]
        pair = df.apply(lambda r: tuple(sorted((r["preferredName_A"], r["preferredName_B"]))), axis=1)
        df = df[~pair.duplicated()].sort_values("score", ascending=False, kind="stable")
        df = df.reset_index(drop=True)
    df.attrs["retrieved"] = record["retrieved"]
    return df


def retrieve_family(gene):
    """Reviewed UniProt sequences with this gene name, at most one per species.

    Returns a list of dicts ordered as in SPECIES (human first).
    If a species has several matching entries, the longest one is kept.
    """
    organisms = " OR ".join(f"organism_id:{t}" for t in SPECIES)
    record = cached_get(UNIPROT_API, {
        "query": f'gene_exact:"{gene}" AND reviewed:true AND ({organisms})',
        "fields": "accession,gene_names,organism_id,sequence",
        "format": "json", "size": 100})
    best = {}
    for entry in record["data"].get("results", []):
        taxon = entry["organism"]["taxonId"]
        # gene_exact also matches synonyms, so check the primary gene name.
        names = [g["geneName"]["value"].upper() for g in entry.get("genes", []) if "geneName" in g]
        if taxon not in SPECIES or gene.upper() not in names:
            continue
        member = {"species": SPECIES[taxon], "taxon": taxon,
                  "accession": entry["primaryAccession"],
                  "sequence": entry["sequence"]["value"],
                  "retrieved": record["retrieved"]}
        old = best.get(taxon)
        if old is None or len(member["sequence"]) > len(old["sequence"]):
            best[taxon] = member
    return [best[t] for t in SPECIES if t in best]


def qualifies(family):
    """Task 1 rule: >= 3 species, including a human sequence of <= 1000 residues."""
    human = [m for m in family if m["taxon"] == HUMAN]
    return (len(family) >= MIN_SPECIES and bool(human)
            and len(human[0]["sequence"]) <= MAX_HUMAN_LENGTH)


def select_proteins(seed, partners, progress=lambda text: None):
    """Seed plus the first 20 qualifying partners.

    Returns (families {gene: members}, skipped gene names).
    """
    progress(f"UniProt: {seed} (seed)")
    families = {seed: retrieve_family(seed)}
    if len(families[seed]) < 2:
        raise ValueError(f"{seed} has fewer than 2 reviewed sequences; it cannot be aligned.")
    skipped = []
    for _, row in partners.iterrows():
        if len(families) == N_PARTNERS + 1:
            break
        names = [row["preferredName_A"], row["preferredName_B"]]
        gene = names[1] if names[0].upper() == seed.upper() else names[0]
        if gene in families or gene in skipped:
            continue
        progress(f"UniProt: {gene} ({len(families) - 1}/{N_PARTNERS} partners kept)")
        family = retrieve_family(gene)
        if qualifies(family):
            families[gene] = family
        else:
            skipped.append(gene)
    return families, skipped
