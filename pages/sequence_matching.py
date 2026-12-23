"""Streamlit page: match sequencing reads to a genome (naive and Boyer-Moore)."""
import html

import pandas as pd
import streamlit as st

from matching.core import (ALGORITHMS, boyer_moore, fetch_genome, gc_content,
                           match_reads, naive, read_fastq, revcomp, summarise)

SAMPLES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}
OTHER = "Other accession…"
FLANK = 20  # genome bases shown on each side of a match


@st.cache_data(show_spinner=False)
def cached_genome(accession):
    return fetch_genome(accession)


# ---------------------------------------------------------------- Tab 1
def genome_tab():
    choice = st.radio("Genome", list(SAMPLES) + [OTHER], horizontal=True)
    if choice == OTHER:
        accession = st.text_input("NCBI nucleotide accession", placeholder="e.g. NC_045512.2")
    else:
        accession = SAMPLES[choice]

    if st.button("Retrieve genome", type="primary"):
        with st.spinner(f"Downloading {accession} from NCBI…"):
            try:
                description, sequence = cached_genome(accession.strip())
            except ValueError as error:
                st.error(str(error))
            else:
                st.session_state["genome"] = {"accession": accession.strip(),
                                              "description": description,
                                              "sequence": sequence}
                st.session_state.pop("matching", None)  # old results no longer apply

    genome = st.session_state.get("genome")
    if not genome:
        st.info("Choose a genome and press **Retrieve genome**.")
        return
    seq = genome["sequence"]
    st.subheader(genome["description"])
    c1, c2, c3 = st.columns(3)
    c1.metric("Accession", genome["accession"])
    c2.metric("Length (bases)", f"{len(seq):,}")
    c3.metric("GC content", f"{gc_content(seq):.2f}%")
    with st.expander("First 500 bases"):
        st.code(seq[:500], language=None, wrap_lines=True)


# ---------------------------------------------------------------- Tab 2
def match_view(genome, read, offset, strand):
    """The read drawn under the part of the genome it matches."""
    pattern = read if strand == "forward" else revcomp(read)
    start = max(0, offset - FLANK)
    end = min(len(genome), offset + len(pattern) + FLANK)
    label_g = f"genome {start + 1:>7}"
    label_r = "read" if strand == "forward" else "revcomp(read)"
    width = max(len(label_g), len(label_r))
    lead = offset - start
    cells = (genome[start:offset]
             + f'<span style="background:#a8dfa8">{genome[offset:offset + len(pattern)]}</span>'
             + genome[offset + len(pattern):end])
    bars = " " * lead + "|" * len(pattern)
    lines = [f"{label_g.ljust(width)}  {cells}",
             f"{'':{width}}  {bars}",
             f"{label_r.ljust(width)}  {' ' * lead}{html.escape(pattern)}"]
    return ('<pre style="overflow-x:auto;font-size:13px;line-height:1.4">'
            + "\n".join(lines) + "</pre>")


def results_table(rows):
    return pd.DataFrame({
        "Read": [r["name"] for r in rows],
        "Matches": ["yes" if r["matches"] else "no" for r in rows],
        "Count": [r["count"] for r in rows],
        "Strand": [r["strand"] for r in rows],
        "Forward offsets": [", ".join(map(str, r["forward offsets"])) for r in rows],
        "Reverse offsets": [", ".join(map(str, r["reverse offsets"])) for r in rows],
    })


def show_result(algorithm, rows, seconds):
    s = summarise(rows)
    st.markdown(f"#### {algorithm}")
    c1, c2 = st.columns(2)
    c1.metric("Execution time", f"{seconds:.3f} s")
    c2.metric("Reads matched", f"{s['matched']} / {s['total']}")
    st.dataframe(results_table(rows), hide_index=True, height=300)


def matching_tab():
    genome = st.session_state.get("genome")
    if not genome:
        st.warning("Retrieve a genome in the **Genome** tab first.")
        return

    upload = st.file_uploader("Reads file (FASTQ)", type=["fastq", "fq", "txt"])
    if upload is None:
        st.info("Upload the reads file, e.g. lambda_sim_reads.fastq.")
        return
    try:
        reads = read_fastq(upload.getvalue().decode("utf-8", errors="replace"))
    except ValueError as error:
        st.error(f"This is not a valid FASTQ file: {error}")
        return
    if not reads:
        st.error("No reads found in the file.")
        return

    c1, c2 = st.columns(2)
    count = c1.number_input(f"Reads to match (file has {len(reads):,})", 1, len(reads),
                            min(100, len(reads)))
    choice = c2.radio("Algorithm", ["Naive", "Boyer–Moore", "Both"], horizontal=True)
    if count > 1000:
        st.caption("Matching is done in pure Python: thousands of reads can take minutes.")

    if st.button("Match reads", type="primary"):
        algorithms = list(ALGORITHMS) if choice == "Both" else [choice]
        results = {}
        for algorithm in algorithms:
            with st.spinner(f"Matching {count} reads with {algorithm}…"):
                results[algorithm] = match_reads(reads[:count], genome["sequence"], algorithm)
        st.session_state["matching"] = {
            "accession": genome["accession"], "description": genome["description"],
            "file": upload.name, "count": count, "choice": choice, "results": results}

    run = st.session_state.get("matching")
    if not run:
        return
    if run["accession"] != genome["accession"]:
        st.warning("These results are for another genome: press **Match reads** again.")

    results = run["results"]
    if len(results) == 2:
        columns = st.columns(2)
        for column, (algorithm, (rows, seconds)) in zip(columns, results.items()):
            with column:
                show_result(algorithm, rows, seconds)
        (rows_a, _), (rows_b, _) = results.values()
        same = all(a["forward offsets"] == b["forward offsets"]
                   and a["reverse offsets"] == b["reverse offsets"]
                   for a, b in zip(rows_a, rows_b))
        if same:
            st.success("Both algorithms returned the same offsets for every read.")
        else:
            st.error("The two algorithms disagree on some reads.")
    else:
        (algorithm, (rows, seconds)), = results.items()
        show_result(algorithm, rows, seconds)

    # one read drawn under the genome
    rows = next(iter(results.values()))[0]
    matched = [r for r in rows if r["matches"]]
    st.markdown("#### Read under the genome")
    if not matched:
        st.info("No read matches this genome.")
        return
    c1, c2 = st.columns(2)
    row = c1.selectbox("Read", matched, format_func=lambda r: f"{r['name']} ({r['strand']})")
    hits = ([("forward", o) for o in row["forward offsets"]]
            + [("reverse", o) for o in row["reverse offsets"]])
    strand, offset = c2.selectbox("Match", hits, format_func=lambda h: f"{h[0]} strand, offset {h[1]}")
    st.markdown(match_view(genome["sequence"], row["read"], offset, strand),
                unsafe_allow_html=True)
    st.caption(f"Offset {offset} (0-based). Matched bases are highlighted in green."
               + ("" if strand == "forward" else
                  " This read comes from the other strand, so its reverse complement is shown."))


def checks_expander():
    with st.expander("Checks from the lab sheet"):
        checks = [
            ('revcomp("CTGTCGA") == "TCGACAG"', revcomp("CTGTCGA") == "TCGACAG"),
            ("naive: GCGTA in GTCTAAGCTAGGCGTA at [11]",
             naive("GCGTA", "GTCTAAGCTAGGCGTA") == [11]),
            ("Boyer–Moore: GCGTA in GTCTAAGCTAGGCGTA at [11]",
             boyer_moore("GCGTA", "GTCTAAGCTAGGCGTA") == [11]),
        ]
        genome = st.session_state.get("genome")
        if genome and genome["accession"] == "NC_001416.1":
            expected = [21225, 26103, 31746, 39167, 44971]
            seq = genome["sequence"]
            checks += [("naive: GAATTC in lambda", naive("GAATTC", seq) == expected),
                       ("Boyer–Moore: GAATTC in lambda", boyer_moore("GAATTC", seq) == expected)]
        for label, ok in checks:
            st.markdown(f"{'✅' if ok else '❌'} `{label}`")


# ---------------------------------------------------------------- Tab 3
def report_tab():
    run = st.session_state.get("matching")
    if not run:
        st.info("Match some reads in the **Matching** tab first.")
        return
    rows = next(iter(run["results"].values()))[0]
    s = summarise(rows)
    pct = (lambda n: f"{100 * n / s['total']:.1f}%") if s["total"] else (lambda n: "–")

    st.subheader("Run")
    c1, c2, c3 = st.columns(3)
    c1.metric("Genome", run["accession"])
    c2.metric("Reads", s["total"])
    c3.metric("Algorithm", run["choice"])
    st.caption(f"{run['description']} · reads from {run['file']}")

    st.subheader("Matches")
    c1, c2 = st.columns(2)
    c1.metric("Reads that match", s["matched"], pct(s["matched"]), delta_color="off")
    c2.metric("Reads that do not match", s["unmatched"], pct(s["unmatched"]), delta_color="off")
    c1, c2 = st.columns(2)
    c1.metric("Forward strand", s["forward"], pct(s["forward"]), delta_color="off")
    c2.metric("Only as reverse complement", s["reverse"], pct(s["reverse"]), delta_color="off")

    st.subheader("Execution time")
    st.dataframe(pd.DataFrame({"Algorithm": list(run["results"]),
                               "Time (s)": [round(sec, 4) for _, sec in run["results"].values()]}),
                 hide_index=True)

    st.subheader("Reads")
    table = pd.DataFrame({
        "name": [r["name"] for r in rows],
        "strand": [r["strand"] for r in rows],
        "offsets": [" ".join(map(str, r["forward offsets"] + r["reverse offsets"])) for r in rows],
    })
    st.dataframe(table, hide_index=True, height=300)
    st.download_button("Download CSV", table.to_csv(index=False).encode(),
                       file_name=f"matches_{run['accession']}_{s['total']}reads.csv",
                       mime="text/csv")


# ---------------------------------------------------------------- page
HERO_CSS = """<style>
.hero {background: linear-gradient(120deg, #0ea5e9 0%, #6366f1 55%, #a855f7 100%);
       border-radius: 18px; padding: 26px 30px; color: #ffffff; margin-bottom: 1.2rem;
       box-shadow: 0 10px 30px rgba(99, 102, 241, 0.25);}
.hero h1 {color: #ffffff; font-size: 2.1rem; margin: 0; padding: 0;}
.hero p {color: rgba(255,255,255,0.88); margin: 6px 0 0 0; font-size: 1rem;}
.hero .badge {display: inline-block; background: rgba(255,255,255,0.18);
              border: 1px solid rgba(255,255,255,0.35); border-radius: 999px;
              padding: 2px 12px; font-size: 0.78rem; letter-spacing: 0.04em; margin-bottom: 10px;}
</style>"""

st.html(HERO_CSS + '<div class="hero"><span class="badge">LAB 3 · ELEANOR</span>'
        "<h1>🧬 Sequence Matching</h1>"
        "<p>Retrieve a genome, match reads to it with the naive algorithm or Boyer–Moore "
        "(bad character rule), and summarise the result.</p></div>")

tab1, tab2, tab3 = st.tabs(["Genome", "Matching", "Report"])
with tab1:
    genome_tab()
with tab2:
    matching_tab()
    checks_expander()
with tab3:
    report_tab()
