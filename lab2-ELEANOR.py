"""
Run with:  streamlit run lab2-ELEANOR.py

The alignment algorithms (Needleman-Wunsch for global, Smith-Waterman for local)
are implemented from scratch below - no alignment library is used.
Biopython is only used by the Lab 1 page to download / analyse proteins.
"""

import html
from io import StringIO

import pandas as pd
import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

st.set_page_config(
    page_title="Bioinformatics Toolkit - ELEANOR",
    page_icon="🧬",
    layout="wide",
)

MAX_SEQ_LEN = 1000        
MATRIX_VIEW_LIMIT = 120   
WINDOW_SIZE = 60         

EXAMPLES = {
    "DNA · GATTACA vs GCATGCU": ("GATTACA", "GCATGCU"),
    "Protein · HEAGAWGHEE vs PAWHEAE": ("HEAGAWGHEE", "PAWHEAE"),
    "DNA · ACACACTA vs AGCACACA": ("ACACACTA", "AGCACACA"),
    "DNA · gene fragment": ("ATGCGTACGTTAGCCTAGGCTAACG", "ATGCGTTCGTTAGCTAGGGCTAAG"),
}

# Widgets whose values must survive switching between pages
PERSIST_KEYS = ["seq1", "seq2", "id1", "id2", "mode", "match", "mismatch", "gap", "lab1_id"]

DEFAULTS = {
    "seq1": "GATTACA",
    "seq2": "GCATGCU",
    "id1": "",
    "id2": "",
    "mode": "Global (Needleman-Wunsch)",
    "match": 1,
    "mismatch": -1,
    "gap": -2,
    "lab1_id": "",
}

for key, value in DEFAULTS.items():
    st.session_state.setdefault(key, value)

for key in PERSIST_KEYS:
    st.session_state[key] = st.session_state[key]


def inject_css():
    dark = getattr(st.context.theme, "type", None) == "dark"
    head_bg = "#262730" if dark else "#f0f2f6"
    border = "rgba(250,250,250,0.12)" if dark else "rgba(49,51,63,0.12)"
    muted = "rgba(250,250,250,0.45)" if dark else "rgba(49,51,63,0.45)"

    css = """
    <style>
    .block-container {padding-top: 4.5rem;}  

    div[data-testid="stMetric"] {
        background-color: rgba(128, 128, 128, 0.08);
        border: 1px solid rgba(128, 128, 128, 0.25);
        border-radius: 12px;
        padding: 14px 18px;
        box-sizing: border-box;
        height: 100%;
    }

    /* ---------- hero banner ---------- */
    .hero {
        background: linear-gradient(120deg, #0ea5e9 0%, #6366f1 55%, #a855f7 100%);
        border-radius: 18px;
        padding: 26px 30px;
        color: #ffffff;
        margin-bottom: 1.2rem;
        box-shadow: 0 10px 30px rgba(99, 102, 241, 0.25);
    }
    .hero h1 {color: #ffffff; font-size: 2.1rem; margin: 0; padding: 0;}
    .hero p {color: rgba(255,255,255,0.88); margin: 6px 0 0 0; font-size: 1rem;}
    .hero .badge {
        display: inline-block;
        background: rgba(255,255,255,0.18);
        border: 1px solid rgba(255,255,255,0.35);
        border-radius: 999px;
        padding: 2px 12px;
        font-size: 0.78rem;
        letter-spacing: 0.04em;
        margin-bottom: 10px;
    }

    /* ---------- alignment view ---------- */
    .aln {
        font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
        font-size: 15px;
        line-height: 1.55;
        white-space: pre;
        overflow-x: auto;
        padding: 16px 18px;
        border: 1px solid __BORDER__;
        border-radius: 12px;
    }
    .aln .blk {margin-bottom: 14px;}
    .aln .lab {font-weight: 700;}
    .aln .pos {color: __MUTED__;}
    .aln .m {background: rgba(16,185,129,0.28); border-radius: 3px;}
    .aln .x {background: rgba(245,158,11,0.32); border-radius: 3px;}
    .aln .g {background: rgba(148,163,184,0.25); border-radius: 3px;}
    .aln .bar {color: #10b981; font-weight: 700;}

    .legend {display: flex; gap: 16px; flex-wrap: wrap; font-size: 0.85rem; margin: 8px 0 4px 0;}
    .legend span.sw {
        display: inline-block; width: 14px; height: 14px; border-radius: 4px;
        vertical-align: -2px; margin-right: 6px;
    }

    /* ---------- scoring matrix ---------- */
    .mx-wrap {
        overflow: auto;
        max-height: 640px;
        border: 1px solid __BORDER__;
        border-radius: 12px;
    }
    table.mx {
        border-collapse: separate;
        border-spacing: 0;
        font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
        font-size: 12.5px;
        margin: 0;
    }
    table.mx th, table.mx td {
        border-right: 1px solid __BORDER__;
        border-bottom: 1px solid __BORDER__;
        padding: 0;
        min-width: 40px;
        height: 34px;
        text-align: center;
        vertical-align: middle;
    }
    table.mx th {
        position: sticky;
        background: __HEAD__;
        font-weight: 700;
        z-index: 2;
    }
    table.mx thead th {top: 0;}
    table.mx tbody th {left: 0;}
    table.mx thead th.corner {left: 0; z-index: 3;}
    table.mx th small {display: block; font-weight: 400; font-size: 9px; color: __MUTED__; line-height: 1;}
    table.mx td .ar {display: block; font-size: 9px; line-height: 1; color: __MUTED__; letter-spacing: 1px;}
    table.mx td.zero {color: __MUTED__;}
    table.mx td.on {background: #7c3aed; color: #ffffff; font-weight: 700;}
    table.mx td.on .ar {color: rgba(255,255,255,0.8);}
    table.mx td.end {background: #db2777; color: #ffffff; font-weight: 700;}
    table.mx td.end .ar {color: rgba(255,255,255,0.8);}
    table.mx td.cur {background: #f59e0b; color: #111827; font-weight: 800;
                     box-shadow: inset 0 0 0 2px #b45309;}
    table.mx td.cur .ar {color: rgba(17,24,39,0.7);}
    table.mx td.best {box-shadow: inset 0 0 0 2px #db2777;}
    table.mx tr.hl th.rowh, table.mx th.colh.hl {color: #7c3aed;}
    </style>
    """
    css = (css.replace("__BORDER__", border)
              .replace("__MUTED__", muted)
              .replace("__HEAD__", head_bg))
    st.html(css)


def hero(title, subtitle, badge=None):
    badge_html = f'<span class="badge">{badge}</span>' if badge else ""
    st.html(
        f'<div class="hero">{badge_html}'
        f"<h1>{title}</h1><p>{subtitle}</p></div>"
    )


@st.cache_data(show_spinner=False)
def fetch_record(protein_id):
    """Download a protein from NCBI and return it as a SeqRecord (raises on failure)."""
    Entrez.email = "eleanorting.pik@graduate.utm.my"
    handle = Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text")
    fasta_data = handle.read()
    handle.close()
    return SeqIO.read(StringIO(fasta_data), "fasta")


def retrieve_data(protein_id):
    try:
        return fetch_record(protein_id)
    except Exception as e:
        st.error(f"Error retrieving protein: {e}")
        return None


def get_basic_analysis(sequence):
    seq_analysis = ProteinAnalysis(str(sequence))
    return {
        "Sequence Length": len(sequence),
        "Amino Acid Composition": seq_analysis.count_amino_acids(),
        "Molecular Weight": seq_analysis.molecular_weight(),
        "Isoelectric Point": seq_analysis.isoelectric_point(),
    }

DIAG, UP, LEFT = 1, 2, 4
ARROWS = {DIAG: "↖", UP: "↑", LEFT: "←"}


def clean_sequence(raw):
    """Accept plain text or FASTA; keep letters only, upper-case."""
    lines = [line for line in raw.splitlines() if not line.strip().startswith(">")]
    return "".join(ch for ch in "".join(lines).upper() if ch.isalpha())


def fill_matrix(s1, s2, match, mismatch, gap, local):
    """
    Build the dynamic-programming score matrix F and the pointer matrix P.
    Rows follow s1 (i), columns follow s2 (j).

    Global (Needleman-Wunsch):
        F[i][0] = i * gap,  F[0][j] = j * gap
        F[i][j] = max(F[i-1][j-1] + s(a, b), F[i-1][j] + gap, F[i][j-1] + gap)
    Local (Smith-Waterman):
        first row / column are 0
        F[i][j] = max(0, same three options)
    """
    n, m = len(s1), len(s2)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    P = [[0] * (m + 1) for _ in range(n + 1)]

    if not local:
        for i in range(1, n + 1):
            F[i][0] = F[i - 1][0] + gap
            P[i][0] = UP
        for j in range(1, m + 1):
            F[0][j] = F[0][j - 1] + gap
            P[0][j] = LEFT

    best_score, best_cell = 0, (0, 0)

    for i in range(1, n + 1):
        a = s1[i - 1]
        prev_row, row, ptr_row = F[i - 1], F[i], P[i]
        for j in range(1, m + 1):
            diag = prev_row[j - 1] + (match if a == s2[j - 1] else mismatch)
            up = prev_row[j] + gap
            left = row[j - 1] + gap
            best = max(diag, up, left)

            if local and best <= 0:
                row[j] = 0          # local alignment restarts here: no pointer
                continue

            row[j] = best
            ptr_row[j] = ((DIAG if diag == best else 0)
                          | (UP if up == best else 0)
                          | (LEFT if left == best else 0))

            if local and best > best_score:
                best_score, best_cell = best, (i, j)

    if local:
        return F, P, best_score, best_cell
    return F, P, F[n][m], (n, m)


def traceback(F, P, s1, s2, end, local):
    """
    Follow the pointers back from the end cell.
    Tie-break priority: diagonal > up > left.
    Returns the two aligned strings and the path (from end cell back to start).
    """
    i, j = end
    path = [(i, j)]
    aligned1, aligned2 = [], []

    while i > 0 or j > 0:
        if local and F[i][j] == 0:
            break
        p = P[i][j]
        if p & DIAG:
            aligned1.append(s1[i - 1])
            aligned2.append(s2[j - 1])
            i, j = i - 1, j - 1
        elif p & UP:
            aligned1.append(s1[i - 1])
            aligned2.append("-")
            i -= 1
        elif p & LEFT:
            aligned1.append("-")
            aligned2.append(s2[j - 1])
            j -= 1
        else:
            break
        path.append((i, j))

    return "".join(reversed(aligned1)), "".join(reversed(aligned2)), path


def count_optimal_paths(F, P, end, local):
    """Number of different optimal alignments that end in the chosen cell."""
    n, m = len(F) - 1, len(F[0]) - 1
    W = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(m + 1):
            if (i == 0 and j == 0) or (local and F[i][j] == 0):
                W[i][j] = 1
                continue
            p, w = P[i][j], 0
            if p & DIAG:
                w += W[i - 1][j - 1]
            if p & UP:
                w += W[i - 1][j]
            if p & LEFT:
                w += W[i][j - 1]
            W[i][j] = w
    return W[end[0]][end[1]]


@st.cache_data(show_spinner=False)
def run_alignment(s1, s2, match, mismatch, gap, local):
    F, P, score, end = fill_matrix(s1, s2, match, mismatch, gap, local)
    aligned1, aligned2, path = traceback(F, P, s1, s2, end, local)
    n_optimal = count_optimal_paths(F, P, end, local) if aligned1 else 0
    return {
        "F": F, "P": P, "score": score, "end": end,
        "aligned1": aligned1, "aligned2": aligned2, "path": path,
        "n_optimal": n_optimal,
    }


def alignment_stats(a1, a2):
    length = len(a1)
    matches = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
    gaps = sum(1 for x, y in zip(a1, a2) if x == "-" or y == "-")
    mismatches = length - matches - gaps
    return length, matches, mismatches, gaps


def alignment_html(a1, a2, label1, label2, start1, start2, width=60):
    lw = max(len(label1), len(label2))
    label1, label2 = html.escape(label1.ljust(lw)), html.escape(label2.ljust(lw))
    pad = " " * lw
    p1, p2 = start1, start2
    blocks = []

    for k in range(0, len(a1), width):
        c1, c2 = a1[k:k + width], a2[k:k + width]
        top, mid, bot = [], [], []
        for x, y in zip(c1, c2):
            if x == "-" or y == "-":
                cls, sym = "g", " "
            elif x == y:
                cls, sym = "m", "|"
            else:
                cls, sym = "x", "·"
            top.append(f'<span class="{cls}">{x}</span>')
            mid.append(sym)
            bot.append(f'<span class="{cls}">{y}</span>')

        n1 = sum(ch != "-" for ch in c1)
        n2 = sum(ch != "-" for ch in c2)
        s1_txt = f"{(p1 if n1 else p1 - 1):>5}"
        s2_txt = f"{(p2 if n2 else p2 - 1):>5}"

        blocks.append(
            '<div class="blk">'
            f'<span class="lab">{label1}</span> <span class="pos">{s1_txt}</span>  '
            f'{"".join(top)}  <span class="pos">{p1 + n1 - 1}</span>\n'
            f'{pad} {" " * 5}  <span class="bar">{"".join(mid)}</span>\n'
            f'<span class="lab">{label2}</span> <span class="pos">{s2_txt}</span>  '
            f'{"".join(bot)}  <span class="pos">{p2 + n2 - 1}</span>'
            "</div>"
        )
        p1, p2 = p1 + n1, p2 + n2

    return f'<div class="aln">{"".join(blocks)}</div>'


def alignment_text(a1, a2, label1, label2):
    mid = "".join("|" if x == y and x != "-" else (" " if "-" in (x, y) else ".")
                  for x, y in zip(a1, a2))
    lw = max(len(label1), len(label2))
    return f"{label1.ljust(lw)}  {a1}\n{' ' * lw}  {mid}\n{label2.ljust(lw)}  {a2}\n"


def matrix_html(F, P, s1, s2, path, step, show_arrows, local, rows, cols):
    """Draw the DP matrix as an HTML table with the traceback path highlighted."""
    shown = path[:step]
    on_cells = set(shown)
    end_cell = path[0]
    cur_cell = shown[-1] if shown else None
    path_rows = {i for i, _ in on_cells}
    path_cols = {j for _, j in on_cells}

    out = ['<div class="mx-wrap"><table class="mx"><thead><tr><th class="corner"></th>']
    for j in cols:
        letter = "–" if j == 0 else html.escape(s2[j - 1])
        hl = " hl" if j in path_cols else ""
        out.append(f'<th class="colh{hl}">{letter}<small>{j}</small></th>')
    out.append("</tr></thead><tbody>")

    for i in rows:
        letter = "–" if i == 0 else html.escape(s1[i - 1])
        hl = ' class="hl"' if i in path_rows else ""
        out.append(f'<tr{hl}><th class="rowh">{letter}<small>{i}</small></th>')
        F_row, P_row = F[i], P[i]
        for j in cols:
            classes = []
            cell = (i, j)
            if cell == cur_cell and step < len(path):
                classes.append("cur")
            elif cell == end_cell:
                classes.append("end")
            elif cell in on_cells:
                classes.append("on")
            elif local and F_row[j] == 0:
                classes.append("zero")
            arrows = ""
            if show_arrows and P_row[j]:
                arrows = "".join(a for flag, a in ARROWS.items() if P_row[j] & flag)
                arrows = f'<span class="ar">{arrows}</span>'
            cls = f' class="{" ".join(classes)}"' if classes else ""
            out.append(f"<td{cls}>{arrows}{F_row[j]}</td>")
        out.append("</tr>")

    out.append("</tbody></table></div>")
    return "".join(out)


def legend(items):
    parts = "".join(f'<span><span class="sw" style="background:{c}"></span>{t}</span>' for c, t in items)
    return f'<div class="legend">{parts}</div>'


# ==========================================
# SHARED STATE HELPERS
# ==========================================

def send_to_alignment(slot, record):
    st.session_state[f"seq{slot}"] = str(record.seq)
    st.session_state[f"id{slot}"] = record.id
    st.session_state[f"fetched{slot}"] = (record.id, str(record.seq))


def fetch_into(slot):
    """Callback for the Fetch buttons on the alignment page."""
    protein_id = st.session_state[f"id{slot}"].strip()
    if not protein_id:
        st.session_state[f"msg{slot}"] = ("warning", "Enter a protein ID first.")
        return
    try:
        record = fetch_record(protein_id)
    except Exception as e:
        st.session_state[f"msg{slot}"] = ("error", f"Could not retrieve {protein_id}: {e}")
        return
    send_to_alignment(slot, record)
    st.session_state[f"msg{slot}"] = ("success", f"Loaded {record.id} ({len(record.seq)} aa)")


def load_example():
    choice = st.session_state.get("example")
    if choice:
        st.session_state.seq1, st.session_state.seq2 = EXAMPLES[choice]
        for slot in (1, 2):
            st.session_state.pop(f"fetched{slot}", None)
            st.session_state.pop(f"msg{slot}", None)
    st.session_state.example = None


def swap_sequences():
    s = st.session_state
    s.seq1, s.seq2 = s.seq2, s.seq1
    s.id1, s.id2 = s.id2, s.id1
    f1, f2 = s.pop("fetched1", None), s.pop("fetched2", None)
    if f2:
        s.fetched1 = f2
    if f1:
        s.fetched2 = f1
    s.pop("msg1", None)
    s.pop("msg2", None)


def sequence_label(slot, seq):
    fetched = st.session_state.get(f"fetched{slot}")
    if fetched and clean_sequence(fetched[1]) == seq:
        return fetched[0][:18]
    return f"Seq {slot}"


# ==========================================
# PAGE 1: PROTEIN EXPLORER (LAB 1)
# ==========================================

def page_protein_explorer():
    hero("🧬 Protein Explorer",
         "Retrieve a protein from NCBI and get its basic properties."
        )

    with st.form("retrieve_form", border=False):
        input_col, button_col = st.columns([4, 1], vertical_alignment="bottom")
        with input_col:
            st.text_input("Protein ID", key="lab1_id", placeholder="e.g. P04637",
                          help="Enter a UniProt / NCBI protein accession")
        with button_col:
            retrieve = st.form_submit_button("Retrieve", width="stretch", type="primary")

    if retrieve:
        protein_id = st.session_state.lab1_id.strip()
        if protein_id:
            with st.spinner("Retrieving protein data..."):
                record = retrieve_data(protein_id)
            if record is not None:
                st.session_state.lab1_record = record
        else:
            st.warning("Please enter Uniprot ID")

    record = st.session_state.get("lab1_record")
    if record is None:
        st.info("Enter a protein ID above to get started. Proteins you retrieve here "
                "can be sent straight to **Sequence Alignment**.")
        return

    try:
        results = get_basic_analysis(record.seq)
    except Exception as e:
        st.error(f"Could not analyse this sequence: {e}")
        return

    st.success(f"Protein **{record.name}** retrieved successfully")

    m1, m2, m3 = st.columns(3)
    m1.metric("Sequence Length", f"{results['Sequence Length']} aa")
    m2.metric("Molecular Weight", f"{results['Molecular Weight']:,.2f} Da")
    m3.metric("Isoelectric Point", f"{results['Isoelectric Point']:.2f}")

    st.write("")
    col1, col2 = st.columns(2, gap="large")

    with col1:
        with st.container(border=True):
            st.subheader("Retrieved Protein")
            st.write(f"**Name:** {record.name}")
            st.write(f"**Description:** {record.description}")
            st.write("**Sequence:**")
            st.code(str(record.seq), language=None, wrap_lines=True)

            st.markdown("**Use this protein in an alignment**")
            b1, b2, b3 = st.columns(3)
            if b1.button("➜ Sequence 1", width="stretch"):
                send_to_alignment(1, record)
                st.toast(f"{record.id} set as Sequence 1", icon="✅")
            if b2.button("➜ Sequence 2", width="stretch"):
                send_to_alignment(2, record)
                st.toast(f"{record.id} set as Sequence 2", icon="✅")
            b3.page_link(ALIGN_PAGE, label="Open aligner", icon="🧩")

    with col2:
        with st.container(border=True):
            st.subheader("Amino Acid Composition")
            comp = results["Amino Acid Composition"]
            df = pd.DataFrame({"Amino Acid": list(comp.keys()), "Count": list(comp.values())})
            df["Percentage (%)"] = (df["Count"] / results["Sequence Length"] * 100).round(2)

            tab_chart, tab_table = st.tabs(["Chart", "Table"])
            with tab_chart:
                st.bar_chart(df.set_index("Amino Acid")["Count"], color="#6366f1")
            with tab_table:
                st.dataframe(df, hide_index=True, width="stretch")


# ==========================================
# PAGE 2: PAIRWISE SEQUENCE ALIGNMENT (LAB 2)
# ==========================================

def sequence_input(slot):
    with st.container(border=True):
        st.markdown(f"#### Sequence {slot}")
        c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
        c1.text_input("Fetch protein by ID (uses Lab 1)", key=f"id{slot}",
                      placeholder="e.g. P04637")
        c2.button("Fetch", key=f"fetch{slot}", on_click=fetch_into, args=(slot,),
                  width="stretch")

        msg = st.session_state.get(f"msg{slot}")
        if msg:
            getattr(st, msg[0])(msg[1])

        st.text_area("Sequence (plain text or FASTA)", key=f"seq{slot}", height=110)
        seq = clean_sequence(st.session_state[f"seq{slot}"])
        st.caption(f"{len(seq)} residues after cleaning")
        return seq


def page_alignment():
    hero("🧩 Pairwise Sequence Alignment",
         "Global (Needleman-Wunsch) and local (Smith-Waterman) alignment, "
         "implemented from scratch, with the scoring matrix and traceback path.",
         "LAB 2 · ELEANOR")

    # ---------- Settings ----------
    with st.container(border=True):
        c_mode, c_match, c_mis, c_gap = st.columns([2.2, 1, 1, 1])
        c_mode.radio("Alignment type", ["Global (Needleman-Wunsch)", "Local (Smith-Waterman)"],
                     key="mode", horizontal=True)
        c_match.number_input("Match score", key="match", step=1)
        c_mis.number_input("Mismatch score", key="mismatch", step=1)
        c_gap.number_input("Gap score", key="gap", step=1)

        e1, e2, _ = st.columns([2, 1, 2], vertical_alignment="bottom")
        e1.selectbox("Load an example", list(EXAMPLES), index=None, key="example",
                     placeholder="Choose example sequences...", on_change=load_example)
        e2.button("⇅ Swap sequences", on_click=swap_sequences, width="stretch")

    col1, col2 = st.columns(2, gap="medium")
    with col1:
        s1 = sequence_input(1)
    with col2:
        s2 = sequence_input(2)

    local = st.session_state.mode.startswith("Local")
    match = st.session_state.match
    mismatch = st.session_state.mismatch
    gap = st.session_state.gap

    # ---------- Validation ----------
    if not s1 or not s2:
        st.info("Enter both sequences to see the alignment.")
        return
    if len(s1) > MAX_SEQ_LEN or len(s2) > MAX_SEQ_LEN:
        st.error(f"Each sequence can be at most {MAX_SEQ_LEN} residues "
                 f"(got {len(s1)} and {len(s2)}).")
        return
    if local and match <= 0:
        st.warning("Local alignment needs a positive match score, otherwise every cell is 0.")

    with st.spinner("Aligning..."):
        res = run_alignment(s1, s2, match, mismatch, gap, local)

    F, P, path = res["F"], res["P"], res["path"]
    a1, a2 = res["aligned1"], res["aligned2"]
    label1, label2 = sequence_label(1, s1), sequence_label(2, s2)
    if label1 == label2:
        label1, label2 = f"{label1} (1)", f"{label2} (2)"

    st.write("")
    st.subheader("Results")

    if not a1:
        st.metric("Alignment score", res["score"])
        st.warning("No positive-scoring local alignment exists with these scores.")
        return

    length, matches, mismatches, gaps = alignment_stats(a1, a2)
    m1, m2, m3, m4, m5 = st.columns(5)
    # height="stretch" makes every metric box fill its column, so boxes with a
    # delta line (Identity, Gaps) and boxes without one end up the same size.
    m1.metric("Alignment score", res["score"], height="stretch")
    m2.metric("Identity", f"{matches / length:.1%}", f"{matches}/{length}",
              delta_color="off", delta_arrow="off", height="stretch")
    m3.metric("Gaps", gaps, f"{gaps / length:.1%}",
              delta_color="off", delta_arrow="off", height="stretch")
    m4.metric("Mismatches", mismatches, height="stretch")
    n_opt = res["n_optimal"]
    m5.metric("Optimal alignments", f"{n_opt:,}" if n_opt < 10**9 else f"{n_opt:.2e}",
              height="stretch",
              help="Number of different tracebacks that give the same best score. "
                   "One of them is shown (priority ↖ diagonal > ↑ up > ← left).")

    start_i, start_j = path[-1]
    tab_aln, tab_mx, tab_tb, tab_how = st.tabs(
        ["🧾 Aligned sequences", "🔢 Scoring matrix", "🧭 Traceback path", "📘 How it works"])

    # ---------- Aligned sequences ----------
    with tab_aln:
        if local:
            st.caption(f"Local alignment covers {label1} {start_i + 1}–{res['end'][0]} "
                       f"and {label2} {start_j + 1}–{res['end'][1]}.")
        st.html(legend([("rgba(16,185,129,0.45)", "Match"),
                        ("rgba(245,158,11,0.5)", "Mismatch"),
                        ("rgba(148,163,184,0.45)", "Gap")]))
        st.html(alignment_html(a1, a2, label1, label2, start_i + 1, start_j + 1))
        st.download_button("Download alignment (.txt)",
                           alignment_text(a1, a2, label1, label2)
                           + f"\nScore: {res['score']}\n",
                           file_name="alignment.txt")

    # ---------- Scoring matrix ----------
    with tab_mx:
        n, m = len(s1), len(s2)
        ctl1, ctl2 = st.columns([1, 3], vertical_alignment="center")
        show_arrows = ctl1.toggle("Show pointer arrows", value=True,
                                  help="↖ diagonal, ↑ up (gap in sequence 2), ← left (gap in sequence 1)")
        step = len(path)
        if len(path) > 1:
            step = ctl2.slider("Traceback step", 1, len(path), len(path),
                               help="Drag to replay the traceback from the end cell one move at a time.")

        rows, cols = range(n + 1), range(m + 1)
        if n + 1 > MATRIX_VIEW_LIMIT or m + 1 > MATRIX_VIEW_LIMIT:
            focus_i, focus_j = path[min(step, len(path)) - 1]
            st.info(f"The matrix is {n + 1} × {m + 1}. Showing a {WINDOW_SIZE} × {WINDOW_SIZE} "
                    "window that follows the traceback step; move it below or download the "
                    "full matrix as CSV.")
            w1, w2 = st.columns(2)
            r0 = w1.number_input("Window first row", 0, max(0, n + 1 - WINDOW_SIZE),
                                 max(0, min(focus_i - WINDOW_SIZE // 2, n + 1 - WINDOW_SIZE)))
            c0 = w2.number_input("Window first column", 0, max(0, m + 1 - WINDOW_SIZE),
                                 max(0, min(focus_j - WINDOW_SIZE // 2, m + 1 - WINDOW_SIZE)))
            rows = range(r0, min(n + 1, r0 + WINDOW_SIZE))
            cols = range(c0, min(m + 1, c0 + WINDOW_SIZE))

        st.html(legend([("#db2777", "Traceback start (end cell)"),
                        ("#7c3aed", "Traceback path"),
                        ("#f59e0b", "Current step")]))
        st.html(matrix_html(F, P, s1, s2, path, step, show_arrows, local, rows, cols))

        csv_df = pd.DataFrame(F, index=["-"] + list(s1), columns=["-"] + list(s2))
        st.download_button("Download full matrix (.csv)", csv_df.to_csv(),
                           file_name="score_matrix.csv", mime="text/csv")

    # ---------- Traceback path ----------
    with tab_tb:
        st.caption("Steps from the end cell back to the start. Rows = Sequence 1, columns = Sequence 2.")
        records = []
        for k in range(len(path) - 1):
            (i, j), (pi, pj) = path[k], path[k + 1]
            if pi == i - 1 and pj == j - 1:
                move = "↖ diagonal"
                pair = f"{s1[i - 1]} / {s2[j - 1]}"
                kind = "match" if s1[i - 1] == s2[j - 1] else "mismatch"
            elif pi == i - 1:
                move, pair, kind = "↑ up", f"{s1[i - 1]} / -", "gap in Seq 2"
            else:
                move, pair, kind = "← left", f"- / {s2[j - 1]}", "gap in Seq 1"
            records.append({"Step": k + 1, "Cell (i, j)": f"({i}, {j})", "Score": F[i][j],
                            "Move": move, "Pair": pair, "Type": kind})
        records.append({"Step": len(path), "Cell (i, j)": f"({start_i}, {start_j})",
                        "Score": F[start_i][start_j], "Move": "■ stop", "Pair": "",
                        "Type": "start of alignment"})
        st.dataframe(pd.DataFrame(records), hide_index=True, width="stretch", height=420)

    # ---------- Explanation ----------
    with tab_how:
        if local:
            st.markdown("**Smith-Waterman (local)** - the first row and column are 0, "
                        "and any negative score is reset to 0 so an alignment can start anywhere.")
            st.latex(r"F(i,j)=\max\begin{cases}0\\F(i-1,j-1)+s(x_i,y_j)\\"
                     r"F(i-1,j)+g\\F(i,j-1)+g\end{cases}")
            st.markdown("The traceback starts at the **highest cell** in the matrix and stops "
                        "when it reaches a cell with score 0.")
        else:
            st.markdown("**Needleman-Wunsch (global)** - the first row and column hold "
                        "cumulative gap penalties, so both sequences are aligned end to end.")
            st.latex(r"F(i,0)=i\cdot g,\quad F(0,j)=j\cdot g")
            st.latex(r"F(i,j)=\max\begin{cases}F(i-1,j-1)+s(x_i,y_j)\\"
                     r"F(i-1,j)+g\\F(i,j-1)+g\end{cases}")
            st.markdown("The traceback starts at the **bottom-right cell** and ends at (0, 0).")
        st.markdown(f"Here $s(x_i,y_j)$ = **{match}** for a match and **{mismatch}** for a "
                    f"mismatch, and the gap score $g$ = **{gap}**. When several moves tie, "
                    "the traceback prefers ↖ diagonal, then ↑ up, then ← left.")


inject_css()

PROTEIN_PAGE = st.Page(page_protein_explorer, title="Protein Explorer", icon="🧬",
                       url_path="protein", default=True)
ALIGN_PAGE = st.Page(page_alignment, title="Sequence Alignment", icon="🧩",
                     url_path="alignment")

# Start the menu only when this file is run directly.
# When main.py loads this file, main.py builds the menu instead.
if __name__ == "__main__":
    nav = st.navigation({"Lab 1": [PROTEIN_PAGE], "Lab 2": [ALIGN_PAGE]})

    with st.sidebar:
        st.caption("Fetch a protein in **Protein Explorer**, then send it to "
                   "**Sequence Alignment** with one click.")

    nav.run()