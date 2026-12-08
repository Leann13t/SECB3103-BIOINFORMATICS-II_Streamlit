import streamlit as st
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from io import StringIO

# ==========================================
# PAGE CONFIGURATION
# ==========================================

st.set_page_config(
    page_title="Lab 1 - ELEANOR",
    page_icon="🧬",
    layout="wide"
)

# Small CSS touch: softer metric cards and tighter top spacing
st.markdown(
    """
    <style>
    .block-container {padding-top: 2rem;}
    div[data-testid="stMetric"] {
        background-color: rgba(128, 128, 128, 0.08);
        border: 1px solid rgba(128, 128, 128, 0.25);
        border-radius: 12px;
        padding: 14px 18px;
    }
    </style>
    """,
    unsafe_allow_html=True
)

# ==========================================
# CUSTOM FUNCTION 1: RETRIEVE PROTEIN DATA
# ==========================================

def retrieve_data(id):

    Entrez.email = "eleanorting.pik@graduate.utm.my"

    try:
        handle = Entrez.efetch(
            db="protein",
            id=id,
            rettype="fasta",
            retmode="text"
        )

        fasta_data = handle.read()
        handle.close()

        record = SeqIO.read(StringIO(fasta_data), "fasta")

        return record

    except Exception as e:
        st.error(f"Error retrieving protein: {e}")
        return None


# ==========================================
# CUSTOM FUNCTION 2: BASIC PROTEIN ANALYSIS
# ==========================================

def get_basic_analysis(sequence):

    seq_analysis = ProteinAnalysis(str(sequence))

    results = {
        "Sequence Length": len(sequence),
        "Amino Acid Composition": seq_analysis.count_amino_acids(),
        "Molecular Weight": seq_analysis.molecular_weight(),
        "Isoelectric Point": seq_analysis.isoelectric_point()
    }

    return results


# ==========================================
# STREAMLIT INTERFACE
# ==========================================

# ---------- Header ----------
st.title("🧬 Protein Explorer")
st.caption("Lab 1 · ELEANOR")

# ---------- Input row ----------
with st.form("retrieve_form", border=False):
    input_col, button_col = st.columns([4, 1], vertical_alignment="bottom")

with input_col:
    protein_id = st.text_input(
        "Protein ID",
        placeholder="e.g. P04637",
        help="Enter a UniProt / NCBI protein accession"
    )

with button_col:
        retrieve = st.form_submit_button(
            "Retrieve",
            use_container_width=True,
            type="primary"
        )

# ---------- Results ----------
if retrieve:

    if protein_id.strip() != "":

        with st.spinner("Retrieving protein data..."):
            record = retrieve_data(protein_id.strip())

        if record is not None:

            try:
                results = get_basic_analysis(record.seq)
            except Exception as e:
                st.error(f"Could not analyse this sequence: {e}")
                st.stop()

            st.success(f"Protein **{record.name}** retrieved successfully")

            # ---- Key numbers at a glance ----
            m1, m2, m3 = st.columns(3)
            m1.metric("Sequence Length", f"{results['Sequence Length']} aa")
            m2.metric("Molecular Weight", f"{results['Molecular Weight']:,.2f} Da")
            m3.metric("Isoelectric Point", f"{results['Isoelectric Point']:.2f}")

            st.write("")

            col1, col2 = st.columns(2, gap="large")

            # LEFT: retrieved protein
            with col1:
                with st.container(border=True):
                    st.subheader("Retrieved Protein")

                    st.write(f"**Name:** {record.name}")
                    st.write(f"**Description:** {record.description}")

                    st.write("**Sequence:**")
                    st.code(str(record.seq), language=None, wrap_lines=True)

            # RIGHT: basic analysis
            with col2:
                with st.container(border=True):
                    st.subheader("Amino Acid Composition")

                    comp = results["Amino Acid Composition"]
                    df = pd.DataFrame(
                        {
                            "Amino Acid": list(comp.keys()),
                            "Count": list(comp.values())
                        }
                    )
                    df["Percentage (%)"] = (
                        df["Count"] / results["Sequence Length"] * 100
                    ).round(2)

                    tab_chart, tab_table = st.tabs(["Chart", "Table"])

                    with tab_chart:
                        st.bar_chart(df.set_index("Amino Acid")["Count"])

                    with tab_table:
                        st.dataframe(df, hide_index=True, use_container_width=True)

    else:
        st.warning("Please enter Uniprot ID")
    