"""Main course app. Run with:  streamlit run main.py"""
import runpy
from pathlib import Path

import streamlit as st

# Load the Lab 1 and Lab 2 pages without starting Lab 2's own menu
labs = runpy.run_path(str(Path(__file__).with_name("lab2-ELEANOR.py")), run_name="labs")

assignment1 = st.Page("pages/ppi_conservation.py", title="PPI and Conservation",
                      icon="🕸️", url_path="ppi")
lab3 = st.Page("pages/sequence_matching.py", title="Sequence Matching",
               icon="🧬", url_path="matching")

st.navigation({
    "Lab 1": [labs["PROTEIN_PAGE"]],
    "Lab 2": [labs["ALIGN_PAGE"]],
    "Lab 3": [lab3],
    "Assignment 1": [assignment1],
}).run()
