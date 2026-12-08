Task 4 – Pipeline Design Explanation

Research question: Are well-connected proteins well conserved?

1. Pipeline Design

     Seed Protein: RAD51
                         |
                         v
              1. STRING Interaction Partners
              Input: RAD51
              Output: Ranked human partners
                      (combined score >= 0.7)
                         |
                         v
                  2. UniProt Filtering
              Input: Ranked interaction partners
              Output: RAD51 + 20 selected proteins
                      with reviewed sequences
                         |
                +--------+--------+
                |                 |
                v                 v
       3a. Centre-Star MSA   3b. STRING Network
       Input: Protein       Input: 21 protein names
              sequences           |
                |                 v
                v          4b. NetworkX Analysis
       4a. Entropy          Input: Interaction edges
       Input: Alignments           |
                |                 v
                v          Five centrality measures
       Conservation scores         |
                |                 |
                +--------+--------+
                         |
                         v
                5. Spearman Correlation
                Input: Conservation scores
                       + centrality values
                         |
                         v
                  Final Analysis
       Relationship between connectivity
             and protein conservation

2. Methods and Design Decisions
Step 1 – Interaction partners

I retrieved the human partners of RAD51 from STRING with a combined score of at least 0.7. They are ranked by score, so the highest-confidence interactions are considered first.

Step 2 – UniProt filtering

Only reviewed entries with a matching primary gene name (ignoring case) were accepted, from human, mouse, rat, bovine, chicken, African clawed frog, zebrafish and fruit fly. A partner was kept if it had entries in at least three species and a human sequence of at most 1,000 residues. I took the first 20 such partners, giving 21 proteins with RAD51.

To avoid counting a species twice, each family has one sequence per species. If there were several, I chose the longest.

Step 3a – Multiple sequence alignment

I used centre-star with my own pairwise aligner. All pairs are aligned first, and the sequence with the highest total score becomes the centre. The other sequences are then merged onto it.

Global alignment: orthologous proteins should be similar across their full length.
BLOSUM62 with affine gaps (open 10, extend 1): one long gap is penalised less than several short ones.
Why centre-star: it is simple and suits closely related sequences. However, all sequences depend on the centre, and earlier gaps are not revisited.
Step 4a – Conservation

Column entropy is calculated in bits, ignoring gaps. The conservation score is the mean of log₂20 − entropy over columns with at most 50% gaps.

The sum-of-pairs score uses the lecture scoring (match +2, mismatch −1, gap −2, gap–gap 0). It grows with length and family size, so I do not use it to compare families.

Steps 3b and 4b – Network analysis

I retrieved the interactions among the 21 proteins at the same 0.7 threshold and built an undirected NetworkX graph with 104 edges. I calculated degree, betweenness, closeness, eigenvector and PageRank centrality.

The graph is unweighted because every edge already passed the threshold, and a STRING score shows confidence, not interaction strength.

Step 5 – Spearman correlation

I used Spearman's rank correlation between conservation and each centrality measure. It tests for a monotonic relationship without assuming a linear one or normally distributed data.

3. Computation and Avoiding Repeated Work

Alignment does the most computation. A family of k sequences of length L needs k(k−1)/2 pairwise alignments of O(L²) each, or O(k²L²). Across N families this is O(Nk²L²): linear in the number of proteins and quadratic in sequences per family and sequence length. With 21 families of at most eight sequences, there are at most 588 pairwise alignments.

To avoid repeating work:

- STRING and UniProt responses are saved to disk with their retrieval dates, so the app can run offline.
- Alignments are saved using a hash of the sequences and aligner settings.
- Streamlit's session_state keeps results across reruns.

4. Limitation and Scaling to 200 Proteins

Limitation: protein families contain different sets of species, so their conservation scores are not strictly comparable. For example, RAD51 has only three mammal sequences, while TP53 has seven sequences.

To handle 200 proteins, I would:

- check that STRING and UniProt provide 199 suitable partners above 0.7;
align families in parallel;
- use the human sequence as a fixed centre, needing only k−1 alignments per family;
- use an orthology database and a common set of species;
- filter the network drawing so it stays readable.
