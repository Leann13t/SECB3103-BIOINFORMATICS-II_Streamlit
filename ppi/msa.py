"""Task 2: own pairwise aligner, centre-star MSA, and conservation measures."""
import hashlib
import json
import math
from collections import Counter
from itertools import combinations

import numpy as np

from .blosum62 import ALPHABET, ROWS
from .data import CACHE_DIR

GAP_OPEN = 10    # cost of the first position of a gap
GAP_EXTEND = 1   # cost of each further position

_MATRIX = np.array(ROWS, dtype=np.int32)
_INDEX = {aa: i for i, aa in enumerate(ALPHABET)}


def _encode(seq):
    unknown = _INDEX["X"]
    return np.array([_INDEX.get(c, unknown) for c in seq.upper()], dtype=np.intp)


def pairwise_align(a, b, gap_open=GAP_OPEN, gap_extend=GAP_EXTEND):
    """Global alignment (Needleman-Wunsch with affine gaps, Gotoh), BLOSUM62.

    Returns (aligned_a, aligned_b, score). Each DP row is computed with NumPy.
    """
    n, m = len(a), len(b)
    NEG = -10**8
    sub = _MATRIX[_encode(a)][:, _encode(b)]
    H = np.full((n + 1, m + 1), NEG, dtype=np.int32)  # best score
    E = H.copy()  # ends in a gap in b (vertical move)
    F = H.copy()  # ends in a gap in a (horizontal move)

    H[0, 0] = 0
    H[0, 1:] = F[0, 1:] = -(gap_open + gap_extend * np.arange(m))
    H[1:, 0] = E[1:, 0] = -(gap_open + gap_extend * np.arange(n))

    cols = np.arange(m + 1)
    for i in range(1, n + 1):
        E[i, 1:] = np.maximum(H[i - 1, 1:] - gap_open, E[i - 1, 1:] - gap_extend)
        best = np.empty(m + 1, dtype=np.int64)
        best[0] = H[i, 0]
        best[1:] = np.maximum(H[i - 1, :-1] + sub[i - 1], E[i, 1:])
        # F[j] = max over k < j of best[k] - gap_open - gap_extend * (j - k - 1)
        running = np.maximum.accumulate(best + gap_extend * cols)
        F[i, 1:] = running[:-1] - gap_extend * cols[1:] - gap_open + gap_extend
        H[i, 1:] = np.maximum(best[1:], F[i, 1:])

    # Traceback
    out_a, out_b = [], []
    i, j, state = n, m, "H"
    while i > 0 or j > 0:
        if state == "H":
            if i > 0 and j > 0 and H[i, j] == H[i - 1, j - 1] + sub[i - 1, j - 1]:
                out_a.append(a[i - 1])
                out_b.append(b[j - 1])
                i, j = i - 1, j - 1
            elif i > 0 and H[i, j] == E[i, j]:
                state = "E"
            else:
                state = "F"
        elif state == "E":
            if i == 1 or E[i, j] == H[i - 1, j] - gap_open:
                state = "H"
            out_a.append(a[i - 1])
            out_b.append("-")
            i -= 1
        else:
            if j == 1 or F[i, j] == H[i, j - 1] - gap_open:
                state = "H"
            out_a.append("-")
            out_b.append(b[j - 1])
            j -= 1
    return "".join(reversed(out_a)), "".join(reversed(out_b)), int(H[n, m])


def build_msa(sequences):
    """Centre-star alignment. Returns the aligned sequences in the input order."""
    sequences = [s.upper() for s in sequences]
    if len(sequences) < 2:
        return list(sequences)

    # 1. Align every pair; the centre has the highest total score to the others.
    pairs = {}
    totals = [0] * len(sequences)
    for i, j in combinations(range(len(sequences)), 2):
        a, b, score = pairwise_align(sequences[i], sequences[j])
        pairs[i, j] = (a, b)
        pairs[j, i] = (b, a)
        totals[i] += score
        totals[j] += score
    centre = max(range(len(sequences)), key=totals.__getitem__)

    # 2. For each other sequence, note what it places before each centre residue
    #    (insertions) and opposite each centre residue (matches).
    length = len(sequences[centre])
    parts = {}
    for k in range(len(sequences)):
        if k == centre:
            continue
        inserts, matches = [""] * (length + 1), []
        for c, o in zip(*pairs[centre, k]):
            if c == "-":
                inserts[len(matches)] += o
            else:
                matches.append(o)
        parts[k] = (inserts, matches)

    # 3. Merge: each insertion slot is as wide as the longest insertion
    #    ("once a gap, always a gap").
    width = [max(len(p[0][pos]) for p in parts.values()) for pos in range(length + 1)]

    def assemble(inserts, matches):
        row = []
        for pos in range(length + 1):
            row.append(inserts[pos].ljust(width[pos], "-"))
            if pos < length:
                row.append(matches[pos])
        return "".join(row)

    parts[centre] = ([""] * (length + 1), list(sequences[centre]))
    return [assemble(*parts[k]) for k in range(len(sequences))]


def cached_msa(sequences):
    """build_msa, with the result stored on disk so it is computed only once."""
    settings = ["centre-star", "BLOSUM62", GAP_OPEN, GAP_EXTEND]
    key = hashlib.sha256(json.dumps([settings, list(sequences)]).encode()).hexdigest()[:20]
    path = CACHE_DIR / "alignments" / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    alignment = build_msa(sequences)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(alignment), encoding="utf-8")
    return alignment


def sp_score(alignment, match=2, mismatch=-1, gap=-2):
    """Sum-of-pairs score. A gap facing a gap scores 0."""
    total = 0
    for column in zip(*alignment):
        counts = Counter(column)
        gaps = counts.pop("-", 0)
        residues = sum(counts.values())
        same = sum(c * (c - 1) // 2 for c in counts.values())
        different = residues * (residues - 1) // 2 - same
        total += match * same + mismatch * different + gap * gaps * residues
    return total


def column_entropy(column):
    """Shannon entropy of one column in bits, ignoring gaps."""
    residues = [c for c in column if c != "-"]
    if not residues:
        return 0.0
    n = len(residues)
    return sum((c / n) * math.log2(n / c) for c in Counter(residues).values())


def column_conservation(alignment, max_gap_fraction=0.5):
    """log2(20) - entropy per column; None where more than 50% are gaps."""
    values = []
    for column in zip(*alignment):
        if column.count("-") / len(column) > max_gap_fraction:
            values.append(None)
        else:
            values.append(math.log2(20) - column_entropy(column))
    return values


def conservation_score(alignment):
    """Mean of log2(20) - entropy over columns with at most 50% gaps."""
    values = [v for v in column_conservation(alignment) if v is not None]
    return sum(values) / len(values) if values else float("nan")
