"""Sequence matching: genome retrieval, reads, naive and Boyer-Moore matching."""
import time

import requests

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}


# ---------------------------------------------------------------- genome
def fetch_genome(accession):
    """Download a genome from NCBI. Returns (description, sequence).

    Raises ValueError with a readable message if the accession gives no sequence.
    """
    accession = accession.strip()
    if not accession:
        raise ValueError("Please type an accession.")
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    try:
        reply = requests.get(EFETCH, params=params, timeout=30)
    except requests.RequestException as error:
        raise ValueError(f"Could not reach NCBI: {error}") from error
    text = reply.text.strip()
    if reply.status_code != 200 or not text.startswith(">"):
        raise ValueError(f"No sequence found for accession '{accession}'. "
                         "Check that it is a valid NCBI nucleotide accession.")
    lines = text.splitlines()
    description = lines[0][1:].strip()
    sequence = "".join(line.strip() for line in lines[1:]).upper()
    return description, sequence


def gc_content(seq):
    """Percentage of G and C in the sequence."""
    if not seq:
        return 0.0
    return 100 * (seq.count("G") + seq.count("C")) / len(seq)


# ---------------------------------------------------------------- reads
def read_fastq(text):
    """Parse FASTQ text into a list of (name, bases). Four lines per read."""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    reads = []
    for i in range(0, len(lines) - 3, 4):
        header, bases = lines[i], lines[i + 1]
        if not header.startswith("@"):
            raise ValueError(f"Line {i + 1} should start with '@' (a read name).")
        reads.append((header[1:].split()[0], bases.upper()))
    return reads


def revcomp(seq):
    """Reverse complement: reverse the sequence, then swap A<->T and C<->G."""
    return "".join(COMPLEMENT.get(base, base) for base in reversed(seq))


# ---------------------------------------------------------------- matching
def naive(p, t):
    """Offsets of every exact occurrence of p in t, trying every alignment."""
    offsets = []
    m, n = len(p), len(t)
    for i in range(n - m + 1):
        match = True
        for j in range(m):
            if t[i + j] != p[j]:
                match = False
                break
        if match:
            offsets.append(i)
    return offsets


def bad_character_table(p):
    """For each character, the rightmost position where it occurs in p."""
    return {char: index for index, char in enumerate(p)}


def boyer_moore(p, t):
    """Offsets of every exact occurrence of p in t (Boyer-Moore, bad character rule).

    The pattern is compared right to left. On a mismatch at pattern position j
    with text character c, the pattern shifts so that the rightmost c in p lines up
    with the mismatch (or past it if c is not in p) - at least one position.
    """
    offsets = []
    m, n = len(p), len(t)
    if m == 0 or m > n:
        return offsets
    last = bad_character_table(p)
    i = 0
    while i <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[i + j]:
            j -= 1
        if j < 0:                       # whole pattern matched
            offsets.append(i)
            i += 1
        else:
            i += max(1, j - last.get(t[i + j], -1))
    return offsets


ALGORITHMS = {"Naive": naive, "Boyer–Moore": boyer_moore}


def match_reads(reads, genome, algorithm):
    """Match every read and its reverse complement to the genome.

    Returns (rows, seconds): one dict per read, and the time spent in the algorithm.
    """
    find = ALGORITHMS[algorithm]
    rows = []
    seconds = 0.0
    for name, read in reads:
        start = time.perf_counter()
        forward = find(read, genome)
        reverse = find(revcomp(read), genome)
        seconds += time.perf_counter() - start
        if forward and reverse:
            strand = "both"
        elif forward:
            strand = "forward"
        elif reverse:
            strand = "reverse"
        else:
            strand = "no match"
        rows.append({
            "name": name,
            "matches": bool(forward or reverse),
            "count": len(forward) + len(reverse),
            "strand": strand,
            "forward offsets": forward,
            "reverse offsets": reverse,
            "read": read,
        })
    return rows, seconds


def summarise(rows):
    """Counts for the report: forward = matches as it is; reverse = only as revcomp."""
    total = len(rows)
    forward = sum(1 for row in rows if row["forward offsets"])
    reverse = sum(1 for row in rows if row["reverse offsets"] and not row["forward offsets"])
    matched = forward + reverse
    return {"total": total, "matched": matched, "unmatched": total - matched,
            "forward": forward, "reverse": reverse}
