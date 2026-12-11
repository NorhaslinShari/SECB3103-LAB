from itertools import combinations
from collections import Counter
import math
import json
import glob
import os
import pandas as pd

MATCH = 2
MISMATCH = -1
GAP = -2
 

def pairwise_align(seq1, seq2):
    """
    Needleman-Wunsch global alignment.
    Returns aligned_seq1, aligned_seq2.
    """
    m = len(seq1)
    n = len(seq2)

    score = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        score[i][0] = i * GAP

    for j in range(n + 1):
        score[0][j] = j * GAP

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            match_score = MATCH if seq1[i - 1] == seq2[j - 1] else MISMATCH

            diag = score[i - 1][j - 1] + match_score
            up = score[i - 1][j] + GAP
            left = score[i][j - 1] + GAP

            score[i][j] = max(diag, up, left)

    aligned1 = []
    aligned2 = []

    i = m
    j = n

    while i > 0 and j > 0:
        match_score = MATCH if seq1[i - 1] == seq2[j - 1] else MISMATCH

        if score[i][j] == score[i - 1][j - 1] + match_score:
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif score[i][j] == score[i - 1][j] + GAP:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    while i > 0:
        aligned1.append(seq1[i - 1])
        aligned2.append("-")
        i -= 1

    while j > 0:
        aligned1.append("-")
        aligned2.append(seq2[j - 1])
        j -= 1

    return (
        "".join(reversed(aligned1)),
        "".join(reversed(aligned2)),
    )


def propagate_gaps(aligned_seq, old_centre, new_centre):
    """
    Re-align an existing sequence in the MSA to match new_centre
    after a new pairwise alignment introduces gaps into old_centre.
    """
    result = []
    old_idx = 0

    for c_new in new_centre:
        if c_new == "-":
            if old_idx < len(old_centre) and old_centre[old_idx] == "-":
                # Gap already existed in old_centre -> take character from aligned_seq
                result.append(aligned_seq[old_idx])
                old_idx += 1
            else:
                # Newly inserted gap in centre -> insert '-' across the MSA
                result.append("-")
        else:
            # Non-gap character in new_centre corresponds to the next char in old_centre
            while old_idx < len(old_centre) and old_centre[old_idx] == "-":
                result.append(aligned_seq[old_idx])
                old_idx += 1

            if old_idx < len(aligned_seq):
                result.append(aligned_seq[old_idx])
                old_idx += 1
            else:
                result.append("-")

    # Append any trailing characters if aligned_seq is longer than old_centre
    while old_idx < len(aligned_seq):
        result.append(aligned_seq[old_idx])
        old_idx += 1

    return "".join(result)


def build_msa(sequences):
    """
    Centre-star style MSA using the first sequence
    as the centre sequence.
    """
    sequences = [s for s in sequences if s]

    if not sequences:
        return []
    if len(sequences) == 1:
        return sequences

    centre = sequences[0]
    aligned_sequences = [centre]

    for seq in sequences[1:]:
        new_centre, aligned_seq = pairwise_align(centre, seq)

        if new_centre != centre:
            aligned_sequences = [
                propagate_gaps(existing_seq, centre, new_centre)
                for existing_seq in aligned_sequences
            ]
            centre = new_centre
            aligned_sequences[0] = centre

        aligned_sequences.append(aligned_seq)

    max_len = max(len(seq) for seq in aligned_sequences)
    return [seq.ljust(max_len, "-") for seq in aligned_sequences]


def sp_score(alignment):
    if not alignment or not alignment[0]:
        return 0

    score = 0
    num_cols = len(alignment[0])

    for col in range(num_cols):
        chars = [seq[col] for seq in alignment]

        for a, b in combinations(chars, 2):
            if a == "-" or b == "-":
                score += GAP
            elif a == b:
                score += MATCH
            else:
                score += MISMATCH

    return score


def column_entropy(column):
    residues = [c for c in column if c != "-"]

    if not residues:
        return 0.0

    counts = Counter(residues)
    total = len(residues)

    entropy = 0.0
    for count in counts.values():
        p = count / total
        entropy -= p * math.log2(p)

    return entropy


def conservation_score(alignment):
    if not alignment or not alignment[0]:
        return 0.0

    max_entropy = math.log2(20)
    scores = []

    num_seqs = len(alignment)
    num_cols = len(alignment[0])

    for col in range(num_cols):
        column = [seq[col] for seq in alignment]
        gap_fraction = column.count("-") / num_seqs

        if gap_fraction > 0.5:
            continue

        entropy = column_entropy(column)
        scores.append(max_entropy - entropy)

    if not scores:
        return 0.0

    return sum(scores) / len(scores)


def extract_sequences(family_data):
    if isinstance(family_data, dict):
        items = family_data.values()
    elif isinstance(family_data, list):
        items = family_data
    else:
        return []

    sequences = []
    for entry in items:
        if isinstance(entry, dict):
            seq = entry.get("sequence")
            if isinstance(seq, str) and seq.strip():
                sequences.append(seq.strip())
    return sequences


if __name__ == "__main__":
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))

    family_files = sorted(
        glob.glob(
            os.path.join(BASE_DIR, "..", "data", "families", "*.json")
        )
    )

    print("Found files:", len(family_files))
    if len(family_files) != 21:
        print(
            f"Warning: expected 21 protein family files, found {len(family_files)}."
        )

    results = []

    for file in family_files:
        print(f"\nProcessing {os.path.basename(file)}")

        with open(file, "r", encoding="utf-8") as f:
            family = json.load(f)

        sequences = extract_sequences(family)

        if len(sequences) < 2:
            print("Skipping: fewer than 2 sequences.")
            continue

        alignment = build_msa(sequences)
        sp = sp_score(alignment)
        conservation = conservation_score(alignment)

        results.append(
            {
                "family": os.path.basename(file),
                "sp_score": sp,
                "conservation_score": round(conservation, 4),
            }
        )

        print(f"SP Score: {sp}")
        print(f"Conservation Score: {conservation:.4f}")

    results_df = pd.DataFrame(results)

    results_file = os.path.join(BASE_DIR, "..", "task2_results.csv")
    results_df.to_csv(results_file, index=False)

    print(f"\nResults saved to {results_file}")

    test_alignment = ["GA-TT", "GACTT", "GA-TA"]
    print("Test SP:", sp_score(test_alignment))
    print("Test Entropy (KKVE):", column_entropy("KKVE"))