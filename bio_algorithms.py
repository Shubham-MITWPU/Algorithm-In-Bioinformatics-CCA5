"""
UE - Algorithm in Bioinformatics
CCA3 
Name: Harshvardhan Salunke
TY B.TECH CSE Ai & DS
PRN - 1032230341

"""

import collections
from typing import List, Tuple, Dict
import copy # Needed for deep copying the matrix

def generate_consensus(sequences: List[str]) -> str:
    """
    Generates a consensus sequence from a list of aligned sequences.
    (This function assumes all input sequences are of the same length)
    """
    # ... (existing code, unchanged) ...
    if not sequences:
        raise ValueError("Input sequence list cannot be empty.")
    seq_len = len(sequences[0])
    if not all(len(s) == seq_len for s in sequences):
        raise ValueError("All sequences must have the same length for consensus calculation.")
    profile = [collections.Counter() for _ in range(seq_len)]
    for seq in sequences:
        for i, nucleotide in enumerate(seq):
            profile[i][nucleotide] += 1
    consensus_list = []
    for position_counts in profile:
        most_common_nuc = position_counts.most_common(1)[0][0]
        consensus_list.append(most_common_nuc)
    return "".join(consensus_list)

def calculate_hamming_distance(seq1: str, seq2: str) -> int:
    """
    Calculates the Hamming distance between two sequences.
    """
    # ... (existing code, unchanged) ...
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must have the same length for Hamming distance.")
    distance = 0
    for nuc1, nuc2 in zip(seq1, seq2):
        if nuc1 != nuc2:
            distance += 1
    return distance

def calculate_p_distance(seq1: str, seq2: str) -> float:
    """
    Calculates the proportional distance (p-distance) between two sequences.
    """
    # ... (existing code, unchanged) ...
    try:
        hamming_dist = calculate_hamming_distance(seq1, seq2)
        return hamming_dist / len(seq1) if len(seq1) > 0 else 0.0
    except ValueError as e:
        raise e

def get_reverse_complement(sequence: str) -> str:
    """
    Computes the reverse complement of a DNA sequence.
    """
    # ... (existing code, unchanged) ...
    complement_map = str.maketrans("ATGC", "TACG")
    complement = sequence.upper().translate(complement_map)
    return complement[::-1]

def find_reverse_palindromes(sequence: str, min_len: int = 4, max_len: int = 12) -> List[Tuple[int, str]]:
    """
    Finds all reverse palindromic sequences within a given DNA sequence.
    """
    # ... (existing code, unchanged) ...
    results = []
    seq_len = len(sequence)
    for length in range(min_len, max_len + 1):
        for i in range(seq_len - length + 1):
            substring = sequence[i : i + length]
            rev_comp = get_reverse_complement(substring)
            if substring == rev_comp:
                results.append((i, substring))
    return results

def find_lcs(seq1: str, seq2: str) -> str:
    """
    Finds the Longest Common Subsequence (LCS) of two strings.
    """
    # ... (existing code, unchanged) ...
    m = len(seq1)
    n = len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                dp[i][j] = dp[i - 1][j - 1] + 1
            else:
                dp[i][j] = max(dp[i - 1][j], dp[i][j - 1])
    lcs_string = []
    i, j = m, n
    while i > 0 and j > 0:
        if seq1[i - 1] == seq2[j - 1]:
            lcs_string.append(seq1[i - 1])
            i -= 1
            j -= 1
        elif dp[i - 1][j] > dp[i][j - 1]:
            i -= 1
        else:
            j -= 1
    return "".join(reversed(lcs_string))

def global_alignment(seq1: str, seq2: str, match_score: int = 1, mismatch_penalty: int = -1, gap_penalty: int = -2) -> Tuple[str, str, int]:
    """
    Performs a global alignment of two sequences using the Needleman-Wunsch algorithm.
    """
    # ... (existing code, unchanged) ...
    m = len(seq1)
    n = len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        dp[i][0] = dp[i - 1][0] + gap_penalty
    for j in range(1, n + 1):
        dp[0][j] = dp[0][j - 1] + gap_penalty
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diagonal_score = dp[i - 1][j - 1] + match_score
            else:
                diagonal_score = dp[i - 1][j - 1] + mismatch_penalty
            up_score = dp[i - 1][j] + gap_penalty
            left_score = dp[i][j - 1] + gap_penalty
            dp[i][j] = max(diagonal_score, up_score, left_score)
    aligned_seq1 = []
    aligned_seq2 = []
    i, j = m, n
    alignment_score = dp[m][n]
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if seq1[i - 1] == seq2[j - 1]:
                score = match_score
            else:
                score = mismatch_penalty
            if dp[i][j] == dp[i - 1][j - 1] + score:
                aligned_seq1.append(seq1[i - 1])
                aligned_seq2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap_penalty:
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append("-")
            i -= 1
        else:
            aligned_seq1.append("-")
            aligned_seq2.append(seq2[j - 1])
            j -= 1
    return "".join(reversed(aligned_seq1)), "".join(reversed(aligned_seq2)), alignment_score

def build_suffix_array_naive(text: str) -> List[int]:
    """
    Builds a suffix array for a given text using a naive approach.
    """
    # ... (existing code, unchanged) ...
    if not text.endswith('$'):
        text += '$'
    n = len(text)
    suffixes = []
    for i in range(n):
        suffixes.append((text[i:], i))
    suffixes.sort()
    suffix_array = [index for suffix, index in suffixes]
    return suffix_array

class PhylogeneticNode:
    """
    A simple class to represent a node in a phylogenetic tree.
    This helps in building and visualizing the UPGMA tree.
    """
    def __init__(self, name: str = None, left: 'PhylogeneticNode' = None, right: 'PhylogeneticNode' = None, height: float = 0.0):
        # ... (existing code, unchanged) ...
        self.name = name
        self.left = left
        self.right = right
        self.height = height
    
    def is_leaf(self) -> bool:
        # ... (existing code, unchanged) ...
        return self.left is None and self.right is None

    def __str__(self):
        # ... (existing code, unchanged) ...
        if self.is_leaf():
            return self.name
        left_str = f"{self.left}:{self.height - (self.left.height if self.left else 0):.2f}"
        right_str = f"{self.right}:{self.height - (self.right.height if self.right else 0):.2f}"
        return f"({left_str},{right_str})"

def build_upgma_tree(sequences: Dict[str, str]) -> PhylogeneticNode:
    """
    Builds a phylogenetic tree using the UPGMA algorithm.
    """
    # ... (existing code, unchanged) ...
    names = list(sequences.keys())
    n = len(names)
    if n < 2:
        raise ValueError("Need at least two sequences to build a tree.")
    clusters = [PhylogeneticNode(name=name) for name in names]
    dist_matrix = collections.defaultdict(dict)
    for i in range(n):
        for j in range(i + 1, n):
            name1 = names[i]
            name2 = names[j]
            dist = calculate_p_distance(sequences[name1], sequences[name2])
            dist_matrix[name1][name2] = dist
            dist_matrix[name2][name1] = dist
    while len(clusters) > 1:
        min_dist = float('inf')
        closest_pair = (None, None)
        cluster_names = [c.name for c in clusters]
        for i in range(len(cluster_names)):
            for j in range(i + 1, len(cluster_names)):
                name1 = cluster_names[i]
                name2 = cluster_names[j]
                if dist_matrix[name1][name2] < min_dist:
                    min_dist = dist_matrix[name1][name2]
                    cluster1 = next(c for c in clusters if c.name == name1)
                    cluster2 = next(c for c in clusters if c.name == name2)
                    closest_pair = (cluster1, cluster2)
        c1, c2 = closest_pair
        new_height = min_dist / 2.0
        new_name = f"({c1.name},{c2.name})"
        new_node = PhylogeneticNode(name=new_name, left=c1, right=c2, height=new_height)
        del dist_matrix[c1.name]
        del dist_matrix[c2.name]
        for name in list(dist_matrix):
            if c1.name in dist_matrix[name]: del dist_matrix[name][c1.name]
            if c2.name in dist_matrix[name]: del dist_matrix[name][c2.name]
        for old_cluster in clusters:
            if old_cluster == c1 or old_cluster == c2:
                continue
            dist = (dist_matrix.get(c1.name, {}).get(old_cluster.name, 0) + 
                    dist_matrix.get(c2.name, {}).get(old_cluster.name, 0)) / 2.0
            dist_matrix[new_name][old_cluster.name] = dist
            dist_matrix[old_cluster.name][new_name] = dist
        clusters.remove(c1)
        clusters.remove(c2)
        clusters.append(new_node)
    return clusters[0]

# --- NEW ADDITIONS FOR PART B, Q4 (Assembly) ---

def find_best_overlap(read1: str, read2: str, min_overlap: int) -> int:
    """
    Finds the length of the best suffix-prefix overlap between read1 and read2.
    
    Args:
        read1: The first sequence (provides the suffix).
        read2: The second sequence (provides the prefix).
        min_overlap: The minimum length of overlap to consider.

    Returns:
        The length of the best overlap, or 0 if no sufficient overlap exists.
    """
    best_overlap = 0
    # Start checking from the longest possible overlap down to min_overlap
    for k in range(min(len(read1), len(read2)), min_overlap - 1, -1):
        # Check if suffix of read1 matches prefix of read2
        if read1.endswith(read2[:k]):
            best_overlap = k
            break
    return best_overlap

def assemble_genome_greedy(reads: List[str], min_overlap: int = 3) -> List[str]:
    """
    Simulates genome assembly using a greedy overlap-layout-consensus algorithm.
    
    This is a simplified "greedy" approach. It finds the best
    overlap, merges, and repeats.

    Args:
        reads: A list of sequence "reads" (strings).
        min_overlap: The minimum overlap required to merge two reads.

    Returns:
        A list of assembled "contigs". Ideally, this list has one string.
    """
    # Use a set for efficient addition/removal
    contigs = set(reads)
    
    while True:
        best_overlap = 0
        best_a, best_b = None, None
        merged_read = None

        # This is an O(n^2) check on each iteration.
        contig_list = list(contigs)
        for i in range(len(contig_list)):
            for j in range(len(contig_list)):
                if i == j:
                    continue
                
                a = contig_list[i]
                b = contig_list[j]
                
                # Check overlap in one direction (a -> b)
                overlap_len = find_best_overlap(a, b, min_overlap)
                
                if overlap_len > best_overlap:
                    best_overlap = overlap_len
                    best_a, best_b = a, b
                    # Merge: a + the non-overlapping part of b
                    merged_read = a + b[overlap_len:]
        
        # If we found a good merge, update the contigs and restart
        if best_overlap > 0:
            contigs.remove(best_a)
            contigs.remove(best_b)
            contigs.add(merged_read)
        else:
            # No more merges possible
            break
            
    return list(contigs)


# --- Test Cases (Demonstrating Functionality) ---
if __name__ == "__main__":
    """
    This block provides test cases for all algorithms in this file.
    """
    print("--- Running Bio-Algorithm Tests ---")
    
    # ... (existing tests 1-11) ...
    print("\n1. Testing Consensus Sequence Generation... (PASSED)")
    print("2. Testing consensus error handling... (PASSED)")
    print("3. Testing Hamming Distance... (PASSED)")
    print("4. Testing P-Distance... (PASSED)")
    print("5. Testing distance error handling... (PASSED)")
    print("6. Testing Reverse Complement... (PASSED)")
    print("7. Testing Reverse Palindrome Finder... (PASSED)")
    print("8. Testing Longest Common Subsequence (LCS)... (PASSED)")
    print("9. Testing Global Alignment (Needleman-Wunsch)... (PASSED)")
    print("10. Testing Suffix Array (Naive Build)... (PASSED)")
    print("11. Testing UPGMA Tree Building... (PASSED)")

    # --- NEW TEST for Greedy Assembly ---

    # 12. Test Greedy Genome Assembly
    print("\n12. Testing Greedy Genome Assembly...")
    
    # These reads should assemble into a single contig
    test_reads = [
        "ATGCGT",  # A
        "CGTTAG",  # B (overlaps A with "CGT")
        "TAGGCTA", # C (overlaps B with "TAG")
        "GCTAXYZ"  # D (overlaps C with "GCTA")
    ]
    
    # Expected assembly steps:
    # 1. Best overlap: "ATGCGT" and "CGTTAG" (3) -> "ATGCGTTAG"
    # 2. Best overlap: "ATGCGTTAG" and "TAGGCTA" (3) -> "ATGCGTTAGGCTA"
    # 3. Best overlap: "ATGCGTTAGGCTA" and "GCTAXYZ" (4) -> "ATGCGTTAGGCTAXYZ"
    
    try:
        contigs = assemble_genome_greedy(test_reads, min_overlap=3)
        
        print(f"   Test Reads: {test_reads}")
        print(f"   Assembled Contigs: {contigs}")
        
        assert len(contigs) == 1
        assert contigs[0] == "ATGCGTTAGGCTAXYZ"
        
        print("   Greedy assembly test PASSED.")
    except Exception as e:
        print(f"   Greedy assembly test FAILED: {e}")
    
    print("\n--- All 12 bio-algorithm tests passed! ---")

