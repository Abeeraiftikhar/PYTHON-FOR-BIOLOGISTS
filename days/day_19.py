

# ==============================================================================
# Day 19: Global Sequence Alignment Scoring (Needleman-Wunsch Logic)
# ==============================================================================

def compute_alignment_score(seq1: str, seq2: str, match: int = 1, mismatch: int = -1, gap: int = -2) -> int:
    """
    Computes a simplified global alignment score between two sequences 
    using linear scoring for matches, mismatches, and gaps.
    """
    s1 = seq1.upper()
    s2 = seq2.upper()
    
    n = len(s1)
    m = len(s2)
    
    # Initialize scoring matrix with dimensions (n+1) x (m+1)
    score_matrix = [[0 for _ in range(m + 1)] for _ in range(n + 1)]
    
    # Initialize gap penalties in the first row and column
    for i in range(n + 1):
        score_matrix[i][0] = i * gap
    for j in range(m + 1):
        score_matrix[0][j] = j * gap
        
    # Fill the dynamic programming matrix
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            # Check match or mismatch score
            if s1[i - 1] == s2[j - 1]:
                diag_score = score_matrix[i - 1][j - 1] + match
            else:
                diag_score = score_matrix[i - 1][j - 1] + mismatch
                
            # Check gap penalties from top or left
            up_score = score_matrix[i - 1][j] + gap
            left_score = score_matrix[i][j - 1] + gap
            
            # Take the maximum score (optimal path)
            score_matrix[i][j] = max(diag_score, up_score, left_score)
            
    # Return the final global alignment score at the bottom-right corner
    return score_matrix[n][m]


if __name__ == "__main__":
    # Reference and variant sequence snippets for alignment scoring
    reference_seq = "AATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGA"
    variant_seq   = "AATCTCCGCAAGAACGGGGAGCCTCACCACGAGCTGCCCCCAGGAGCACTAAGCGA"
    
    header_ref = "Reference TP53 Exon 8"
    header_var = "Variant TP53 Exon 8"
    
    # Execute alignment scoring calculation
    alignment_score = compute_alignment_score(reference_seq, variant_seq, match=2, mismatch=-1, gap=-2)
    
    # Display results
    print("=" * 70)
    print(f"Sequence 1: {header_ref} ({len(reference_seq)} bp)")
    print(f"Sequence 2: {header_var} ({len(variant_seq)} bp)")
    print("-" * 70)
    print(f"Scoring Parameters     : Match=+2 | Mismatch=-1 | Gap=-2")
    print(f"Global Alignment Score : {alignment_score}")
    print("=" * 70)