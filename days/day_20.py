

# ==============================================================================
# Day 20: Pairwise Local Sequence Alignment (Smith-Waterman Logic)
# ==============================================================================

def compute_local_alignment(seq1: str, seq2: str, match: int = 2, mismatch: int = -1, gap: int = -2) -> tuple[int, tuple[int, int]]:
    """
    Computes local sequence alignment scoring between two sequences 
    using Smith-Waterman dynamic programming logic (resetting negative scores to 0).
    Returns the maximum alignment score and its matrix coordinates.
    """
    s1 = seq1.upper()
    s2 = seq2.upper()
    
    n = len(s1)
    m = len(s2)
    
    # Initialize scoring matrix with dimensions (n+1) x (m+1) filled with 0s
    score_matrix = [[0 for _ in range(m + 1)] for _ in range(n + 1)]
    
    max_score = 0
    max_pos = (0, 0)
    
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
            
            # Smith-Waterman core logic: floor score at 0 to focus on local regions
            cell_score = max(0, diag_score, up_score, left_score)
            score_matrix[i][j] = cell_score
            
            # Track peak score and its terminal cell index
            if cell_score > max_score:
                max_score = cell_score
                max_pos = (i, j)
                
    return max_score, max_pos


if __name__ == "__main__":
    # Sequence snippets containing conserved motifs surrounded by divergent regions
    reference_seq = "GCATGCGAATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGATTTACG"
    target_seq    = "TTTGAATCTCCGCAAGAACGGGGAGCCTCACCACGAGCTGCCCCCAGGAGCACTAAGCGACCCGGG"
    
    header_ref = "Reference Target Region"
    header_tar = "Query Variant Region"
    
    # Execute local alignment scoring calculation
    local_score, peak_coord = compute_local_alignment(reference_seq, target_seq, match=3, mismatch=-2, gap=-2)
    
    # Display alignment preview
    print("=" * 70)
    print(f"Sequence 1 (Ref): {header_ref} ({len(reference_seq)} bp)")
    print(f"Sequence 2 (Query): {header_tar} ({len(target_seq)} bp)")
    print("-" * 70)
    print(f"Scoring Parameters     : Match=+3 | Mismatch=-2 | Gap=-2")
    print(f"Max Local Align Score  : {local_score}")
    print(f"Peak Matrix Index (i,j): {peak_coord}")
    print("=" * 70)