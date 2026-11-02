
# ==============================================================================
# Day 18: Pairwise Sequence Comparison & Text Dot Plot Matrix Generator
# ==============================================================================

def generate_dotplot(seq1: str, seq2: str, window_size: int = 1, threshold: int = 1) -> list[str]:
    """
    Generates a text-based dot plot matrix comparing two DNA sequences 
    using a sliding window match approach.
    """
    s1 = seq1.upper()
    s2 = seq2.upper()
    
    matrix_lines = []
    
    # Header row representing Sequence 2 along the X-axis
    header_row = " " * 6 + " " + " ".join(list(s2))
    matrix_lines.append(header_row)
    matrix_lines.append(" " * 6 + "+" + "--" * len(s2))
    
    # Iterate through Sequence 1 along the Y-axis
    for i in range(len(s1) - window_size + 1):
        window1 = s1[i:i+window_size]
        row_chars = []
        
        for j in range(len(s2) - window_size + 1):
            window2 = s2[j:j+window_size]
            
            # Count identical base matches within the current window
            matches = sum(1 for a, b in zip(window1, window2) if a == b)
            
            if matches >= threshold:
                row_chars.append("*")
            else:
                row_chars.append(" ")
                
        row_str = f"{s1[i]:3s} | " + " ".join(row_chars)
        matrix_lines.append(row_str)
        
    return matrix_lines


if __name__ == "__main__":
    # Reference and variant sequence snippets for comparison
    reference_seq = "AATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGA"
    variant_seq   = "AATCTCCGCAAGAACGGGGAGCCTCACCACGAGCTGCCCCCAGGAGCACTAAGCGA"
    
    header_ref = "Reference TP53 Exon 8"
    header_var = "Variant TP53 Exon 8"
    
    # Execute dot plot comparison
    dotplot_matrix = generate_dotplot(reference_seq, variant_seq, window_size=1, threshold=1)
    
    # Display alignment preview
    print("=" * 75)
    print(f"Sequence 1 (Y-Axis): {header_ref} ({len(reference_seq)} bp)")
    print(f"Sequence 2 (X-Axis): {header_var} ({len(variant_seq)} bp)")
    print("=" * 75)
    
    for line in dotplot_matrix[:25]:
        print(line)
        
    print("...")
    print("[Matrix truncated for terminal width]")
    print("=" * 75)