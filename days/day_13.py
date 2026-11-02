# ==============================================================================
# Day 13: Single-Sequence Reverse Complement Generator 
# ==============================================================================

def reverse_complement(sequence: str) -> str:
    """
    Generates the true biological reverse complement of a DNA sequence.
    Handles standard bases (A, T, C, G) and preserves case while mapping correctly.
    """
    trans_table = str.maketrans("ATCGatcgNn", "TAGCtagcNn")
    comp_seq = sequence.translate(trans_table)
    rev_comp_seq = comp_seq[::-1]
    return rev_comp_seq


if __name__ == "__main__":
    # NCBI TP53 sequence snippet (Exon 8 / Isolate 9F)
    header = "MH366472.1 Homo sapiens isolate 9F TP53 (TP53) gene, exon 8"
    original_seq = "AATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGA"
    
    # Generate reverse complement
    rc_seq = reverse_complement(original_seq)
    
    # Display results
    print("=" * 70)
    print(f"Header   : {header}")
    print(f"Original : {original_seq} ({len(original_seq)} bp)")
    print(f"Rev Comp : {rc_seq} ({len(rc_seq)} bp)")
    print("=" * 70)