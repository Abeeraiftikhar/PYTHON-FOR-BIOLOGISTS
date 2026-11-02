# ==============================================================================
# Day 16: Open Reading Frame (ORF) Extraction & Coordinate Mapping
# ==============================================================================

def find_orfs(dna_sequence: str, min_protein_length: int = 10) -> list[dict]:
    """
    Scans a DNA sequence for Open Reading Frames (ORFs) defined by 
    Start (ATG) and Stop (TAA, TAG, UGA/TGA) codons on the forward strand.
    """
    seq = dna_sequence.upper()
    orfs = []
    
    # Scan frame by frame (+1, +2, +3)
    for frame in range(3):
        i = frame
        while i < len(seq) - 2:
            codon = seq[i:i+3]
            if codon == "ATG":
                start_pos = i
                # Look for the next stop codon in the same frame
                j = i + 3
                while j < len(seq) - 2:
                    stop_codon = seq[j:j+3]
                    if stop_codon in ["TAA", "TAG", "TGA"]:
                        orf_seq = seq[start_pos:j+3]
                        amino_acid_length = len(orf_seq) // 3
                        
                        if amino_acid_length >= min_protein_length:
                            orfs.append({
                                "frame": frame + 1,
                                "start": start_pos + 1,  # 1-based biological coordinate
                                "end": j + 3,
                                "length_bp": len(orf_seq),
                                "length_aa": amino_acid_length,
                                "sequence": orf_seq
                            })
                        break
                    j += 3
            i += 3
            
    return orfs


if __name__ == "__main__":
    # Authentic NCBI TP53 sequence snippet (Exon 8 / Isolate 9F)
    header = "MH366472.1 Homo sapiens isolate 9F TP53 (TP53) gene, exon 8"
    original_dna = "AATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGAATGGCCATCTACA"
    
    # Execute ORF extraction
    detected_orfs = find_orfs(original_dna, min_protein_length=5)
    
    # Display results
    print("=" * 70)
    print(f"Header : {header}")
    print(f"DNA    : {original_dna} ({len(original_dna)} bp)")
    print("-" * 70)
    print(f"Detected ORFs: {len(detected_orfs)}")
    
    for idx, orf in enumerate(detected_orfs, 1):
        print(f"[{idx}] Frame: +{orf['frame']} | Coords: {orf['start']}..{orf['end']} | "
              f"Size: {orf['length_bp']} bp ({orf['length_aa']} aa)")
        print(f"    Seq: {orf['sequence']}")
    print("=" * 70)