

# ==============================================================================
# Day 14: DNA Transcription & Protein Translation
# ==============================================================================

def transcribe_dna_to_rna(dna_sequence: str) -> str:
    """Transcribes a DNA sequence into mRNA by replacing Thymine (T) with Uracil (U)."""
    return dna_sequence.upper().replace('T', 'U')


def translate_rna_to_protein(rna_sequence: str) -> str:
    """Translates an mRNA sequence into a polypeptide string using standard codons."""
    gencode = {
        'UUU': 'F', 'UUC': 'F', 'UUA': 'L', 'UUG': 'L',
        'UCU': 'S', 'UCC': 'S', 'UCA': 'S', 'UCG': 'S',
        'UAU': 'Y', 'UAC': 'Y', 'UAA': '*', 'UAG': '*',
        'UGU': 'C', 'UGC': 'C', 'UGA': '*', 'UGG': 'W',
        'CUU': 'L', 'CUC': 'L', 'CUA': 'L', 'CUG': 'L',
        'CCU': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'CAU': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGU': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AUU': 'I', 'AUC': 'I', 'AUA': 'I', 'AUG': 'M',
        'ACU': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'AAU': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGU': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GUU': 'V', 'GUC': 'V', 'GUA': 'V', 'GUG': 'V',
        'GCU': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'GAU': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGU': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    }
    
    protein = []
    # Process sequence in non-overlapping codon triplets (3 nucleotides)
    for i in range(0, len(rna_sequence) - 2, 3):
        codon = rna_sequence[i:i+3]
        amino_acid = gencode.get(codon, 'X')  # 'X' for unknown or degenerate codons
        if amino_acid == '*':
            break  # Terminate translation at stop codon
        protein.append(amino_acid)
        
    return "".join(protein)


if __name__ == "__main__":
    # NCBI TP53 sequence snippet (Exon 8 / Isolate 9F)
    header = "MH366472.1 Homo sapiens isolate 9F TP53 (TP53) gene, exon 8"
    original_dna = "AATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGA"
    
    # Pipeline execution: DNA -> mRNA -> Protein
    rna = transcribe_dna_to_rna(original_dna)
    protein = translate_rna_to_protein(rna)
    
    # Display results
    print("=" * 70)
    print(f"Header   : {header}")
    print(f"DNA      : {original_dna} ({len(original_dna)} bp)")
    print(f"mRNA     : {rna} ({len(rna)} nt)")
    print(f"Protein  : {protein} ({len(protein)} aa)")
    print("=" * 70)