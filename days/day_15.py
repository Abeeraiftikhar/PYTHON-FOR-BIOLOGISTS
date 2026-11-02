# ==============================================================================
# Day 15: Six-Frame Translation & ORF Analysis
# ==============================================================================

def reverse_complement(sequence: str) -> str:
    """Generates the reverse complement of a DNA sequence."""
    trans_table = str.maketrans("ATCGatcgNn", "TAGCtagcNn")
    return sequence.translate(trans_table)[::-1]


def translate_dna(dna_sequence: str) -> str:
    """Translates a DNA sequence into amino acids using the standard genetic code."""
    gencode = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GTT': 'V', 'GTC': 'V', 'Gta': 'V', 'GTG': 'V',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    }
    
    protein = []
    for i in range(0, len(dna_sequence) - 2, 3):
        codon = dna_sequence.upper()[i:i+3]
        amino_acid = gencode.get(codon, 'X')
        if amino_acid == '*':
            protein.append('*')
            break
        protein.append(amino_acid)
    return "".join(protein)


def six_frame_translation(dna_sequence: str) -> dict[str, str]:
    """Translates a DNA sequence across all 6 reading frames (+1, +2, +3, -1, -2, -3)."""
    frames = {}
    rc_seq = reverse_complement(dna_sequence)
    
    # Forward frames (+1, +2, +3)
    for offset in range(3):
        frame_num = offset + 1
        frames[f"+{frame_num}"] = translate_dna(dna_sequence[offset:])
        
    # Reverse frames (-1, -2, -3)
    for offset in range(3):
        frame_num = offset + 1
        frames[f"-{frame_num}"] = translate_dna(rc_seq[offset:])
        
    return frames


if __name__ == "__main__":
    # Authentic NCBI TP53 sequence snippet (Exon 8 / Isolate 9F)
    header = "MH366472.1 Homo sapiens isolate 9F TP53 (TP53) gene, exon 8"
    original_dna = "AATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGA"
    
    # Execute six-frame translation
    translations = six_frame_translation(original_dna)
    
    # Display results
    print("=" * 70)
    print(f"Header : {header}")
    print(f"DNA    : {original_dna} ({len(original_dna)} bp)")
    print("-" * 70)
    for frame, peptide in translations.items():
        print(f"Frame {frame:2s} : {peptide}")
    print("=" * 70)