


# ==============================================================================
# PROJECT: Automated Gene Sequence QC & Profiler Pipeline
# ==============================================================================


# ------------------------------------------------------------------------------
# STEP 1: DEFINING REUSABLE BIOINFORMATICS FUNCTIONS 
# ------------------------------------------------------------------------------


def analyze_sequence(dna_seq):
    """
    Cleans sequence, transcribes to RNA, calculates GC/AT percentages,
    and identifies start/stop codons.
    """
    clean_seq = dna_seq.strip().upper()
    seq_length = len(clean_seq)
    
    # Edge case: Empty sequence check
    if seq_length == 0:
        return None


    # Calculate Nucleotide Metrics
    g_count = clean_seq.count("G")
    c_count = clean_seq.count("C")
    a_count = clean_seq.count("A")
    t_count = clean_seq.count("T")

    gc_content = ((g_count + c_count) / seq_length) * 100
    at_content = ((a_count + t_count) / seq_length) * 100



    # Sequence Features
    has_start_codon = clean_seq.startswith("ATG")
    stop_codons = ["TAA", "TAG", "TGA"]
    has_stop_codon = clean_seq[-3:] in stop_codons
    rna_transcript = clean_seq.replace("T", "U")


    return {
        "length": seq_length,
        "gc_content": gc_content,
        "at_content": at_content,
        "has_start": has_start_codon,
        "has_stop": has_stop_codon,
        "rna": rna_transcript
    }



# ------------------------------------------------------------------------------
# STEP 2: CREATE SAMPLE MULTI-FASTA DATA FILE 
# ------------------------------------------------------------------------------


raw_fasta_data = """>S73723.1 Homo sapiens BRCA1 exon fragment 
ATGCTGAGTTTGTGTGTGAACGGACACTGAAATATTTTCTAGGAATTGCGGGAGGAAAAT
GGGTAGTTAGCTATTTCTGGTGTAACCCATTCAATTTCATCATTTGAACAGACTACTGGC
TTAACAGAAGAATCTGGCAACATACCAAAGTCACACACATTGGAAGCAGAAGACAAAATC
AATAAAACCAACCCACCAACCCACCAACCCCAC

>J01636.1 Escherichia coli lacZ region 
GACCATGATTACGCCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACC
GAGCTCGAATTCGTAATCATGGTCATAGCTGTTTCCTGTGTGAAATTGTTATCCGCTCAC
AATTCCACACAACATACGAGCCGGAAGCATAAAGTGTAAAGCCTGGGGTGCCTAATGAGT
GAGCTAACTCACATTAATTGCGTTGCGCTCACTGCCCGCTTTCCAGTCGG

>V01314.1 Saccharomyces cerevisiae TRP1 fragment 
ATGTCTGTTATTAACGTCACAGCCAAAAGAACAGTAGAAGAACTAAAGGCAGAGTTACCA
AAAGTAGAAGAAGCTCTTGAGGAAGCATTCAAAGAAGTTGGTCAAAAGTTCAAAGAAGTT
TCTGAAGAAGTTGAAGACATCACCGAAGCTGTTGAAAAGGTTGCTCAAGAAGTTGAAAAA
GTTGGTCAAGAAGTTGAAAAGGTTGGTGAAGTTTCCGAAGTTTCTGAGGAAGCTGAAGAA
GTTGAAAAAGTTGCAGAAGTTTAA

>X82259.1 Drosophila melanogaster eyeless exon fragment 
ATGCAGAACCACTACGGCAACGGACAGTATAACGGCGGCTACAACGGCAACTACAACGGC
TACAGCGGCTACAACGGCTACAACGGCTACAGCGGCTACAAAGGCTATTCAGACAGCGGC
TACGGCGGCGGATACGGACAGTACTCGCAAGGAAACCAATACTTCCAAGGCTACCAGCAA
TACTCCAACCAAGGCTACCAGTCGTACAGCCAGCAGAATTACTACGACCAAGGCGGCTAC
GGACAACAAAACCAGTACTCCAGCCAAAACGGTGGCTATTACTAA
"""

input_fasta = "raw_sequences.fasta"
with open(input_fasta, "w") as file:
    file.write(raw_fasta_data)

print("✅ Step 1: Input FASTA file created successfully!")



# ------------------------------------------------------------------------------
# STEP 3: READ, PARSE, AND PROCESS MULTI-LINE SEQUENCES 
# ------------------------------------------------------------------------------


passed_qc_samples = []  
failed_count = 0
current_header = ""
current_seq_parts = [] # Buffer to hold multi-line parts

print("\n--- RUNNING GENE SEQUENCE QC PIPELINE ---")


with open(input_fasta, "r") as file:
    for line in file:
        line_clean = line.strip()
        
        # Skip empty lines
        if not line_clean:
            continue
            
        if line_clean.startswith(">"):
            # 1. Evaluate the PREVIOUS sequence (if one exists in the buffer)
            if current_header:
                full_sequence = "".join(current_seq_parts)
                metrics = analyze_sequence(full_sequence)
                
                if metrics["length"] >= 10 and metrics["has_start"]:
                    passed_qc_samples.append({
                        "header": current_header,
                        "length": metrics["length"],
                        "gc": metrics["gc_content"],
                        "at": metrics["at_content"],
                        "rna": metrics["rna"]
                    })
                    print(f"[PASS] {current_header} | Length: {metrics['length']} bp | GC: {metrics['gc_content']:.1f}%")
                else:
                    failed_count += 1
                    print(f"[FAIL] {current_header} | Short length or missing ATG start codon.")
            
            # 2. Start a NEW sequence record
            current_header = line_clean[1:]  # Strip '>'
            current_seq_parts = []           # Reset the sequence buffer
            
        else:
            # Accumulate the sequence lines
            current_seq_parts.append(line_clean)


    # 3. Evaluate the VERY LAST sequence in the file!
    if current_header:
        full_sequence = "".join(current_seq_parts)
        metrics = analyze_sequence(full_sequence)
        if metrics["length"] >= 10 and metrics["has_start"]:
            passed_qc_samples.append({
                "header": current_header,
                "length": metrics["length"],
                "gc": metrics["gc_content"],
                "at": metrics["at_content"],
                "rna": metrics["rna"]
            })
            print(f"[PASS] {current_header} | Length: {metrics['length']} bp | GC: {metrics['gc_content']:.1f}%")
        else:
            failed_count += 1
            print(f"[FAIL] {current_header} | Short length or missing ATG start codon.")



# ------------------------------------------------------------------------------
# STEP 4: GENERATE EXPORT REPORTS 
# ------------------------------------------------------------------------------


csv_output = "qc_passed_genes.csv"
with open(csv_output, "w") as csv_file:
    csv_file.write("Gene_Header,Length_bp,GC_Content_Pct,AT_Content_Pct,RNA_Transcript\n")
    for sample in passed_qc_samples:
        row = f"{sample['header']},{sample['length']},{sample['gc']:.2f},{sample['at']:.2f},{sample['rna']}\n"
        csv_file.write(row)



report_output = "pipeline_summary.txt"
with open(report_output, "w") as report:
    report.write("=====================================================\n")
    report.write("   GENE QC & PROFILER PIPELINE - RUN SUMMARY REPORT  \n")
    report.write("=====================================================\n\n")
    report.write(f"Total Sequences Filtered (Passed QC): {len(passed_qc_samples)}\n")
    report.write(f"Total Sequences Rejected (Failed QC): {failed_count}\n\n")
    
    if len(passed_qc_samples) > 0:
        avg_gc = sum(s["gc"] for s in passed_qc_samples) / len(passed_qc_samples)
        report.write(f"Average GC Content of Passed Genes: {avg_gc:.2f}%\n")



print(f"\n🎉 PIPELINE COMPLETE!")
print(f"📁 Passed samples saved to: '{csv_output}'")
print(f"📄 Summary report saved to: '{report_output}'")