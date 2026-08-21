from Bio import SeqIO

from sequence_utils import (
    check_sequence,gc_count,rev_complement, nuc_frequency,length_analysis 
    )

from protein_analysis import protein_seq , coding_region
from mutation_analysis import compare_seq

from visualization import (
    plot_frequency,plot_gc,plot_mutation
    )

# reading from file
def read_fasta(filepath):
    return SeqIO.parse(filepath, "fasta")

# creating sample sequences
sample_records = list(read_fasta("../data/sample.fasta"))

seq_arr = []

# checking if seq is valid or not
for record in sample_records:
    seq = record.seq

    if check_sequence(seq):
        seq_arr.append(seq)

lengths = []

# printing diff functions from sequence_utils like gc count,reverse complement,nucleotide frequency
for seq in seq_arr:
    lengths.append(len(seq))

    print("GC Content:",gc_count(seq))
    print("Reverse Complement:", rev_complement(seq))

    print("A Frequency:",nuc_frequency("A", seq))
    print("T Frequency:",nuc_frequency("T", seq))
    print("G Frequency:",nuc_frequency("G", seq))
    print("C Frequency:",nuc_frequency("C", seq))

    print("ORF (Frame 0):", coding_region(seq, 0))
    print()

# printing length analysises
print("Minimum Length:", length_analysis(lengths,"Minimum length"))
print("Maximum Length:", length_analysis(lengths,"Maximum length"))
print("Average Length:", length_analysis(lengths,"Average length"))

# defining protein seq from dna seq
protein_seq(seq_arr)

# plotting nucleotide frequency scatter plot
if len(seq_arr) > 0:
    seq = seq_arr[0]

    plot_frequency(
        nuc_frequency("A",seq),nuc_frequency("T",seq),nuc_frequency("G",seq),nuc_frequency("C",seq)
    )

# plotting gc count scatter plot
plot_gc(seq_arr)

sample_mutation_records = list(read_fasta("../data/mutated.fasta"))

mutated_arr = []

# checking sequences for mutation
for record in sample_mutation_records:
    seq = record.seq

    if check_sequence(seq):
        mutated_arr.append(seq)

# plotting mutation analysis scatter plot
if len(seq_arr) == len(mutated_arr):
    plot_mutation(seq_arr, mutated_arr)

    for i in range(len(seq_arr)):
        compare_seq(seq_arr[i], mutated_arr[i])

print("Analysis Completed")