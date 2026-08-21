from Bio import SeqIO

# comparing two sequences and writing results to mutation_report
def compare_seq(seq_1,seq_2):
    sequence_1=seq_1.upper()
    sequence_2=seq_2.upper()
    diff_seq_index=[]
    diff_seq_1=[]
    diff_seq_2=[]
    if (len(seq_1) != len(seq_2)):
        return 0
    for i in range (0,len(seq_1)):
        if (sequence_1[i] != sequence_2[i]):
            diff_seq_index.append(i)
            diff_seq_1.append(sequence_1[i])
            diff_seq_2.append(sequence_2[i])
    with open("../output/mutation_report.txt","w") as file:
         file.write(f"Sequence 1:{sequence_1}\n")
         file.write(f"Sequence 2:{sequence_2}\n")
         file.write(f"Total No of Mismatched Positions: {len(diff_seq_index)}\n\n")
         for i in range (0,len(diff_seq_index)):
            file.write(f"Position {diff_seq_index[i]+1}: {diff_seq_1[i]} -> {diff_seq_2[i]}\n")
    return diff_seq_index


