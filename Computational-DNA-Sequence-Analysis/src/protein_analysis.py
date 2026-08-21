from Bio import SeqIO

# converting dna sequence to protein sequence and writing the results to protein_output
def protein_seq(seq_arr):
    with open("../output/protein_output.txt","w") as file:
        for i in range(0,len(seq_arr)):
            protein_seq=seq_arr[i].translate(to_stop=True)
            file.write(f"Protein Sequence: {protein_seq}\n")
            file.write(f"Protein Length: {len(protein_seq)}\n\n")

# finding the coding part from sequence acc to a given reading frame      
def coding_region(seq,reading_frame):
    coding_seq_start=False
    coding_seq=[]
    sequence=seq.upper()
    i=reading_frame
    while(i<len(seq)-2):
        codon = sequence[i:i+3]
        if (codon=="ATG"):
            coding_seq_start= True
        if (codon =="TAA" or codon=="TAG" or codon == "TGA"):
            coding_seq_start= False
        if coding_seq_start:
            coding_seq.append(codon)       
        i+=3
    return coding_seq
