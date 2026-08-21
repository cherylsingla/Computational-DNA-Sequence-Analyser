from Bio import SeqIO

# checking if sequence is valid or not
def check_sequence(seq):
        sequence=seq.upper()
        if(len(seq) == 0):
            print("No sequence exists")
            return False
        elif(len(sequence) != sequence.count("A")+sequence.count("T")+sequence.count("G")+sequence.count("C")):
            print("Invalid nucleotides in Sequence")
            return False
        return True

# finding gc count of a sequence
def gc_count(seq):
     sequence=seq.upper()
     g_count=sequence.count("G")
     c_count=sequence.count("C")
     return ((g_count+c_count)*100) / len(seq)

# reverse complement of a sequence
def rev_complement(seq):
     return seq.reverse_complement()

# diff nucleotide frequencies in  the sequence
def nuc_frequency(nucleotide,seq):
     l=len(seq)
     sequence=seq.upper()
     if(nucleotide == "A"):
          return sequence.count("A")/l
     elif(nucleotide == "G"):
          return sequence.count("G")/l 
     elif(nucleotide == "T"):
          return sequence.count("T")/l 
     elif(nucleotide == "C"):
          return sequence.count("C")/l  
     
# doing length analysis of an array of sequences
def length_analysis(nuc_arr,thing):
    if(thing=="Minimum length"):
         return min(nuc_arr)
    elif(thing=="Maximum length"):
         return max(nuc_arr)
    elif(thing=="Average length"):
         return sum(nuc_arr)/len(nuc_arr)




        
    