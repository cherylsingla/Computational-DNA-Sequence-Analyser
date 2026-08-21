import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from sequence_utils import gc_count, nuc_frequency
from mutation_analysis import compare_seq

# plotting a nucleotide frequency bar chart
def plot_frequency(a_count, t_count, g_count, c_count):
    x = np.array(["A", "T", "G", "C"])  
    y = np.array([a_count, t_count, g_count, c_count])  
    plt.bar(x, y, color='r', width=0.5)
    plt.title("Nucleotide Frequency")
    plt.xlabel("Nucleotides")
    plt.ylabel("Frequency") 
    plt.savefig("../output/nuc_freq.png") 
    plt.show()

# plotting gc count scatter plot
def plot_gc(seq_arr):
    gc_arr=[]
    for i in range(0,len(seq_arr)):
        gc_arr.append(gc_count(seq_arr[i]))
    x = range(1, len(seq_arr)+1) 
    y = gc_arr
    plt.scatter(x, y)
    plt.title("GC Percentage of various sequences")
    plt.xlabel("Sequence Number")
    plt.ylabel("GC Percentage")  
    plt.savefig("../output/gc_count.png")
    plt.show()

# plotting mutation data scatter plot
def plot_mutation(seq_sample_arr,seq_mutated_arr):
    mutation_arr=[]
    for i in range(0,len(seq_sample_arr)):
        mutation_arr.extend(compare_seq(seq_sample_arr[i],seq_mutated_arr[i]))
    x = mutation_arr
    y = np.ones(len(mutation_arr))
    plt.scatter(x, y)
    plt.title("Mutation positions in different sequences")
    plt.xlabel("Nucleotide Position")
    plt.ylabel("Mutation Presence")  
    plt.savefig("../output/mut_freq.png")
    plt.show()