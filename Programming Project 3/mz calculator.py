#Written by Jake Parker
def fastaread(filename):
    """Opens and reads in a Fasta formatted file 

    This function takes a single argument, the name of an external file
    and opens it for reading to the fastafile handle, reads all the lines
    in, one go, into "lines". It expects sequence names to be in lines beginning
    with the ">" character. It returns 1 object, a list containing tuples of the sequence
    names (first word on line) in order.
    """
    seqs = {}
    results = []
    protein = None
    pepnum = 0
    
    with open(filename) as file:
        for line in file:
            line = line.strip()

            if line.startswith(">"):
                header = line[1:]
                seqs[header] = ''
                
            else:
                seqs[header] += line # Uses a dictionary to store and concatenate non-header lines into dict (to handle multiline sequences)
                
    for header in seqs:
        headers = header.split() #Splits the header so different components can be used for the output based on the input from task 2 (requires set output from task 2 to get correct information).
        protein = headers[0] if len(headers) > 0 else "unknown"
        p = headers[3] if len(headers) > 3 else "unknown"
        pepnum = headers[2] if len(headers) > 2 else "unknown" #if else statements are to ensure the script doesn't fail with shorter fasta formats but it would still incorrectly label differently ordered fasta headers
        z = 1 #Ausumng that peptide charge is +1
        seq = seqs[header]
        results.append((protein, pepnum, z, p, seq)) #This appends all each peptide, sequence and its statistics/properties to results as a tuple
    
    return results

def pep2mass(sequence, types):
    """
    Calculates a peptide sequence's mass.
    This function takes a two arguments, one sequence and a mass type (either average or monoisotopic) and produces a mass of the sequence.
    """
    mono = {'A' :71.0371, 'C' :103.0092, 'D' :115.0269, 'E' :129.0426, 'F' :147.0684, 'G' :57.0215, 'H' :137.0589, 'I' :113.0841, 'K' :128.0950, 'L' :113.0841, 'M' :131.0405, 'N' :114.0429, 'P' :97.0528, 'Q' :128.0586, 'R' :156.1011, 'S' :87.0320, 'T' :101.0477, 'V' :99.0684, 'W' :186.0793, 'Y' :163.0633, '*' :0.0}
    aver = {'A' :71.08, 'C' :103.14, 'D' :115.09, 'E' :129.12, 'F' :147.18, 'G' :57.05, 'H' :137.14, 'I' :113.16, 'K' :128.17, 'L' :113.16, 'M' :131.19, 'N' :114.10, 'P' :97.12, 'Q' :128.13, 'R' :156.19, 'S' :87.08, 'T' :101.10, 'V' :99.13, 'W' :186.21, 'Y' :163.18, '*' :0.0}
    waterM = 19.0106 ## adds the masses of the terminating groups and the charge mass for each new peptide as well as the mass of 1 proton for the charge
    waterA = 19.0153
    pepmass = 0.0

    if types == "m":
        table = mono
        w = waterM
                
    elif types == "a":
        table = aver
        w = waterA
    else:
        raise ValueError("Mass type must be written as m or a, for monoisotopic or average") 
        # These if, elif, else statements set the mass type to the correct one depending on which is selected by the user 
        # and prevents a different letter being given by raising a value error if a or m isn't used.
    
    for aa in sequence:
        pepmass += table[aa]
    
    pepmass += w
    return pepmass # This does the calculation in a for loop, adds the water once at the end and then returns the value

if __name__ == "__main__":
    
    import argparse
    
    parser = argparse.ArgumentParser(description='Convert peptide sequences to masses, read from a Fasta file.')
    parser.add_argument("-i","--infileName", required=True, help="The name of the fasta file that you want to use.")
    parser.add_argument("-o","--outfileName", required=True, help="The name of the output file that you want to create.")
    parser.add_argument("-t","--masstype", required=True, choices=['m','a'], help="The mass type (m = monoisotopic, a = average) that you want to use.")
    # Setting up the arguments for the user to input
    
    args = parser.parse_args()
    
    inputfile = args.infileName
    outputfile = args.outfileName
    masstype = args.masstype
    
    entries = fastaread(inputfile) #Runs the fasta file reader on the input file
    
    with open(outputfile, "w") as output: # Runs the pep2mass function and writes to the output file with tab separated values
        for protein, pepnum, z, p, seq in entries:
            mass = pep2mass(seq, masstype)
            output.write(f"{protein}\t{pepnum}\t{mass:.4f}\t{z}\t{p}\t{seq}\n")