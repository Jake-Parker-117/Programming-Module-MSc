import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.lines as mlines

#Using argparse to run arguments from terminal and setting up descriptors and how to use sections
parser = argparse.ArgumentParser(
    prog="gene_disease_mirna_dataset_processer", 
    description=("This script converts a gene disease mirna dataset CSV file to a TSV file after filtering data based on user provided gene-to-disease and RNA-to-locus confidence scores."),
    epilog= "Example usage: python3 jacob_parker_project_2.py gene_disease_mirna_dataset_subset.csv output.tsv 0.8 80"
)

parser.add_argument("csv_input_file", help="The name of the csv file that you want to use.")
parser.add_argument("tsv_output_file", help="The name of the tsv file that you want to create.")
parser.add_argument("parameter_1", type=float, help="The gene-disease confidence score do you want to use? (0-1).")
parser.add_argument("parameter_2",type=float, help="The RNA-locus confidence score do you want to use? (0-100).")

arg = parser.parse_args()
parameter1 = arg.parameter_1
parameter2 = arg.parameter_2
file_name = arg.csv_input_file
file_name1 = arg.tsv_output_file

#Function to get the statistics needed:
def get_stats(dataframe):
    desc = {
        " ": ["Mean", "Standard deviation", "Median", "Min", "Max"],
        "rna2locus_conf_score": [f"{np.mean(dataframe['rna2locus_conf_score'])}", f"{np.std(dataframe['rna2locus_conf_score'])}", f"{np.median(dataframe['rna2locus_conf_score'])}", 
                                  f"{min(dataframe['rna2locus_conf_score'])}", f"{max(dataframe['rna2locus_conf_score'])}"],
        "gene2disease_conf_score": [f"{np.mean(dataframe['gene2disease_conf_score'])}", f"{np.std(dataframe['gene2disease_conf_score'])}", f"{np.median(dataframe['gene2disease_conf_score'])}", 
                                  f"{min(dataframe['gene2disease_conf_score'])}", f"{max(dataframe['gene2disease_conf_score'])}"],
        "NofPmids": [f"{np.mean(dataframe['NofPmids'])}", f"{np.std(dataframe['NofPmids'])}", f"{np.median(dataframe['NofPmids'])}", 
                      f"{min(dataframe['NofPmids'])}", f"{max(dataframe['NofPmids'])}"],
        "NofSnps": [f"{np.mean(dataframe['NofSnps'])}", f"{np.std(dataframe['NofSnps'])}", f"{np.median(dataframe['NofSnps'])}", 
                     f"{min(dataframe['NofSnps'])}", f"{max(dataframe['NofSnps'])}"],
        }
    stats_table = pd.DataFrame(desc)
    stats_table.set_index(" ", inplace=True)
    return stats_table

df = pd.read_csv(file_name)

# Quality control and NA handling + TSV output file of QC'd data:
df1 = df[(df["gene2disease_conf_score"]>parameter1) & (df["rna2locus_conf_score"]>parameter2)]
df1 = df1.dropna()
df1.to_csv(file_name1, sep="\t", index=False)

#Printng out stats + top 3 orgs
print(f"\nDescription of data prior to quality control:\n{get_stats(df)}\n\nDescription of data after quality control:\n{get_stats(df1)}")
print("\n Top 3 Organism Counts after quality control:\n", df1["Organism"].value_counts()[:3])

#setting up and creating a box plot of the confidence scores
x = [df1["gene2disease_conf_score"] * 100, df1["rna2locus_conf_score"]]
fig, ax = plt.subplots(figsize=(10, 7))
ax.boxplot(x, tick_labels=["Gene–Disease Confidence Score", "RNA–Locus Confidence Score"], showmeans=True, meanline=True)
ax.set_ylabel("Confidence Score (%)")
ax.set_title("Box and Whisker Plot of Gene–Disease and RNA–Locus Confidence Scores")
mean_line = mlines.Line2D([], [], color="green", linestyle="--", label="Mean")
median_line = mlines.Line2D([], [], color="orange", linestyle="-", label="Median")
ax.legend(handles=[mean_line, median_line], loc="upper right")
plt.savefig("confidence_boxplot.png", dpi=300)
plt.show()
print(f"Output file saved as {file_name1}")
print("Plot saved as confidence_boxplot.png.")
