Example code of prioritize genes using risk scores computed from cancer immunotherapy datasets.    

# Pre-requisites:  
Python >= 3.9 (you may install [Anaconda](https://www.anaconda.com/download))  

# Usage:  
CD into folder "src", and type "./rank.py geneset_input". For example:  

Step 1, run "./generate_secreted_genes.py" to generate a list of secreted proteins that are not cell surface receptors, as an input gene list example  
Step 2, run "./rank.py ../data/secreted_proteins.txt".  

# Output:  
1, \*.rank.xlsx: Top genes passing the threshold  
2, \*.rank.stat.xlsx: Statistical test results for all genes in the input set.  
