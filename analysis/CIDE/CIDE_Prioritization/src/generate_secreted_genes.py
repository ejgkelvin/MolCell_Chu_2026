#!/usr/bin/env python
import os, pathlib, pandas, gzip

base_path = pathlib.Path(__file__).parent.absolute()
base_path = os.path.dirname(base_path)
data_path = os.path.join(base_path, 'data')

def load_secreted_protein_coding_genes():
    # common cell surface genes that are not likely to be secreted proteins
    set_cell_surface = ['B2M']
    
    # load cell surface receptors
    receptors = set()
    fin = gzip.open(os.path.join(data_path, 'receptor_genes.gz'), 'rt')
    for l in fin: receptors.add(l.strip())
    fin.close()
    
    receptors.update(set_cell_surface)
    
    gene_cat = pandas.read_csv(os.path.join(data_path, 'HPA_Predicted_Secretome.tsv.gz'), sep='\t', index_col=0)
    
    # exclude receptors
    gene_cat = gene_cat.loc[gene_cat.index.difference(receptors)]
    
    # only keep known secreted locations 
    gene_cat = gene_cat.loc[gene_cat['Secretome location'].apply(lambda v: v.lower().find('secreted') >= 0)]
    
    gene_cat['Secretome location'] = gene_cat['Secretome location'].apply(lambda v: v.replace('Secreted to ', '').replace('Secreted in ', ''))
    
    return gene_cat


def main():
    gene_cat = load_secreted_protein_coding_genes()
    
    fout = open(os.path.join(data_path, 'secreted_proteins.txt'), 'w')
    for gid in gene_cat.index: fout.write(gid + '\n')
    fout.close()
    
    return 0

if __name__ == '__main__': main()
