import pandas as pd 
import os
import sys
import argparse

sys.path.append(os.getcwd())


# custom
from utils.data_managing import dirs
from datetime import datetime

# ---------
# Downloaded mappers need some adjustment for easier handling (like renaming the ID to a unified version)
# ---------       
def adjust_NCBI_mapper(fname, fdir = dirs['mappers'], outfile = 'custom_gene_mapper_NCBI.txt', reduce_table = False): 
    """custom function for this mapper to result in a nice table"""
    filename = os.path.join(fdir, fname)
    df_gene = pd.read_csv(filename, sep = "\t", low_memory=False)

    # optionally reduce the table to only some gene_types... 
    if reduce_table == True:
        type_of_genes_choice = {'biological-region', 'ncRNA', 'protein-coding', 
                            '   rRNA', 'scRNA', 'snRNA', 'snoRNA', 'tRNA'}
        # kicked out:'other', 'unknown', 'pseudo',
        df_gene = df_gene[df_gene['type_of_gene'].isin(type_of_genes_choice)]
        
    # get the Ensembl, MIM and HGNC out of the table
    print('\nModifying NCBI mapper:\n ...Extracting Ensembl, MIM and HGNC identifiers')
    ensembl = pd.Series(dtype=str)
    MIM = pd.Series(dtype=str)
    HGNC = pd.Series(dtype=str)
    for i in range(len(df_gene)): 
        temp = df_gene.dbXrefs[i].split("|")
        for x in temp:
            if 'Ensembl' in x: 
                string = ''
                string += x
                ensembl.loc[i] = string.replace('Ensembl:', '')
            if 'MIM' in x: 
                string = ''
                string += x
                MIM.loc[i] = string.replace('MIM:', '')
            if 'HGNC' in x: 
                string = ''
                string += x
                HGNC.loc[i] = string.replace('HGNC:HGNC:', 'HGNC:') 

    # reduce to the important new columns
    df_gene = df_gene[['GeneID','Symbol', 'type_of_gene']]
    df_gene['Ensembl'] = ensembl
    df_gene['MIM'] = MIM
    df_gene['HGNC'] = HGNC

    print('Storing to %s' %(str(fdir+outfile)))
    hist = open(os.path.join(fdir ,'download_history.txt'), 'a+')
    hist.write('\n%s updated on Date: %s' %(outfile, datetime.now()))
    df_gene.to_csv(os.path.join(fdir , outfile), index = False, sep = '\t')
    pass 

def adjust_HGNC_mapper(fname, fdir = dirs['mappers'], outfile = 'custom_gene_mapper_HGNC.txt'): 
    # in this file the columns need to be renamed to be compatible with the other datasets
    # NOTE: this is adapting the gene_with_protein_product from HGNC. However this data view is not archived. 
    print('\nModifying HGNC mapper:\n ...Renaming columns to unify the mappers')
    rename = {
        'symbol': 'Symbol',
        'hgnc_id': 'HGNC',
        'entrez_id': 'GeneID',
        'ensembl_gene_id': 'Ensembl', 
        'uniprot_ids': 'UniProtKB-AC'
    }
    hgnc = pd.read_csv(os.path.join(fdir, fname), sep = "\t", low_memory=False)
    for key, value in rename.items():
        hgnc = hgnc.rename(columns = {key: value})
    print('Storing to %s' %(os.path.join(fdir, outfile)))
    hist = open(os.path.join(fdir ,'download_history.txt'), 'a+')
    hist.write('\n%s updated on Date: %s' %(outfile, datetime.now()))
    hgnc.to_csv(os.path.join(fdir , outfile), index = False, sep = '\t')
    pass 

def adjust_HGNC_complete_mapper(fname, fdir = dirs['mappers'], outfile = 'custom_gene_mapper_HGNC_complete.txt'):
    # in this file the columns need to be renamed to be compatible with the other datasets
    print('\nModifying HGNC complete mapper:\n ...Renaming columns to unify the mappers')
    rename = {
        'symbol': 'Symbol',
        'hgnc_id': 'HGNC',
        'entrez_id': 'GeneID',
        'ensembl_gene_id': 'Ensembl', 
        'uniprot_ids': 'UniProtKB-AC'
    }
    hgnc = pd.read_csv(os.path.join(fdir, fname), sep = "\t", low_memory=False)
    # this will filter the database to get as close to the provides view of genes_with_protein_products which is no longer available.
    hgnc= hgnc[hgnc['locus_group'] =='protein-coding gene']
    hgnc = hgnc[hgnc['status'] =='Approved']
    hgnc.drop_duplicates(inplace = True)
    hgnc.reset_index(inplace = True, drop = True)
    for key, value in rename.items():
        hgnc = hgnc.rename(columns = {key: value})
    print('Storing to %s' %(os.path.join(fdir, outfile)))
    hist = open(os.path.join(fdir ,'download_history.txt'), 'a+')
    hist.write('\n%s updated on Date: %s' %(outfile, datetime.now()))
    hgnc.to_csv(os.path.join(fdir , outfile), index = False, sep = '\t')
    pass 


# ---------
# MAIN
# ---------
if __name__ == '__main__':  

    parser = argparse.ArgumentParser(description='adjusts the gene/protein mappers for easier use later')
    parser.add_argument('-n',
                        help    ='name of the mapper default adjusts NCBI and HGNC gene_with_protein_product',
                        dest    ='db_name',
                        default = ['NCBI', 'HGNC']) 

    args = parser.parse_args()
    db_name_to_adjust = args.db_name

    summary = {}
    print ('Start processing the mappers')
    print('Searching for files in this directory: %s' %dirs['input'])
    for i in db_name_to_adjust: 
     # Here you can manipulate to only download a certain category
        if i == 'NCBI': 
            adjust_NCBI_mapper('NCBI_Homo_sapiens.gene_info', fdir = dirs['input'], outfile = 'custom_gene_mapper_NCBI.txt') 
            summary[i] = 'success'
        elif i == 'HGNC complete':
            adjust_HGNC_complete_mapper('HGNC_hgnc_complete_set.txt', fdir = dirs['input'], outfile = 'custom_gene_mapper_HGNC_complete.txt') 
            summary[i] = 'success'
        elif i == 'HGNC':
            adjust_HGNC_mapper('HGNC_gene_with_protein_product.txt', fdir = dirs['input'], outfile = 'custom_gene_mapper_HGNC.txt') 
            summary[i] = 'success'
        else: 
            raise NotImplementedError

    print('\n\nPROCESSING OVERVIEW: \n')
    print(pd.Series(summary))

