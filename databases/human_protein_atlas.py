import os
import pandas as pd
import numpy as np

# custom
from utils.data_managing import dirs
from utils.translation import translate_genes
from utils.general import HiddenPrints, flatten
from sklearn.preprocessing import RobustScaler

# ------------
# Script shall download the database and eventually adapt it to match our purposes (especially prepare normalize values)
# ------------

def translate_custom(df): 
    """combines two mappers, preferes the HGNC mapper"""
    genes = sorted(set(df['Ensembl'].to_list()))
    with HiddenPrints():
        translation1 = translate_genes(genes, source = 'Ensembl', target = 'GeneID',
                                    mapper = os.path.join(dirs['input'], 'custom_gene_mapper_HGNC.txt'))

        translation2 = translate_genes(genes, source = 'Ensembl', target = 'GeneID',
                                    mapper = os.path.join(dirs['input'], 'custom_gene_mapper_NCBI.txt'), 
                                    conflict = 'first')
    t_merge = []
    for t1, t2 in zip(translation1, translation2):        
        if t1 != None: 
            t_merge.append(t1)
        else: 
            t_merge.append(t2)
    mapper_custom = pd.Series(t_merge, index=genes)
    df['GeneID'] = [mapper_custom.get(key) for key in df['Ensembl']]
    return df

def normalize(df): 
    """Updated function for normalizing: calculates zscore plus robust scaling (median and iqr 20211203"""

    scaler = RobustScaler()
    df['robustTissue'] = df.groupby('Tissue')['nTPM'].transform(lambda x : flatten(scaler.fit_transform(np.array(x).reshape(-1,1))))
    df['zTissue'] = df.groupby('Tissue')['nTPM'].apply(lambda x: (x-np.mean(x))/(np.std(x)))

    df['robustGene'] = df.groupby('Ensembl')['nTPM'].transform(lambda x : flatten(scaler.fit_transform(np.array(x).reshape(-1,1))))
    df['zGene'] = df.groupby('Ensembl')['nTPM'].apply(lambda x: (x-np.mean(x))/(np.std(x)))
    return df

def process_HPA(db, fname, fdir): 
    df = pd.read_csv(os.path.join(fdir, fname), sep = "\t", low_memory = False)
    rename_columns = {'Gene': 'Ensembl', 'Gene name': 'Symbol'}
    df = df.rename(columns = rename_columns)
    df = translate_custom(df)
    if db == 'HPA_consensus': 
        df = normalize(df)
    df.to_csv(os.path.join(fdir, str('custom_' + fname)), sep = "\t", index = None)
    return