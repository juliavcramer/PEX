# handles all tissue dependent datasets 
from typing import List
import numpy as np
from sklearn.preprocessing import RobustScaler

# custom 
from core.associations import BaseGene2Assoc, BaseAssoc2Gene, BaseAssociation
from utils.general import flatten

class Tissue(BaseAssociation): 
    """ Filters the database: 
        option: 
            - across 'tissue': zscore for all genes within tissue: zscore nx of tissue across genes --> only genes where nxzscore > threshold belong to tissue
                use filter_column = 'NXtissue'
            - across 'Genes': zscored values of one gene across all tissues. use filter_column = 'NXgene'            
                Reference: DOI: 10.1038/srep35241 uses this zscore with a threshold of z >= 1.0 for a tissue specific interactome
            - Absolute: takes an absolute value for NX use filter_column = 'NX' """
    def __init__(self,  keys: List[str] = list(),  filters = None, gene_id = 'GeneID'):
        self.term_id = 'Tissue'
        self.term_name = 'Tissue'
        self.gene_id_type = gene_id
        if not gene_id in ['GeneID', 'Symbol', 'Ensembl']: 
            print('Gene format not compatible with database')
            raise ValueError
        super().__init__()  
        # two options:
        self.filter = filters
        self.name = 'HPAtissue'
        # loads and filters the database
        self.database =  self.load_database('custom_HPA_rna_tissue_consensus.tsv', operator = 'greaterequal')
        # maps only self to self but is necessary
        self.name_id_mapper = self.make_name_id_mapper()  
        self.all_unique_in_db()
    
    def apply_luck_method(self, nTPM_treshold = 1, exclude_testis = False): 
        # https://doi.org/10.1038/s41586-020-2188-x
        # get only the entries where an expression is measured
        self.database = self.database[self.database['nTPM'] > nTPM_treshold]
        if exclude_testis: 
            self.database = self.database[self.database['Tissue'] != 'testis']
        scaler = RobustScaler()
        # Robust score
        # this is a variation of it which will notresult in inf values! 
        self.database['LUCK'] = self.database.groupby('Ensembl')['nTPM'].transform(lambda x : flatten(scaler.fit_transform(np.array(x).reshape(-1,1))))


class Gene2Tissue(Tissue, BaseGene2Assoc): 
    def __init__(self, keys: List[str] = list(), filters = None, gene_id = 'GeneID'):
            super().__init__(keys = keys, filters = filters, gene_id = gene_id) 
            self.keys = self.add(keys, key_type = 'Gene')

class Tissue2Gene(Tissue, BaseAssoc2Gene): 
    def __init__(self, keys: List[str] = list(), filters = None,  gene_id = 'GeneID'):
            super().__init__(keys = keys, filters = filters,  gene_id = gene_id) 
            self.keys = self.add(keys, key_type = 'ID')
