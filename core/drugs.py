import pandas as pd 
from typing import List
import os

# custom 
from core.associations import BaseGene2Assoc, BaseAssoc2Gene, BaseAssociation

##############
# Classees in the script shall handle drug database such as drugbank
##############
# ---------------
class Drugbank(BaseAssociation): 
    def __init__(self,  
            keys: List[str] = list(), 
            key_type = 'Term', 
            filters = {},
            gene_id = 'GeneID'):
        # first define the columnnames   
        self.term_id = 'drugbank_id'
        self.term_name = 'name'
        if not gene_id in ['GeneID', 'Symbol', 'UniProtKB-AC', 'HGNC']: 
            print('Gene format not compatible with database')
            raise ValueError
        self.gene_id_type = gene_id
        super().__init__()
        self.filter = filters
        self.database = self.load_database(os.path.join('DrugBank_drugTargets.tsv'))
        self.druginfo = pd.read_csv(os.path.join(self.database_dir,'DrugBank_drugs.tsv'), sep = "\t")
        # Idea: filter for all approved but not withdran, tags are stored in column 'groups' delimited with | --> TODO: write filteroption
        self.name_id_mapper = self.make_name_id_mapper()
        self.all_unique_in_db()
        self.name = 'Drugbank'
            
    def make_name_id_mapper(self): 
        """TODO: renamde to name_id_mapper!!! """
        mapper = {}
        _db = self.druginfo[~self.druginfo.duplicated(subset= self.term_name, keep = 'first')]
        # CAVE: assumes single association
        mapper = pd.Series(_db[self.term_id].values, index=_db[self.term_name]).to_dict()
        return mapper
    
    def all_unique_in_db(self): 
        self.all_genes = sorted(set([x for x in self.database[self.gene_id_type].to_list() if x == x]))
        self.all_ids = sorted(set([x for x in self.database[self.term_id].to_list() if x == x]))
        self.all_terms = sorted(set([x for x in self.druginfo[self.term_name].to_list() if x == x]))
        pass

# --------------
class Gene2Drug(Drugbank, BaseGene2Assoc): 
    """Find all drugs associated with the genes according drugbank"""
    def __init__(self, 
            keys: List = [], 
            gene_id: str = 'GeneID',
            filters = {}): 
        # if not gene_id in ['GeneID', 'UniProtKB-AC', 'HGNC', 'gene_id_type']:
        #     raise ValueError
        super().__init__(gene_id = gene_id, filters = filters)
        self.keys = self.add(keys, key_type = 'Gene')


# -------------
class Drug2Gene(Drugbank, BaseAssoc2Gene): 
    """Concept A"""
    def __init__(self, 
            keys: List = [], 
            key_type = 'Term', 
            gene_id: str = 'GeneID',
            filters = {}): 
        super().__init__(gene_id = gene_id, filters = filters)

        # special case here the ID term mapper comes from a second library so 
        # terms need to be translated before checking the database
        if key_type == 'Term':
            self.original_keys = keys 
            _temp = [self.name_id_mapper.get(key) for key in self.original_keys]
        else: 
            _temp = keys
        self.keys = self.add(_temp, key_type = 'ID')

# -------------------------------------------