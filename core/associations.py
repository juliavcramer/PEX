import pandas as pd 
from typing import List
import os
import numpy as np
from collections import Counter
import random
from fuzzywuzzy import process

# custom 
from utils.stats import _calculate_enrichment_helper
from utils.general import flatten
from utils.data_managing import Paths, get_folder_projectpath


class BaseAssociation: 
    """Handles basic stuff needed for reading of various databases such as Disgenet, HPO, Drugbank"""
    def __init__(self, database_dir = os.path.join(Paths().dirs['associations'],'automated_download')):
        self.database_dir = database_dir
        self.keys = []
           
    def load_database(self, fname, operator = 'greaterequal'): 
        """General database loading"""
        self.database = pd.read_csv(os.path.join(self.database_dir, fname), sep = "\t")
        
        # filter if necessary
        self.filter_options = self.get_filter_options() 
        try:           
            for colum, value in self.filter.items():
                self.database = self.filter_database(filter_column = colum, filter_value = value, operator = operator)
        except: 
            print ('Full database is taken. To check for options to filter type: self.filter_options')
            pass
        # remove duplicates so each source target association is only once in the database (for counting)
        self.database = self.database[~self.database.duplicated(subset= [self.source, self.target], keep = 'first')]
        return self.database
    
    def get_filter_options(self): 
        filter_options = {}
        for column in self.database.columns: 
            if column not in ['GeneID', 'Symbol', 'UniProtKB-AC', 'HGNC', 'drugbank_id', 'gene_id_type', 'StableID',
                    'URL', 'EventName', 'diseaseId','diseaseClass', 'diseaseName', 'YearInitial', 'YearFinal', 'pmid']: 
                if isinstance(self.database[column][0], float):
                    v = list(set([i for i in self.database[column].to_list() if i == i]))
                    filter_options[column] = {'min': np.min(v), 'max':np.max(v), 'mean': np.mean(v)} 
                else: 
                    filter_options[column] = set(self.database[column].to_list())
        return filter_options

    def filter_database(self, filter_column, filter_value, operator = 'greater', inplace = True): 
        """filter database for one column"""
        
        if isinstance(filter_value, str):
            print('Filtering the database in colum: %s  equal: %s' %(filter_column, filter_value))
            database = self.database[self.database[filter_column]==filter_value]
        elif isinstance(filter_value, list) or isinstance(filter_value, set): 
            print('Filtering the database in colum: %s  containing: %s' %(filter_column, filter_value))
            database = self.database[self.database[filter_column].isin(filter_value)]
        elif isinstance(filter_value, float) or isinstance(filter_value, int): 
            print('Filtering the database in colum: %s  %s: %s' %(filter_column, operator, filter_value))
            if operator == 'greater': 
                database = self.database[self.database[filter_column] > filter_value]
            elif operator == 'greaterequal': 
                database = self.database[self.database[filter_column] >= filter_value]
            elif operator == 'smaller':
                database = self.database[self.database[filter_column] < filter_value]
            elif operator == 'smallerequal':
                database = self.database[self.database[filter_column] <= filter_value]
            elif operator == 'equal':
                database = self.database[self.database[filter_column] == filter_value]
            else: 
                raise NotImplementedError
        
        if inplace: 
            self.database = database
        return database
    
    def add(self, new_keys: List[str], key_type = 'Term', **kwargs):
        """adds a list of keys to self.keys"""
        if not key_type in ['Term', 'Gene', 'ID']: 
            print ('key_type must be either "Term"  "Gene", or "ID"')
            raise ValueError

        if key_type == 'Term':
            try:
                # checks the spelling for phenotypes if the function is available
                new_keys = self.adapt_spelling(new_keys)
            except:
                pass
            
            new_keys = self.check_key_exist(keys = new_keys, key_type = key_type, **kwargs)
            # translate to ids: 
            new_keys = self.term_to_ID(new_keys)
        else: 
            new_keys = self.check_key_exist(keys = new_keys, key_type = key_type, **kwargs)
    
        for n in new_keys: 
            if n not in self.keys: 
                self.keys.append(n)
            else: 
                pass 

        # adapt counter and dict, however only if keys are given, as else it
        # would make it for the whole database which takes quite some time 
        if len (self.keys) > 0: 
            self.dict = self.make_dict()
            self.counter = self.make_count_dict() 
        return self.keys
    
    def remove_keys(self): 
        self.keys = list()
    
    def make_dict(self, external_keys = []): 
        if external_keys:
            keys = external_keys
        elif self.keys == []:
            # take all if no keys are given 
            keys = list(set(self.database[self.source].to_list()))  
        else: 
            keys = self.keys      
        # make a dict instance
        _dict = {}
        for key in keys: 
            if (self.database[self.source] == key).any(): 
                _dict[key] = self._make_dict_helper(key)
            else: 
                print("%s is not present in the database; please check for spelling" % key)    
        if external_keys:
            return _dict 
        else: 
            self.dict = _dict    
        return self.dict

    def _make_dict_helper(self, key) -> List[int]: 
        """
        phenotype: string of the required phenotype
        Returns: List of integers (genes in entrez format)
        """                       
        _temp = self.database.loc[self.database[self.source] == key]
        values = sorted(set(_temp[self.target]))

        # converts the GeneID into int instead of float.
        if self.gene_id_type == 'GeneID':
            if self.target == self.gene_id_type: 
                values = [int(i) for i in values if i == i]
        return values
    
    def make_count_dict(self, external_keys = []): 
        # counts the values of the keys
        if external_keys:
            counter = dict(Counter(self.database[self.database[self.source].isin(external_keys)][self.source].to_list()).most_common())
            return counter

        if self.keys != []:
            self.counter = dict(Counter(self.database[self.database[self.source].isin(self.keys)][self.source].to_list()).most_common())
        else: 
            self.counter = dict(Counter(self.database[self.source].to_list()).most_common())
        return self.counter
    
    def make_name_id_mapper(self):
        """creates a dict to map the database specific term id to the actual name (HPO-ID to HPO-Term)"""
        mapper = {}
        _db = self.database[~self.database.duplicated(subset= self.term_name, keep = 'first')]
        # CAVE: assumes single association
        mapper = pd.Series(_db[self.term_id].values, index=_db[self.term_name]).to_dict()
        return mapper  

    def ID_to_term(self, IDs): 
        values = list(self.name_id_mapper.values())
        _terms = list(self.name_id_mapper.keys())

        terms = [_terms[values.index(i)] if i in values else i for i in IDs]
        return terms 

    def term_to_ID(self, terms): 
        ids = [self.name_id_mapper.get(t) for t in terms]
        return ids

    def return_term_dict(self): 
        """Translates the term_id to the term it self (plotting, further processing)"""
        _dict = {}
        if self.source == self.term_id: 
            for k, v in self.dict.items():
                try: 
                    # might not work as custom added key, value pair excists (e.g. intersections of two phenotypes)
                    new_key = self.ID_to_term([k])[0]
                except: 
                    new_key = k
                _dict[new_key] = v
        elif self.target == self.term_id: 
            for k, v in self.dict.items():
                _dict[k] = self.ID_to_term(v)
        return _dict

    def return_term_counter(self): 
        """Translates the term_id to the term it self (plotting, further processing)"""
        _dict = {}
        if self.source == self.term_id: 
            for k, v in self.counter.items():
                try: 
                    # might not work as custom added key, value pair excists (e.g. intersections of two phenotypes)
                    new_key = self.ID_to_term([k])[0]
                except: 
                    new_key = k
                _dict[new_key] = v
        elif self.target == self.term_id: 
            for k, v in self.counter.items():
                _dict[k] = self.ID_to_term(v)
        return _dict

    def check_key_exist(self, keys, key_type, **kwargs):
        existing_keys = []
        if key_type == 'Term':
            column = self.term_name
        elif key_type == 'ID': 
            column = self.term_id
        elif key_type == 'Gene': 
            column = self.gene_id_type
        else: 
            raise ValueError

        for key in keys: 
            if (self.database[column] == key).any(): 
                existing_keys.append(key)
            else: 
                if key_type == 'Term':
                    try: 
                        match = self.search_for_terms(term_list= [key], key_type = key_type, **kwargs)
                        for m in match: 
                            existing_keys.append(m)
                    except: 
                        print("%s is not present in the database:" % key)
                        print ("Please check for spelling!!\n")
                        pass
                else: 
                    print("%s is not present in the database:" % key)
        return existing_keys

    def all_unique_in_db(self): 
        if self.gene_id_type == 'GeneID': 
            self.all_genes = sorted(set([float(x) for x in self.database[self.gene_id_type].to_list() if x == x]))
        else: 
            self.all_genes = sorted(set([str(x) for x in self.database[self.gene_id_type].to_list() if x == x]))
        self.all_ids = sorted(set([x for x in self.database[self.term_id].to_list() if x == x]))
        self.all_terms = sorted(set([x for x in self.database[self.term_name].to_list() if x == x]))
        pass
    
    def search_for_terms(self, term_list, key_type, takematch = None): 
        """Allows searching for terms, should be part of a basic phenotyps/association to Gene class"""

        true_terms = []
        if key_type == 'Term':
            column = self.term_name
        elif key_type == 'ID': 
            column = self.term_id
        elif key_type == 'Gene': 
            column = self.gene_id_type

        choices = set(self.database[column].to_list())
        for term in term_list: 
            if (self.database[column] == term).any(): 
                ID = set(self.database[self.database[column]== term][self.term_id].to_list())
                print('%s was found %s times in the database (ID: %s)\n' % (term, self.counter[term], ID))
                true_terms.append(term)
            else: 
                matches = process.extract(term, choices)
                matches = [match[0] for match in matches if match[1] > 50]
                print('%s was not found in the database. Did you mean: \n%s?\n' % (term, str(matches).replace("[", "").replace("]", "").replace(',', ' or', -1)))              
                if takematch == 'best': 
                    print('Only %s is added to the list of terms\n' %matches[0])                    
                    true_terms.append(matches[0])
                elif takematch == 'all': 
                    print('All best matches are returned\n')
                    for m in matches: 
                        true_terms.append(m)
                else: 
                    pass
        return true_terms

# ---------------
class BaseGene2Assoc(BaseAssociation): 
    def __init__(self, keys: List[str] = list()):
        super().__init__()  
        self.source = self.gene_id_type 
        self.target = self.term_id
    
    def get_enriched_terms(self, methods_background = None, alpha = 0.05, corr = 'fdr', save = False,fname = None, **kwargs): 
        """Counts the occurance of the phenotypes and calculates a Fishers test on it, returns list phenotypes with p < alpha"""
        # NOTE: is preliminary tested!!! 

        # define the background set
        background_genes = set(self.all_genes) # all genes in the database
        print('Background size whole database = %s' %len(background_genes))

        # a method specific background can be added (e.g. PCR panel information)
        if methods_background: 
            background_genes = sorted(background_genes & set(methods_background))
            print('Background size after combination with method specific genes = %s' %len(background_genes))
        
        # define the genes 
        ignored = list(set(self.keys)-set(background_genes))
        if len(ignored) > 0: 
            print('Genes: %s are ignored as they are not in the background set' % ignored) 
        genes = set(background_genes) & set(self.keys)
        len_all = len(background_genes)
        len_group = len(genes)

        # search and count the phenotypes associated to the genes/ to the background set
        _temp = [value for key, value in self.make_dict(background_genes).items() if key in background_genes]
        associations_all = dict(Counter(flatten(_temp)))
        associations_group =  dict(Counter(flatten(list([self.dict[key] for key in genes]))))

        # run enrichment
        enrichment_df = _calculate_enrichment_helper(associations_group, 
                            len_group, 
                            associations_all, 
                            len_all, 
                            corr = corr, **kwargs)
        enrichment_df.insert(1, 'Association_term', self.ID_to_term(enrichment_df['Association'].to_list())) 
        if save: 
            outdir = get_folder_projectpath('enrichment')
            enrichment_df.to_excel(os.path.join(outdir, str(fname +'_'+ self.name + '_enrichment.xlsx')), index = False)
        enrichment_df = enrichment_df[enrichment_df['P-value-corrected'] <= alpha].reset_index(drop = True)
        return enrichment_df

# --------------
class BaseAssoc2Gene(BaseAssociation):
    def __init__(self, keys: List[str] = list()):
        super().__init__()  
        self.random_terms = []   
        self.source = self.term_id
        self.target = self.gene_id_type 
        self.groups = {}
        self.group_dict = {}

    def get_random_terms(self, n, matched = False, tolerance = 0.1):
        """Draw randomly from all terms, 
        TODO: if a reference set of terms is given, the drawn with an equal number of associated genes"""
        all_terms = sorted(set(self.database[self.source].to_list()))
        if matched: 
            sizes = {}
            matching = {}
             
            for key, value in self.counter.items():
                if tolerance != 0:
                    t = value * tolerance
                    minval = int(np.round(value - t, 0))
                    maxval = int(np.round(value + t, 0))
                    sizes[key] = list(range(minval, maxval + 1))
                else: 
                    raise NotImplementedError
        random.seed(1)
        random_terms = [] 

        while len(random_terms) < n:
            # internal check 
            if len(random_terms) != len(set(random_terms)):
                print('There are duplicates in the sets, rework the function!!! (take set instead of list!)')
                raise ValueError

            if len(all_terms) > 0: 
                _term = random.choice(all_terms)
                if matched: 
                    # here a simple dict should be handed in which can read the actual matching number
                    n_term_genes = len(set(self.database[self.database[self.source] == _term][self.target].to_list()))
                    for key, valrange in sizes.items(): 
                        if n_term_genes in valrange:
                            if matching.get(key) == None:  
                                matching[key] = 1
                                random_terms.append(_term) 
                                break
                            elif matching[key]: 
                                # to have a equal representation
                                if matching[key] <= int(np.round(n/len(self.keys),0)):
                                    matching[key] += 1
                                    random_terms.append(_term) 
                                    break
                                else: 
                                    continue 
                    # delete so cant be chosen again
                    all_terms.remove(_term)        
                else: 
                    random_terms.append(_term)
                    all_terms.remove(_term)    
            else:
                print('no more terms for matching length found than %s' %len(random_terms))
                self.random_terms = random_terms
                return random_terms
            self.random_terms = random_terms
        return random_terms
    
    def add_groups(self, group_dict):
        """Add a dict {group_name: list of IDs} to e.g. combine GO terms or certain drugs"""
        self.groups = group_dict
        self.group_dict = self.make_dict_for_custom_group()
        pass 

    def make_dict_for_custom_group(self): 
        """Makes a custom dict for groups of ids {group_name: gene ids}"""
        _dict = {}
        for key, values in self.groups.items():
            # subdict with only the term ids from group
            _temp = {k: v for k,v in self.dict.items() if k in values}
            # flattem the values and set 
            _dict[key] = set(flatten(list(_temp.values())))        
        return _dict 