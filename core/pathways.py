# shall handle KEGG, reactome and other pathway associated databases
import pandas as pd 
from typing import List
import os
from collections import Counter
import re

# custom 
from utils.general import flatten, HiddenPrints
from core.associations import BaseGene2Assoc, BaseAssoc2Gene, BaseAssociation
from utils.data_managing import dirs, get_folder_projectpath
from utils.stats import _calculate_enrichment_helper

# GO from goatools 
from goatools.go_search import GoSearch
from goatools.obo_parser import GODag


###########
# Gene Ontology
###########
class GO(BaseAssociation):    
    def __init__(self,  
                keys: List[str] = list(), 
                key_type = 'Term', 
                gene_id = 'GeneID', 
                domain = 'all'): 
        self.term_id = 'id'
        self.term_name = 'name' 
        if not gene_id in ['GeneID', 'UniProtKB-AC']: 
            print('Gene format not compatible with database')
            raise ValueError
        self.gene_id_type = gene_id
        if not domain in ['BP', 'MF', 'CC', 'all']:
            raise ValueError
        self.domain = domain
        self.name = 'GO'
        super().__init__()  
        
        # ontology
        self.obodag = GODag(os.path.join(dirs['associations'], 'automated_download' , "GO_go-basic.obo"))
        # annotations
        with HiddenPrints():
            if gene_id == 'GeneID':
                self.objanno = self.load_anno_entrez()
            elif gene_id == 'UniProtKB-AC':
                self.objanno = self.load_anno_uniprot()
            self.domain = domain
            self.ns2assoc = self.objanno.get_ns2assc()
            
        print ('Loading all GO-terms:')       
        self._dict_go2gene = self.objanno.get_id2gos(namespace=domain, go2geneids=True)
        print ('Loading all annotated genes:') 
        self._dict_gene2go = self.objanno.get_id2gos(namespace=domain, go2geneids=False)
        self.name_id_mapper = self.make_name_id_mapper()  
        self.all_unique_in_db() 

    def check_key_exist(self, keys, key_type):
        """TODO: consider changing this in the main baseassociation class if working, might be the better choice!"""
        existing_keys = []
        if key_type == 'ID':
            _all = self.all_ids
        elif key_type == 'Gene': 
            _all = self.all_genes
        elif key_type == 'Term': 
            _all = self.all_terms
        else: 
            raise ValueError

        existing_keys = [k for k in keys if k in _all]
        not_existing = [k for k in keys if k not in _all]
        if len(not_existing) > 0: 
            print ('%s %s not found in the database: \n%s' % (len(not_existing),str(key_type + '(s)'), ','.join([str(i) for i in  not_existing])))
        return existing_keys
    
    def make_dict(self, external_keys = []):
        if external_keys:
            keys = external_keys
        elif self.keys == []:
            # take all if no keys are given 
            keys = list(self._dict.keys())  
        else: 
            keys = self.keys      
        # make a dict instance
        _dict = {}
        for key in keys: 
            if key in self._dict.keys(): 
                _dict[key] = list(self._dict[key])
            else: 
                print("%s is not present in the database; please check for spelling" % key)    
        if external_keys:
            return _dict 
        else: 
            self.dict = _dict    
        return self.dict
    
    def make_count_dict(self, external_keys = []): 
        if external_keys:
            counter = {k: len(set(v)) for k, v in self._dict.items() if k in external_keys}
            return counter

        if self.keys != []:
            self.counter = {k: len(set(v)) for k, v in self._dict.items() if k in self.keys}
        else: 
            self.counter = {k: len(set(v)) for k, v in self._dict.items()}
        self.counter = {k: v for k, v in sorted(self.counter.items(), key=lambda item: item[1])}
        return self.counter
    
    def make_name_id_mapper(self): 
        """Creates internal dictionary mapping GO term names to GO IDs"""
        mapper = {}
        _temp = self._dict_go2gene
        with HiddenPrints():
            for k, v in _temp.items(): 
                if self.obodag.get(k) != None: 
                    mapper[self.obodag[k].name] = k
                else: 
                    print ('ID not found in obodag %s' %k)
        return mapper
        
    def all_unique_in_db(self): 
        self.all_genes = sorted(set(list(self._dict_gene2go.keys())))            
        self.all_ids = sorted(set(list(self.name_id_mapper.values())))
        self.all_terms = sorted(set(list(self.name_id_mapper.keys()))) 
        pass
    
    def load_anno(self): 
        if self.gene_id_type == 'GeneID':
            self.objanno = self.load_anno()
        elif self.gene_id_type == 'UniProtKB-AC':
            self.objanno = self.load_anno_uniprot()
        pass

    @staticmethod
    def load_anno_entrez(): 
        """wrapper to load the entrez id GO tem annotations downloaded from NCBI"""
        from goatools.anno.genetogo_reader import Gene2GoReader
        with HiddenPrints():
            objanno = Gene2GoReader(os.path.join(dirs['input'], "GO_gene2go"), taxids=[9606])
        return objanno 

    @staticmethod
    def load_anno_uniprot():
        """wrapper to load the uniprot GO tem annotations downloaded from GO (.gaf format)"""
        from goatools.anno.gaf_reader import GafReader
        with HiddenPrints(): 
            objanno = GafReader(os.path.join(dirs['associations'], "GO_goa_human.gaf"))
        return objanno

    @staticmethod
    def get_go2gene_dict(id_type = 'GeneID', go2geneids = True, namespace = 'all'):
        """creates a dictionary {GO_ID : list of genes annotated to} (f go2geneids = True) for the respective geneid
        Input: 
            id_type: str: 'GeneID', 'UniProtKB-AC'
            go2geneids: bool 
            namespace : str : 'CC', 'MF', 'BP', 'all'
        Returns: dict
        """
        if id_type == 'GeneID': 
            objanno = load_anno_entrez()
        elif id_type == 'UniProtKB-AC': 
            objanno = load_anno_uniprot()
        else: 
            raise ValueError

        _dict = objanno.get_id2gos(namespace=namespace, go2geneids=go2geneids)
        return _dict   

    
class Gene2GO(GO, BaseGene2Assoc):
    def __init__(self, 
            keys: List[str] = list(), 
            gene_id = 'GeneID', 
            domain = 'all'):
        super().__init__(keys = keys, gene_id = gene_id, domain = domain) 
        self._dict = self._dict_gene2go
        self.keys = self.add(keys, key_type = 'Gene')
        self.dict = self.make_dict()
    
    def get_enriched_terms(self, 
                methods_background = None, 
                domain = None, 
                depth = None, 
                alpha = 0.05, 
                corr = 'fdr', 
                save = False, 
                fname = None, **kwargs): 
        """Counts the occurance of the phenotypes and calculates a Fishers test on it, returns list phenotypes with p < alpha
        This is a modification for the general function in associations.py as go terms have three domains"""
        if domain == None: 
            domain = self.domain
        # domain 'all' shall treat each domain separately, so 3 enrichements will be calcluated in this case
        if domain == 'all': 
            domains = ['CC', 'BP', 'MF']
        else: 
            domains = [domain]
        
        # get a dict for each namespace
        _result = dict()
        for d in domains: 
            print('Run enrichment for domain %s\n' %d)
            background_genes = set(list(self.ns2assoc[d].keys()))
            print('Background size whole database in domain %s = %s' %(d,len(background_genes)))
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
            _temp = {key: value for key, value in self.ns2assoc[d].items() if key in background_genes } #if key in background_genes
            associations_all = dict(Counter(flatten(list(_temp.values()))))
            associations_group = dict(Counter(flatten(list([_temp[key] for key in genes]))))
            print('Number of terms associated with background: ' , len(associations_all))
            print('Number of terms associated with group: ', len(associations_group))

            # filter the terms for their depth in the GO ontology (specificity)
            if depth: 
                associations_all = {key: value for key,value in associations_all.items() if self.obodag[key].depth in range(depth[0], depth[1])}
                associations_group = {key: value for key,value in associations_group.items() if self.obodag[key].depth in range(depth[0], depth[1])}
                print('Number of terms associated with background after filter: ' , len(associations_all))
                print('Number of terms associated with group after filter: ', len(associations_group))

            # run enrichment
            if not len(associations_group) == 0: 
                enrichment_df = _calculate_enrichment_helper(associations_group, 
                                    len_group, 
                                    associations_all, 
                                    len_all, 
                                    # alpha = alpha, 
                                    corr = corr, **kwargs)
                enrichment_df.insert(1, 'Association_term', self.ID_to_term(enrichment_df['Association'].to_list())) 
                if save: 
                    outdir = get_folder_projectpath('enrichment')
                    _fname = os.path.join(outdir, str(fname + '_'+ d + '_'+ self.name + '_enrichment.xlsx'))
                    if not os.path.exists(os.path.dirname(_fname)):
                        os.makedirs(os.path.dirname(_fname))
                    enrichment_df.to_excel(_fname, index = False)
                enrichment_df = enrichment_df[enrichment_df['P-value-corrected'] <= alpha].reset_index(drop = True)
                _result[d] = enrichment_df
            elif len(associations_group) == 0: 
                _result[d] = 'not conducted'
        return _result
        

class GO2Gene(GO, BaseAssoc2Gene):
    """Has no custom functions so far."""
    def __init__(self, 
            keys: List[str] = list(), 
            key_type = 'Term', 
            gene_id = 'GeneID', # can be 'GeneID' or 'UniProtKB-AC' --> loads different databases for the annotations
            domain = 'all'):
        super().__init__(keys = keys, gene_id = gene_id, key_type = key_type, domain = domain) 
        self._dict = self._dict_go2gene
        self.keys = self.add(keys, key_type = key_type)
        self.dict = self.make_dict()
    

    def search_for_terms(self, string, string_exclude = None, children = False, srchhelp = None, search_cat = ['name']):
        """Works a bit differently than the mathod from base class
        uses regex and goatools, searches for matching string in a given domain"""

        with HiddenPrints(): 
        # Search helper 
            if not srchhelp: 
                srchhelp = GoSearch(os.path.join(dirs['associations'] , 'GO_go-basic.obo'), go2items=self._dict) #"go-basic.obo"
        # modify the tags which shall be searched default in this function is 'name' only
        print('Changeing the search fields from %s to %s' %(srchhelp.goa_srch_hdrs, search_cat))
        srchhelp.goa_srch_hdrs = search_cat

        # Compile search pattern for string
        string_all = re.compile(string, flags=re.IGNORECASE) 
        if string_exclude: 
            string_exclude_all = re.compile(string_exclude, flags=re.IGNORECASE)

        # Details of search are written to a log file
        outdir= get_folder_projectpath('others')      
        fout_allgos = os.path.join(outdir, str(string + "_gos_human.log"))
        
        with open(fout_allgos, "w") as log:
            gos_string_all = srchhelp.get_matching_gos(string_all, prt=log)

            if string_exclude:
                print('Excluding GO terms which contain %s' %string_exclude)
                gos_string_exclude = srchhelp.get_matching_gos(string_exclude_all, gos=gos_string_all, prt=log)
                # Remove GO terms
                gos = gos_string_all.difference(gos_string_exclude)
            else: 
                gos = gos_string_all
            # Add children GOs of GOs
            if children == True: 
                print('\nAdding the children to List')
                gos = srchhelp.add_children_gos(gos)    
        return list(gos) 