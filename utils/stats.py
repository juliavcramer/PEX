# Purpose: all functions associated with stats
import scipy
import random 
import pandas as pd
import numpy as np
from typing import Dict, List 
from statsmodels.stats.multitest import fdrcorrection
from collections import Counter

# custom 
from utils.general import flatten


############################
# Overepresentation analysis
############################
def fold_enrichment(count_group, len_group, count_all, len_all):
    """calculates fold enrichment"""
    fe = (count_group/len_group) / (count_all/ len_all)
    return fe 

def calculate_enrichment(genes, association, gene_id, 
                        background_genes = [], 
                        alpha = 0.05, 
                        corr = 'fdr', 
                        domain = 'BP',
                        **kwargs):
    """
    alpha: int --> filters the dataframe to only return significant values 

    """
    #if association == 'HPO': 
    #    from core.phenotype import Gene2HPO
    #    gene2assoc = Gene2HPO(gene_id = gene_id)
    #elif association == 'Disgenet': 
    #    from core.phenotype import Gene2DisGeNet
    #    gene2assoc = Gene2DisGeNet(gene_id = gene_id)
    if association == 'Drugbank': 
        from core.drugs import Gene2Drug
        gene2assoc = Gene2Drug(gene_id=gene_id)
    elif association == 'Reactome': 
        from core.pathways import Gene2Reactome
        gene2assoc = Gene2Reactome(gene_id=gene_id)
    elif association == 'GO': 
        from core.pathways import Gene2GO
        if domain == 'all': 
            print('Domain "all" is not supported, you must run each domain separately')
            raise ValueError
        print ('GO term enrichment will be run for domain %s' % domain)
        gene2assoc = Gene2GO(domain = domain, gene_id=gene_id)
    else: 
        print ("Association is not implemented, msut be one of: %s" % ['HPO', 'Drugbank', 'Disgenet', 'Reactome', 'GO'])
        raise ValueError

    # define the genes and the background set
    background_genes = set(background_genes) & set(gene2assoc.all_genes)
    print('Background size combined with association database = %s' %len(background_genes))
    ignored = list(set(genes)-set(background_genes))
    if len(ignored) > 0: 
        print('Genes: %s are ignored as they are not in the backgrund set' % ignored) 
    genes = set(background_genes) & set(genes)
    len_all = len(background_genes)
    len_group = len(genes)

    # search and count the phenotypes associated to the genes/ to the background set
    gene2assoc.add(background_genes, key_type = 'Gene')
    # association_all depends on background genes 
    associations_all = dict(Counter(flatten(list(gene2assoc.dict.values()))))
    associations_group =  dict(Counter(flatten(list([gene2assoc.dict[key] for key in genes]))))
    enrichment_df = _calculate_enrichment_helper(associations_group, len_group, associations_all, len_all, corr=corr)
    enrichment_df.insert(1, 'Association_term', gene2assoc.ID_to_term(enrichment_df['Association'].to_list()))

    enrichment_df = enrichment_df[enrichment_df['P-value-corrected'] <= alpha].reset_index(drop = True)
    return enrichment_df

def _calculate_enrichment_helper(associations_group, len_group, associations_all, len_all, corr = 'fdr', **kwargs): 
    """Runs a fisher's exact test for each association. The p values are corrected. Only significant results are returned
    Input: 
        association_group: dict {term: number of genes associated with the term} for the group 
        len_group: int --> number of genes in the group 
        association_all: --> dict {term: number of genes associated with the term} for the background
        len_all: int --> number of genes in the background dataset 
        corr: str --> defines the correction method: valid: 'fdr', 'bonferroni'
        **kwargs: --> see scipy.stats.fisher_exact()
    Returns: 
        pd.DataFrame: columns: Association': ID of the association according to the database used, 
                        'Abundance_group': number of occurances in the group to be investigated, 
                        'Abundance_background' : number of occurances in the background set, 
                        'Size_group' : number of genes in the investigated group,
                        'Size_background' : number of background genes ,
                        'OR': Odds ratio, 
                        'P-value': p value without correction,
                        'P-value-corrected: p value with respective correction'
    """
    OR = {}
    p = {}
    
    # print ('taking option %s' %option)
    for association, count in associations_group.items(): # associations_group
        # how often is this association present in the group
        abundance_group = count
        # how often ins this association present overall
        abundance_all = associations_all[association]

        # run fisher's exact test 
        reference_list = list(associations_group.keys())
        OR[association], p[association] = foldenrichment_fisherstest(abundance_group, len_group, abundance_all, len_all, **kwargs)

    # correct for multiple testing: 
    print ('Number of tests performed: %s ' %len(list(p.values())))
    if corr =='fdr': 
        rejected , p_corr = fdrcorrection(list(p.values()), method='indep', is_sorted=False)
        print ('Lowest p-value (corrected) detected: ', min(p_corr))
    elif corr == 'bonferroni': 
        p_corr = list(p.values())*len(p.values()) #TODO check whether correct
    else: 
        raise NotImplementedError

    df = pd.DataFrame({'Association': list(associations_group.keys()), 
                        'Abundance_group': associations_group.values(), 
                        'Abundance_background': [associations_all[assoc] for assoc in list(associations_group.keys())], 
                        'Size_group' : [len_group] * len(list(associations_group.keys())),
                        'Size_background' : [len_all] * len(list(associations_group.keys())),
                        'OR': [OR[k] for k in list(associations_group.keys())], 
                        'P-value': [p[k] for k in list(associations_group.keys())],
                        'P-value-corrected': [p_corr[reference_list.index(i)] for i in list(associations_group.keys())]
                        })
    df = df.sort_values(by = ['P-value-corrected', 'Abundance_group'], ascending = [True, False])
    print('\n')
    return df


def foldenrichment_fisherstest(count_group, len_group, count_all, len_all, **kwargs):
    """calculates a fishers exact test"""
    a = count_group # number of genes with function
    b = len_group - count_group # number of genes not with function 
    c = count_all - count_group # number of all other genes with function 
    d = len_all - len_group - c # number of all other genes not with function
    d2  = len_all - count_all  - b
    if not d == d2:
        raise ValueError
    oddsratio, p = scipy.stats.fisher_exact([[a, b], [c, d]], **kwargs)
    #if oddsratio > 1:
    #    print(a, b, c, d, d2, oddsratio)
    return oddsratio, p

######################
# Random stuff
######################
def get_matched_random_terms(_all_dict: Dict, reference: List, n: int, tolerance: float = 0.1, tolerance_type: str = 'rel',seed: int = 1) -> List:
    """get random items, matching to a reference... 
    _all_dict:  dictionary contaning all options with all valeus (e.g. degree, also number of genes)
    reference: list or set of items
    n: number of items drawn

    TODO: if a reference set of terms is given, the drawn with an equal number of associated genes"""
    # np.random.seed(12345678)
    if not tolerance_type in ['abs', 'rel']:
        raise ValueError ("tolerance must be one of: 'abs', 'rel'") 

    if not set(reference) == set(set(reference) & set(_all_dict.keys())): 
        missing = set([i for i in reference if i not in _all_dict.keys()])
        reference = set(reference) - missing
        print('Some items of the reference are missing in the dictionary: %s\n These will be ignored!' % missing)
    
    all_items = sorted(set(_all_dict.keys()))
    reference_dict = {k:v for k,v in _all_dict.items() if k in reference}

    # extract the ranges which the values shall match within a given tolerance
    values_to_match = {}
    # this dict counts how often a match was found already, if a given value is achieved no new item will be found. 
    matching = {}     
    for key, value in reference_dict.items():
        if tolerance != 0:
            if tolerance_type == 'rel': 
                t = value * tolerance
                minval = int(np.round(value - t, 0))
                maxval = int(np.round(value + t, 0))
                values_to_match[key] = list(range(minval, maxval + 1))
            elif tolerance_type == 'abs':
                if not isinstance(tolerance, int): 
                    raise ValueError('If absolute tolerance is chosen, tolerance must be an integer')
                minval = value - tolerance
                maxval = value + tolerance
                values_to_match[key] = list(range(minval, maxval))
        else: 
            # this needs to be done 
            values_to_match = 'some directly handed in dictionary '
            raise NotImplementedError
    
    random.seed(seed)
    random_items = [] 
    on_hold_items = []

    # the int is always rounding off --> minimum matches if not equal
    number_of_matches = int(n/len(reference))

    while len(random_items) < n:
        # internal check 
        if len(random_items) != len(set(random_items)):
            print('There are duplicates in the sets, rework the function!!! (take set instead of list!)')
            raise ValueError

        if len(all_items) > 0: 
            _item = random.choice(all_items)
            # get the value assigned to the item
            _item_value = _all_dict[_item]
            for key, valrange in values_to_match.items(): 
                if _item_value in valrange:
                    if matching.get(key) == None:  
                        matching[key] = 1
                        random_items.append(_item) 
                        break
                    elif matching[key]: 
                        # to have a equal representation
                        if matching[key] < number_of_matches:
                            matching[key] += 1
                            random_items.append(_item) 
                            break
                        else: 
                            # actually matching but at this time not needed anymore
                            on_hold_items.append(_item)
                            continue 
            # delete so cant be chosen again
            all_items.remove(_item)        
        elif (len(on_hold_items) > 0) & (np.min(list(matching.values())) == number_of_matches):
            if number_of_matches * len(reference) < n:
                _number_of_matches = number_of_matches + 1

                _item = random.choice(on_hold_items)
                # get the value assigned to the item
                _item_value = _all_dict[_item]
                for key, valrange in values_to_match.items(): 
                    if _item_value in valrange:
                        if matching.get(key) == None:  
                            # should not happen 
                            raise ValueError
                        elif matching[key]: 
                            # to have a equal representation
                            if matching[key] < _number_of_matches:
                                matching[key] += 1
                                random_items.append(_item) 
                                break
                            else: 
                                # actually matching but at this time not needed anymore
                                continue 
                on_hold_items.remove(_item)                          
        else:
            print('no more terms for matching length found than %s\nitem(s) with minimum matches:' %len(random_items))
            min_match = np.min(list(matching.values()))
            print({k:[v, _all_dict[k]] for k,v in matching.items() if v == min_match})
            break
    min_match = np.min(list(matching.values()))
    #print({k:[v, _all_dict[k]] for k,v in matching.items() if v == min_match})
    #print({k:v for k,v in matching.items() if v != number_of_matches})
    return random_items