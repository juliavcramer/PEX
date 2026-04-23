# Purpose: translates the genes (e.g. GeneID to Symbol)
import os
from collections import Counter
import pandas as pd 

# custom
from utils.data_managing import dirs, get_folder_projectpath
from utils.general import flatten

def translate_gene(gene, source = 'GeneID', target = 'Symbol', mapper = str(dirs['mappers']+ '/custom_gene_mapper_NCBI.txt')): 
    if isinstance(mapper, str): 
        mapper = pd.read_csv(str(mapper), sep = "\t", low_memory = False)
    
    # keep only entries where target is not empty
    mapper.dropna(subset = [target], inplace = True)
    # check whether theres multplie ways to translate the gene
    if gene in mapper[source]: 
        if dict(Counter(mapper[source]))[gene] > 1:
            print('Gene can be translated the follwing')
            print(mapper[mapper[source] == gene])
    
    mapper = pd.Series(mapper[target].values, index=mapper[source]).to_dict()    
    gene = mapper.get(gene) 
    return gene 

def translate_genes(genes, source = 'GeneID', target = 'Symbol', mapper = os.path.join(dirs['input'], 'custom_gene_mapper_NCBI.txt'), 
                    conflict = 'all', outfile = 'translation.txt', return_mapper = False, save = False, folder = None): 
    genes = list(genes)
    if '.xlsx' in mapper: 
        _mapper = pd.read_excel(str(mapper)) 
    else:
        _mapper = pd.read_csv(str(mapper), sep = "\t")  
    # keep only entries where target and source is not empty
    _mapper.dropna(subset = [target, source], inplace = True)

    # find genes which are several times in "source"
    _duplicates = _mapper[_mapper.duplicated(subset= source, keep = False)]
    conflict_elements = set(_duplicates[source].to_list())
    
    # print all genes which shall be translated but are conflict
    print ("%s out of %s genes have a conflict during translation" %(len((set(genes) & conflict_elements)), len(set(genes))))
    
    for gene in (set(genes) & conflict_elements):
        print ("%s is multiple times in mapper and can be translated the following: \n%s" % (gene, _duplicates[_duplicates[source] == gene]))

    if len((set(genes) & conflict_elements)) > 0:
        print('\nThe %s - method was determined to handle the conflicts' % conflict)

    # all possibilities
    if conflict == 'all':
        # take all genes without duplicates and make a dict from them 
        _mapper = _mapper[~_mapper.duplicated(subset= source, keep = False)]
        _mapper = pd.Series(_mapper[target].values, index=_mapper[source]).to_dict()

        for gene in (set(genes) & conflict_elements):
            # add a list of all translation possbilities
            _mapper[gene] = _duplicates[_duplicates[source] == gene][target].to_list()
        
    else: 
        # NOTE: This part is not recommended to use
        if conflict == 'first':
            _mapper = _mapper[~_mapper.duplicated(subset= source, keep = 'first')]     
        # todo implement: use translation where HGNC exist and type of gene = protein coding 
        elif conflict == 'custom': # this part is specific for the NCBI_mapper especially for Symbol to EntrezID
            # This option is work in progress and needs proper 
            # delete all duplicated
            _mapper = _mapper[~_mapper.duplicated(subset= source, keep = False)]
            # add only the custom chosen genes again. 
            for gene in (set(genes) & conflict_elements):
                choice = _duplicates[_duplicates[source] == gene].reset_index()
                # NOTE: There are cases where type_of_gene  is in none of the translations 'protein-coding', also type_of_gene is only in the NCBI mapper 
                # NOTE: Mitochondrial genes might have a 'MT-' in the beginning of the symbol. However both sybols seem to be accepted. 
                # Examples: 'ND4' seems to be only Mitochondrial: Symbol_from_nomenclature_authority 'MT-ND4'
                #  --> However the utoronto interactome uses mixed symbol (some times 'ND4', sometimes 'MT-ND4')
                # Example2: 'RNR1' there is a MT one and a normal one, however in the 'symbol' column of gene_info both are 'RNR1' in 
                # Symbol_from_nomenclature_authority they are differenciated ... None of them are 'protein-coding'
                choice = _duplicates[(_duplicates.type_of_gene == 'protein-coding') & (_duplicates[source] == gene)].reset_index()
                if choice.shape[0] > 1:
                    choice.dropna(subset = ['HGNC'], inplace = True)
                    choice.reset_index()
                    if choice.shape[0] > 1: 
                        print ("conflict cannot be solved with custom rules for gene %s" %gene)
                _mapper = _mapper.append(choice.loc[0,:])

        _mapper = pd.Series(_mapper[target].values, index=_mapper[source])
        _mapper = _mapper.to_dict()
        # show translation for the conflict genes
        for gene in (set(genes) & conflict_elements):
            print ("%s was translated the following: \n%s" % (gene, _mapper[gene]))
    
    if target == 'GeneID': 
        # make sure the entrez ID is in format int
        _mapper = {k: int(v) for k,v in _mapper.items()}

    if return_mapper == True: 
        return _mapper
    else: 
        nones = len([gene for gene in genes if gene not in _mapper.keys()])
        if nones > 0:
            print ("%s Genes which could not be translated and are now 'None': \n" %( nones))    
        _genes = [_mapper.get(gene) for gene in genes]
        
        
        if save == True:            
            out = pd.DataFrame({source: genes, target: _genes})
            outdir = get_folder_projectpath('translations')

            if folder != None: 
                outdir = os.path.join(outdir, folder) 

            if not os.path.exists(outdir): 
                os.makedirs(outdir)        
            out.to_csv(os.path.join(outdir, str(source + '2' + target + '_' + outfile)), sep = "\t", index = None)
        _genes = flatten(_genes)
        return _genes 

# def human_mouse_translation(genes, source_org = 'mouse, laboratory', source_id = 'EntrezGeneID', 
#                             target_org = 'human', target_id = 'HGNC ID', 
#                             outfile = 'translation.txt', outdir = '', save = False, option = 'general'): 
#     """alternatively if genes are given in entrez ID format, translate_genes with mapper gene_mapper_human_mouse_entrezID.txt can be used"""

#     if option == 'uniprot':
#         human_mouse = pd.read_csv(dirs['mappers'] + 'custom_gene_mapper_human_mouse_uniprot_OrthoDB.txt', sep = "\t") 
#         reference = 'OrthoDB'
#         organism_col = 'taxid'
#         _temp = {
#             10090 : 'mouse',
#             9606 : 'human'
#         }
#         source_col = str(_temp[source_org] + '_' + source_id)
#         target_col = str(_temp[target_org] + '_' + target_id)

#     elif option == 'general': 
#         human_mouse = pd.read_csv(dirs['mappers'] + "/other_HOM_MouseHumanSequence.rpt", sep = "\t") 
#         reference = 'DB Class Key' #before, changed 09.06.22 'HomoloGene ID'
#         # as there are several uniprot Ids in the SWISS_PRT IDs column: 
#         # NOTE this might be true for  other ID types as well
#         if (source_id == 'SWISS_PROT IDs') or (target_id == 'SWISS_PROT IDs'): 
#                 human_mouse['SWISS_PROT IDs'] = human_mouse['SWISS_PROT IDs'].str.split(',', expand = False)
#                 human_mouse = human_mouse.explode('SWISS_PROT IDs').reset_index(drop = True)
                
#         organism_col = 'Common Organism Name'
#         source_col = str(source_org[:5] + '_' + source_id)
#         target_col = str(target_org[:5] + '_' + target_id)
#     else: 
#         raise NotImplementedError

    
#     # create subsets of the dataframe
#     df_source = human_mouse[human_mouse[organism_col] == source_org][[reference, source_id]]   
#     df_target = human_mouse[human_mouse[organism_col] == target_org][[reference, target_id]]
#     del human_mouse
    
#     # delete redundant rows 
#     df_target = df_target[~df_target.duplicated(subset= [reference, target_id], keep = 'first')] 
#     df_source = df_source[~df_source.duplicated(subset= [reference, source_id], keep = 'first')] 
 
#     # NOTE: HomoloGene ID can have more than two (one mouse one human each) duplicates
#     # NOTE: In most of the cases 1 human has several mouse homologes but in some cases its the other way around
#     # NOTE: Sometimes multiple map to multiple... Cheers 
    
#     # the first dict is not affected from the duplicates genes can be already translated to homolo
#     print (df_source[[reference, source_id]].head())
#     _source2homolo = pd.Series(df_source[reference].values, index= df_source[source_id]).to_dict()
#     _geneshomolo = [_source2homolo.get(gene) for gene in genes] 
    
#     nones = len(set(genes)) - len(set(genes) & set(list(_source2homolo.keys())))
#     print("%s genes/proteins cannot be translated in first translation step" % nones)#(sum(x is None for x in genes)))

#     # find genes which are several times in "target"
#     _duplicates = df_target[df_target.duplicated(subset= reference, keep = False)] 
#     conflict_elements = set(_duplicates[reference].to_list())
#     conflict_elements = set(df_source[df_source[reference].isin(conflict_elements)][source_id].to_list())
    
#     # print all genes which shall be translated but are conflict
#     print ("%s out of %s genes have a conflict during translation" %(len((set(genes) & conflict_elements)), len(set(genes))))
#     for gene in (set(genes) & conflict_elements):
#         print ("%s is multiple times in mapper and can be translated the following: \n%s" % (gene, _duplicates[_duplicates[reference] == _source2homolo[gene]]))
#         print ('All options are chosen at the moment\n')
    
#     # create a second dict with all conflict elements needed in it
#     _homolo2target = df_target[~df_target.duplicated(subset= reference, keep = False)] 
#     _homolo2target = pd.Series(_homolo2target[target_id].values, index = _homolo2target[reference].values).to_dict()

#     for gene in (set(_geneshomolo) & set(_duplicates[reference].to_list())):
#         # add a list of all translation possbilities
#         _targets = list(set(_duplicates[_duplicates[reference] == gene][target_id].to_list()))
#         if len(_targets) == 1: 
#             _homolo2target[gene] = _targets[0]
#         else: 
#             _homolo2target[gene] = _targets

#     # store the result for manual decision making. 
#     if save == True: 
#         set_genes = list(set(genes))
#         out = pd.DataFrame({source_col: set_genes, 
#                     reference: [_source2homolo.get(gene) for gene in set_genes],
#                     target_col: [_homolo2target.get(_source2homolo.get(gene)) for gene in set_genes],
#                     'multiple_translations': ['y' if isinstance(_homolo2target.get(_source2homolo.get(gene)), list) else 'n' for gene in set_genes]})
#         out = out.explode(target_col).reset_index(drop = True)
#         outdir = get_folder_projectpath('translations')
#         out.to_csv(os.path.join(outdir , str( source_col + '2' + target_col + '_' + outfile)), sep = "\t", index = None)
    

#     # translate second part
#     _genes = [_homolo2target.get(gene) for gene in _geneshomolo if _homolo2target.get(gene)!= None]
#     # flatten the list as all conflicts are accepted atm
#     _genes = flatten(_genes)
#     nones = len(set(_geneshomolo)) - len(set(_geneshomolo) & set(list(_homolo2target.keys())))
#     print("%s genes/proteins cannot be translated in second translation step" % nones)#(sum(x is None for x in genes)))
#     return _genes
