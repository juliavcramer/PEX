#this file holds funtionality to download and parse a drugbank file. 
import os
import xml.etree.ElementTree as ET
import collections
import pandas as pd

from utils.data_managing import dirs 
from datetime import datetime
from utils.translation import translate_genes

def getRootElement(path_to_file = os.path.join(dirs['associations'], 'automated_download', 'DrugBank_drugbank.xml')):
    """For unzipped xml file"""
    if not os.path.isfile(path_to_file): 
        raise 'file does not exist'
    with open(path_to_file) as xml_file:
        tree = ET.parse(xml_file) 
    #get root element from drugbank file
    root = tree.getroot()
    return (root)

# parse drugs
# function that returns a pandas dataframe with drugs, drugbank_id, name and description
# CAVE: slow, use only once and save results in .tsv file for further processing
def getDrugs(ns, rootElement):
    print (ns)
    rows = list()
    for drug in rootElement:
        row = collections.OrderedDict()
        assert drug.tag == ns + 'drug'
        row['type'] = drug.get('type')
        row['drugbank_id'] = drug.findtext(ns + "drugbank-id[@primary='true']")
        row['name'] = drug.findtext(ns + "name")
        row['description'] = drug.findtext(ns + "description")
        row['groups'] = [group.text for group in
            drug.findall("{ns}groups/{ns}group".format(ns = ns))]
        row['categories'] = [x.findtext(ns + 'category') for x in
            drug.findall("{ns}categories/{ns}category".format(ns = ns))]
    
        # Add drug aliases
        aliases = {
            elem.text for elem in 
            drug.findall("{ns}international-brands/{ns}international-brand".format(ns = ns)) +
            drug.findall("{ns}synonyms/{ns}synonym[@language='English']".format(ns = ns)) +
            drug.findall("{ns}international-brands/{ns}international-brand".format(ns = ns)) +
            drug.findall("{ns}products/{ns}product/{ns}name".format(ns = ns))
        }
        aliases.add(row['name'])
        row['aliases'] = sorted(aliases)

        rows.append(row)
    
    rows = list(map(collapse_list_values, rows))
    #resorting
    columns = ['drugbank_id', 'name', 'type', 'groups', 'categories', 'description', 'aliases']
    drugbank_df = pd.DataFrame.from_dict(rows)[columns]
    return (drugbank_df)

# helper function to format multiple value columns and separate each value by |
def collapse_list_values(row):
    for key, value in row.items():
        if isinstance(value, list):
            row[key] = '|'.join(value)
    return row

# parse proteins
# function that returns a pandas dataframe consisting of drug target
# categories = 'target', 'enzyme', 'carrier', 'transporter'
def getDrugTargets(ns, rootElement, categories, organism):
    protein_rows = list()
    for drug in rootElement:
        row = collections.OrderedDict()
        drugbank_id = drug.findtext(ns + "drugbank-id[@primary='true']")
        for category in categories:
            proteins = drug.findall('{ns}{cat}s/{ns}{cat}'.format(ns=ns, cat=category))
            for protein in proteins:
                org = protein.findtext('{}organism'.format(ns))
                if(org in organism):
                    row = {'drugbank_id': drugbank_id, 'category': category}
                    row['organism'] = org
                    row['known_action'] = protein.findtext('{}known-action'.format(ns))
                    actions = protein.findall('{ns}actions/{ns}action'.format(ns=ns))
                    row['actions'] = '|'.join(action.text for action in actions)
                    row['gene_name'] = protein.findtext("{ns}polypeptide/{ns}gene-name".format(ns=ns))
                    # CAVE: assumes that there is only one hgnc id per protein
                    row['HGNC'] = protein.findtext(
                        "{ns}polypeptide/{ns}external-identifiers/{ns}external-identifier[{ns}resource='HUGO Gene Nomenclature Committee (HGNC)']/{ns}identifier".format(ns=ns))
                    uniprot_ids = [polypep.text for polypep in protein.findall(
                        "{ns}polypeptide/{ns}external-identifiers/{ns}external-identifier[{ns}resource='UniProtKB']/{ns}identifier".format(ns=ns))]            
                    if len(uniprot_ids) != 1:
                        continue
                    row['UniProtKB-AC'] = uniprot_ids[0]

                    protein_rows.append(row)

    protein_df = pd.DataFrame.from_dict(protein_rows)
    return (protein_df)

def parse_drugbank(ns, folder, organism = ['Humans'], categories = ['target','enzyme', 'carrier', 'transporter']): 
    """Main function to parse the drugbank database and store the important variables"""
    data_folder = folder
    xml_path = os.path.join(data_folder, 'drugbank.xml.zip')
    drugs_path = os.path.join(data_folder,'DrugBank_drugs.tsv')
    targets_path = os.path.join(data_folder, 'DrugBank_drugTargets.tsv')

    print ('Adapt files from drugbank . . .')
    root = getRootElement()

    # save drugs and proteins in separate tsv files. these files can be reused for further processing. 
    drugbank_df = getDrugs(ns, root)
    writeDF(drugs_path, drugbank_df)
    
    # save drug targets
    proteins_df = getDrugTargets(ns, root, categories, organism)
    # add 1 column with entrez ID: 
    print(proteins_df['HGNC'].head())
    proteins_df['GeneID'] = translate_genes(proteins_df['HGNC'], source = 'HGNC', target = 'GeneID', 
                                            conflict = 'first', mapper = os.path.join(dirs['input'], 'custom_gene_mapper_HGNC.txt'))
    writeDF(targets_path, proteins_df) 
    return



#---------generic functions. this section should be put elswhere (probably utils.py)
#writes data frame to tab seperated file. 
#currently overwrites an existing file but logs these changes in download history
def writeDF(path_to_file, df):
    df.to_csv(path_to_file, sep='\t', index=False)
    print ("file written to {}".format(path_to_file))
    hist = open(os.path.join(os.path.dirname(path_to_file) ,'download_history.txt'), 'a+')
    hist.write('\nDate: %s' %datetime.now())
    hist.write('\n%s (re-)created\n' % os.path.basename(path_to_file))
    return

#reads data frame
def importDF(path_to_file):
    if not os.path.isfile(path_to_file): return
    df = pd.read_csv(path_to_file, sep = '\t')
    return (df)
# ------------- end