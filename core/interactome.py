# shall handle interactomes
import pandas as pd
import networkx as nx
import os
from collections import Counter 
import matplotlib.pyplot as plt
import numpy as np

# from goatools.obo_parser import GODag

# custom
# from utils.data_managing import dirs
from utils.general import HiddenPrints  
from utils.plotting import _colors

class Interactome: 
    def __init__(self, database_dir, cols = [0,1], keep_evidence = None, ID_types = [], additional_filters = None, outdir = None, name = 'Interactome'):
        self.database_dir = database_dir
        self.filter = keep_evidence
        self.database = self.load_database()
        self.cols = cols
        self.ID_types = ID_types
        self.outdir = outdir
        self.name = name

        if self.filter != None: 
            for column, values in self.filter.items():
                self.database = self.filter_database(column, values)

        if additional_filters: 
            for column, values in additional_filters.items():
                self.database = self.filter_database(column, values)
        
        self.make_mixed_df()
        #if 'GeneID' in ID_types: 
            # todo try makethe cols .astype(int)
        #    columns = self.database.columns
        #    self.database[columns[self.cols[0]]] = pd.to_numeric(self.database[columns[self.cols[0]]])
        #    self.database[columns[self.cols[1]]] = pd.to_numeric(self.database[columns[self.cols[1]]])
        
        self.G = self.get_graph() # networkx graph object with all its functions
    
    def make_mixed_df(self): 
        """loops though all columns and converts string to int/float where possible"""
        for col in self.database.columns: 
            self.database[col] = pd.to_numeric(self.database[col], errors='coerce').fillna(self.database[col])
        pass

    def run(self, save = False, color = False): 
        self.info()
        if 'UniProtKB-AC' in self.ID_types: 
            self.count_isotopes()
        print ('Density of the graph: %s' % self.density())
        self.find_selfloops()
        if color: 
            self.degree_distribution(save= save, color = color)
        else: 
            self.degree_distribution(save= save)
        self.min_max_degree()
        
        if color: 
            self.check_scale_free(save= save, color = color)
        else: 
            self.check_scale_free(save = save)
        
        basics = {
            'nodes' : len(self.G.nodes()),
            'edges' : len(self.G.edges()),
            'average_degree' : np.mean(list(dict(self.G.degree()).values())),
            'density' : self.density(),
            'n_selfloops' : len(self.selfloops),
            'n_selfloops[%]' : len(self.selfloops)/(len(self.G.nodes()))*100,
            # 'diameter': nx.diameter(self.G), 
            'clustering coefficient' : nx.average_clustering(self.G)
        }
        if 'UniProtKB-AC' in self.ID_types:
            basics['n_isotopes'] = len(list(self.isotopes))
            basics['n_isotopes[%]'] = len(list(self.isotopes))/(len(self.G.nodes()))*100
        basics = pd.Series(basics)
        if save: 
            basics.to_excel(os.path.join(self.outdir, self.name + '_basic_graph_numbers.xlsx'))
        print (basics)
        pass

    def load_database(self): 
        df = pd.read_csv(self.database_dir, sep = "\t", low_memory=False)
        return df 

    def filter_database(self, filter_column, filter_value, operator = 'greater'): 
        """filter database for one column"""
        if isinstance(filter_value, str):
            database = self.database[self.database[filter_column]==filter_value]
        elif isinstance(filter_value, list) or isinstance(filter_value, set): 
            database = self.database[self.database[filter_column].isin(filter_value)]
        elif isinstance(filter_value, float): 
            if operator == 'greater': 
                database = self.database[self.database[filter_column] > filter_value]
            elif operator == 'smaller':
                database = self.database[self.database[filter_column] < filter_value]
            elif operator == 'equal':
                database = self.database[self.database[filter_column] == filter_value]

        else: raise NotImplementedError
        return database    

    def get_graph(self):    
        G = nx.Graph()
        G = nx.from_pandas_edgelist(self.database, self.database.columns[self.cols[0]], self.database.columns[self.cols[1]])
        return G 
    
    def info(self):
        return print(nx.info(self.G))
    
    def analyse_sources(self): 
        if not 'UCR' in self.name: 
            raise ValueError('Not implemented for this database')
        
        for source in set(self.database['Source']):
            print(source)
        pass

    def density(self):
        return nx.density(self.G)
    
    def degree_distribution(self, G = None, figsize = (7,5), save = False, color =_colors[1]): 
        from utils.plotting import basic_histogram
        if G == None: 
            graph2analyze = self.G
        else:
            graph2analyze = G
        degrees = []
        for n in self.G.nodes():
            degrees.append(graph2analyze.degree(n))

        print (len(degrees))
        basic_histogram(degrees, 
                title = 'Distribution of the degrees',
                ylabel = 'Degree', 
                xlabel = 'Count', 
                bins = None, 
                color = color, 
                save = save,
                fname = os.path.join(self.outdir, str(self.name + '_degree_distribution')))
        pass

    def min_max_degree(self): 
        degrees = {}
        for n in self.G.nodes():
            degrees[n] = self.G.degree(n)
        self.degrees = dict(sorted(degrees.items(), key=lambda item: item[1]))
        self.max_degree = {}
        print('Three highest degree')
        for i in reversed(list(self.degrees.items())[-3:]):
            print('%s : %s'%(i[0],i[1]))
            self.max_degree[i[0]] = i[1]
        print('Three lowest degree')
        for i in list(self.degrees.items())[:3]:
            print('%s : %s'%(i[0],i[1]))
        return

    def check_scale_free(self, save = False, color = _colors[2]): 
        degree_sequence = sorted([d for n, d in self.G.degree() if d !=0], reverse=True)
        degree_count = dict(Counter(degree_sequence))
        from utils.plotting import basic_scatter, scatter_with_regression
        fig = plt.figure(constrained_layout=True, figsize=(10, 4))
        ax = fig.subplots(1,2)

        basic_scatter(list(degree_count.keys()),    
                        list(degree_count.values()),  
                        ax[0], 
                        color = color,
                        ylabel = 'Count',
                        xlabel = 'Degree',
                        title= '')
        basic_scatter(np.log(list(degree_count.keys())),    
                        np.log(list(degree_count.values())),  
                        ax[1], 
                        color = color,
                        ylabel = 'Count[log]',
                        xlabel = 'Degree[log]',
                        title = '',
                        regression = True)
       
        plt.suptitle('Scale Free network?')
        if save: 
            print(self.name)
            print(self.outdir)
            plt.savefig(os.path.join(self.outdir, str(self.name + '_scale_free.pdf')))
        plt.show()
        pass

    def find_selfloops(self, get = False): 
        s = nx.number_of_selfloops(self.G)
        a = len(self.G.nodes)
        print ('This graph has %s selfloops, these are %s%% (%s/%s) of all nodes' %(s, np.round(s/a*100,2), s, a))
        self.selfloops = list(nx.nodes_with_selfloops(self.G))
        if get == True:
            return self.selfloops
        else: 
            pass
    
    def count_isotopes(self): 
        all_proteins = set(self.G.nodes())
        with HiddenPrints(): 
            self.isotopes = set(count_isotopes_uniprot(all_proteins))
        print('Number of isotopes: %s' %len(self.isotopes))
        pass
    
def count_isotopes_uniprot(proteins): 
    isotopes = []
    for p in proteins: 
        if '-' in p: 
            isotopes.append(p) 
    if len(isotopes) > 0: 
        print ('There are %s isotopes in the list first are shown: %s' %(len(isotopes), isotopes[:10]))
    return isotopes 