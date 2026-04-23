# This file shall serve to manage databases for interactome, for Gene Mapping etc 
# TODO: combine with update_gene_identifer.py which is already solving the problem for the mapping databases

import os
from typing import Dict
import logging
from os import listdir
from os.path import isfile, join


# this shall contain cross project data
import configparser
config = configparser.ConfigParser()
config.read('config_paths.ini')
project_basepath = config['base']['path']

tree = {'results' : os.path.join('results'),
        'translations': os.path.join('results', 'translations'), 
        'figures': os.path.join('results', 'figures'),
        'genes': os.path.join('results', 'genes'), 
        'params': os.path.join('results', 'parameter'), 
        'enrichment': os.path.join('results', 'parameter', 'enrichment'),
        'net': os.path.join('results', 'networks'), 
        'others': os.path.join('results', 'others'), 
        'rdm': os.path.join('results', 'random_samples'),          
    }

dirs = {'input': os.path.join(os.path.dirname(os.getcwd()), 'input'),
    'mappers': os.path.join(os.path.dirname(os.getcwd()), 'input', 'mappers'),
    'interactomes':os.path.join(os.path.dirname(os.getcwd()), 'input', 'interactomes'),
    'associations': os.path.join(os.path.dirname(os.getcwd()), 'input', 'gene_associations'), # GO, tissue ...
}
class Paths: 
    """Handles the paths, takes a project specific folder as an input, subdirectories are fixed"""
    def __init__(self, folder: str = ''): 
        # dirctories for cross project data
        self.dirs = {'input': os.path.join(os.path.dirname(os.getcwd()), 'input'),
                        'mappers': os.path.join(os.path.dirname(os.getcwd()), 'input', 'mappers'),
                        'interactomes':os.path.join(os.path.dirname(os.getcwd()), 'input', 'interactomes'),
                        'associations': os.path.join(os.path.dirname(os.getcwd()), 'input', 'gene_associations'), # GO, tissue ...
                    }
        self.general = self.dirs.keys()
        self.folder = folder
        if self.folder != '': 
            self.project_basepath = project_basepath
            # directories for each project
            self.tree = tree
            self.dirs = self.make_project_paths(self.dirs)
            folder = self.folder
            dirs = make_project_paths(self.folder)

    
    @property
    def files(self) -> Dict:
        self._files = {}
        for k, path in self.dirs.items(): 
            if os.path.exists(path): 
                self._files[k] = [f for f in listdir(path) if isfile(join(path, f))]
        return self._files

    def make_project_paths(self, _dirs: Dict) -> Dict:
        """Returns a dict specific for the project"""
        import posixpath
        #path = path.replace(os.sep, posixpath.sep)
        # print(os.path.join(self.project_basepath, self.folder))
        for key, value in self.tree.items(): 
            _dirs[key] = os.path.join(self.project_basepath, self.folder, value)
            if key in ['input', 'results']: 
                if not os.path.exists(_dirs[key]): 
                    os.makedirs(_dirs[key])
        return _dirs

    def get_project_paths(self) -> Dict:
        return self.dirs

#folder = 'no folder'




def make_project_paths(folder: str, dirs: Dict = dirs, tree: Dict = tree) -> Dict:
    """Returns a dict specific for the project"""
    import posixpath
    #path = path.replace(os.sep, posixpath.sep)
    # print(os.path.join(project_basepath, folder))
    for key, value in tree.items(): 
        dirs[key] = os.path.join(project_basepath, folder, value)
    pass

def get_project_paths(dirs = dirs):
    return dirs

def get_folder_projectpath(folder_key, dirs = dirs): 
    """checks whether folder exists else makes one"""
    path = dirs[folder_key]
    if not os.path.exists(path): 
        os.makedirs(path)
    return path