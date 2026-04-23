# useful thing from internet: 
import os, sys
import pandas as pd 
import numpy as np
import itertools
from typing import List, Dict
from collections import Counter
from collections.abc import Iterable
from os import listdir
from os.path import isfile, join, isdir
import random

class HiddenPrints:
    """Mutes functions"""
    def __enter__(self):
        self._original_stdout = sys.stdout
        sys.stdout = open(os.devnull, 'w')

    def __exit__(self, exc_type, exc_val, exc_tb):
        sys.stdout.close()
        sys.stdout = self._original_stdout

def flatten(x):
    """Resolves nested list problem for int and str"""
    result = []
    for el in x:
        if isinstance(el, Iterable) and not isinstance(el, str):
            result.extend(flatten(el))
        else:
            result.append(el)
    return result

#def sort_dict(_dict):
#    _dict = dict(sorted((_dict).items(), key=lambda item: item[1]))
#    return _dict

#def read_googledocs(url, sheet, **kwargs): 
#    """Reads in sheet from google drive"""
#    csv_export_url = url.replace('/edit#gid=', '/export?format=csv&gid=')
#    # csv_export_url = re.sub('gid=\d','gid=%s' , csv_export_url)
#    separator = 'gid='
#    csv_export_url = csv_export_url.split(separator)[0]
#    csv_export_url = csv_export_url + separator + str(sheet)
#    print (csv_export_url)
#    df = pd.read_csv(csv_export_url, **kwargs)
#    return df

#def all_combinations(_list, length):
#    from itertools import combinations
#    return list(combinations(_list, length))

def get_files(folder, joinpath = False): 
    """folder is the path to the folder where the files shall be returned"""
    files = [f for f in listdir(folder) if isfile(join(folder, f)) if not f ==  '.DS_Store']
    files = [f for f in files if not '~' in f]  
    if joinpath: 
        files = [os.path.join(folder,f) for f in files if not '~' in f]  
    return files

#def get_folders(folder, joinpath = False): 
#    """folder is the path to the folder where the files shall be returned"""
#    files = [f for f in listdir(folder) if isdir(join(folder, f)) if not f ==  '.DS_Store']
#    files = [f for f in files if not '~' in f]  
#    if joinpath: 
#        files = [os.path.join(folder,f) for f in files if not '~' in f]  
#    return files
