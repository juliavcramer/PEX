# Shall contain the base download class 
import os 
import requests
import configparser
import logging
import sys
from requests.adapters import HTTPAdapter
import pandas as pd
import gzip
import shutil
import zipfile
import time 
import subprocess
import numpy as np
import argparse

sys.path.append(os.getcwd())
from utils.data_managing import Paths


class BaseDownload: 
    '''Shall handle the the download of the databases specified in conf_download.ini'''
    def __init__(self, section, url, protocol, db_name, db_type, user, password, versioned_url, version, version_delimiter, version_type, 
                compressed, rename, all_files, file_of_interest):
        self.section = section
        self.url = url
        self.protocol = protocol
        self.db_name = db_name
        self.db_type = db_type # one of mapper, association, interactome
        self.user = user
        self.password = password
        self.versioned_url = versioned_url  # boolean
        self.version = version
        self.version_delimiter = version_delimiter
        self.version_type = version_type
        self.compressed = compressed  # boolean 
        self.all_files = all_files
        self.file_of_interest = file_of_interest
        if rename != 'no': 
            self.rename = rename
        else: self.rename = False
        self.outdir =  os.path.join(Paths().dirs[str(self.db_type + 's')], 'automated_download')
        if not os.path.exists(self.outdir):
            os.makedirs(self.outdir)
        self.summary = {
            'URL': None, 
            'Server': None, 
            'Download': None, 
            'Unzip': None, 
            'Process': None,
        }
       
    def run(self): 
        print ('\nStart with %s: url: %s' %(self.db_name, self.url))
        if self.url == '': 
            # NOTE: some links are still missing
            self.summary['URL'] = 'failed'
            return self.summary

        # # get the url to download: 
        # if self.versioned_url: 
        #     # find the version which was downloaded the last time
        #     # There are 5 database which have the version in their URL: Drugbank, mentha, string, biogrid, bioplex. 
        #     # all of them without drugbank have the version in their filename as this script stores it
        #     #  --> read fname --> version --> check for newer version
        #     try:
        #         # for versioned urls a newer url must be found 
        #         # implemented only for biogrid
        #         self.update_url()
        #         # logger.info('url for %s was replaced by: %s' %(self.db_name, self.url)) 
        #         self.summary['URL'] = 'update success'
        #         # TODO: update the version in the config file
        #     except: 
        #         # logger.warning('url for %s could not be updated' % (self.db_name))
        #         self.summary['URL'] = 'update failed'
        #     pass
        
        try: 
            self.download()  
        except: 
            self.summary['Download'] = 'failed'
            print ('download failed')
            return self.summary
        else: 
            self.summary['Download'] = 'success'
            if self.compressed:
                try: 
                    # unzip the file delete the zipped one!
                    self.unpack()
                    self.summary['Unzip'] = 'success'
                except: 
                    self.summary['Unzip'] = 'failed'
                    logging.warning('File could not be unzipped')    
                    raise    
        return self.summary
         
    def download(self): 
        """Downlaod from url directly, dependent on protocol"""
        # give it a temporary name so in case of failing download the old download is not deleted directly
        self.tmp_path = os.path.join(self.outdir, str(self.db_name + '_tmp.txt'))
        self.path = self.tmp_path
        if self.protocol in [ 'http' , 'https']: 
            if self.db_name == 'HGNC': 
                import urllib.request
                import ssl
                ssl._create_default_https_context = ssl._create_unverified_context
                urllib.request.urlretrieve(self.url, self.path)
            else: 
                self.download_http(self.url)
        elif self.protocol == 'ftp': 
            self.download_ftp( timeout = 500)
        elif self.protocol == 'PSICQUIC': 
            self.download_psicquic()
        else: 
            raise NotImplementedError
        
        # when all was successful the file is renamed to its final name        
        self.path = self.join_path()
        self.fname = os.path.basename(self.path)
        os.rename(self.tmp_path, self.path)

    def update_url(self): 
        """some of the urls change with the version number, 
        this function tries to find a more up to date url so far only implemented for Biogrid"""
        if self.db_name == 'BioGrid': 
            self.update_biogrid_url()    
        else: 
            raise NotImplementedError
    
    def try_new_version(self, current_version, next_version):      
        print ('trying next version: %s' % next_version)
        new_url = self.url.replace(current_version, next_version)
        r = self.url_ok(new_url)
        print ('version existing')
        version = next_version
        return r.status_code, version
    
    def update_config(self, url, version):
        config = configparser.ConfigParser()
        config.read('config_downloads.ini')
        config.set(self.section, 'url', url)
        config.set(self.section, 'version', version)
        with open('config_downloads.ini', 'w') as configfile:
            config.write(configfile)
    
    def update_biogrid_url(self): 
        version = self.version
        current_version = version
        [a, b, c] = version.split(self.version_delimiter)
        _c = c
        status = 200
        while status == 200:
            # this is the ending of the next version this is specific for biogrid
            _c = int(_c) + 1
            next_version1 = self.version_delimiter.join([a, b, str(_c)])
            next_version2 = self.version_delimiter.join([a, str(int(b)+1), str(_c)]) 
            next_version3 = self.version_delimiter.join([str(int(a)+1),  '0' ,str(_c)])
            try: 
                status, version = self.try_new_version(current_version, next_version1)
            except: 
                print ('version not existing!')
                try: 
                    status, version = self.try_new_version(current_version, next_version2)
                except: 
                    print ('version not existing!')
                    try: 
                        status, version = self.try_new_version(current_version, next_version3)
                    except: 
                        print ('version not existing!')
                        status = 404
        if current_version == version: 
            print('No newer version was found!')
        else: 
            print('Latest version %s' %version)
            # finally update the download url
            self.url = self.url.replace(current_version, version)
            print(self.url)
            self.update_config(self.url, version)
        pass

    def unpack(self): 
        """Unpack zipped files, delete zipped"""
        path = self.path
        new_path = path
        for i in ['.gz', '.zip']:
            new_path = new_path.replace(i, '')
        if path != new_path: 
            if '.gz' in path: 
                with gzip.open(path, 'rb') as f_in:
                    with open(new_path, 'wb') as f_out:
                       shutil.copyfileobj(f_in, f_out) 

            elif '.zip' in path:
                zipdata = zipfile.ZipFile(path)
                zipinfos = zipdata.infolist()
                print('The zipped folder contains %s files' %len(zipinfos))

                # iterate through each file
                for zipinfo in zipinfos:
                    # This will do the renaming
                    if self.all_files: 
                        # if theres only one we name it after the downlaod link
                        if len(zipinfos) ==1:
                            zipinfo.filename = new_path.replace(os.path.dirname(os.getcwd()), '')
                        # otherwise we need to find another naming option
                        else: 
                            raise NotImplementedError
                        print ('Unpacking to %s' %zipinfo.filename)
                        zipdata.extract(zipinfo, path = os.path.dirname(Paths().dirs['input']))
                    else: 
                        # only take the file of interest
                        if self.file_of_interest in zipinfo.filename:
                            zipinfo.filename = os.path.join(self.outdir.replace(os.getcwd(), '') , str(self.db_name + '_' + zipinfo.filename))
                            print ('Unpacking only one to %s' %zipinfo.filename)
                            zipdata.extract(zipinfo)        
            else: 
                raise NotImplementedError

            # delete zipped file
            print('Removing after successful unpacking: %s' %path)
            os.remove(path)

            # replace fname with unzipped fname
            self.path = new_path
            self.fname = os.path.basename(self.path)
        else:
            print('not unpacking fname problem!')
        return

    def join_path(self): 
        """Creates  path to file, filname contains database name for clarity, 
        make sure this is called after the URL hast been updated"""
        query = 'query/taxidA:9606?taxidB:9606'
        tmp = self.url.replace(query, '')
        if os.path.basename(tmp) != '': 
            if self.rename: 
                return os.path.join(self.outdir, str(self.db_name + '_' + self.rename))
            else: 
                return os.path.join(self.outdir, str(self.db_name + '_' + os.path.basename(tmp)))
        else: 
            # PSICQUIC download
            return os.path.join(self.outdir, str(self.db_name + '.txt'))
    
    def download_ftp(self): 
        import shutil
        import urllib.request
        from contextlib import closing
        with closing(urllib.request.urlopen(self.url)) as r:
            meta = r.info()
            total_length = meta['Content-Length']
            with open(self.path, 'wb') as f:
                shutil.copyfileobj(r, f)
            self.check_file_size(total_length)
            self.summary['Method'] = 'ftp'
        return
    
    def download_http(self, url, timeout = (12.05, 27)):
        """downloads files with http protocol via requests library
        timeout = (connect, read)"""
        try: 
            response = self.url_ok(url = url, timeout = timeout)
        except: 
            raise
        else: 
            total_length = response.headers.get('content-length')
            with open(self.path, mode='wb') as myFile: 
                if total_length is None: # no content length header
                    print ('No file size found in request')
                    try: 
                        # try all at once
                        print('Trying to download all at once')
                        myFile.write(response.content)
                        self.check_file_size(total_length)
                        self.summary['Method'] = 'One-Piece'
                    except: 
                        print ('--failed')
                        try:
                            # the session timed out therefore the seesion needs to be restated again 
                            response = self.url_ok(url = url, timeout = timeout)
                            print('Chunking it')
                            dl = 0
                            some_size = 250 * 1e+6
                            print('This is some reference to see process... not gonna show 100%')
                            for data in response.iter_content(chunk_size=4096 *64): # *64 is new found on stack overlfow for stability?
                                dl += len(data)
                                myFile.write(data)
                                myFile.flush() #stability?
                                os.fsync(myFile.fileno()) #stability?
                                
                                # show loading bar
                                done = int(50 * dl / some_size)
                                sys.stdout.write("\r[%s%s]  Downloaded: %s MB" % ('=' * done, ' ' * (50-done), np.round(dl/1e+6, 4)))   
                                sys.stdout.flush()
                            sys.stdout.write("\n")
                            self.check_file_size(total_length)
                            self.summary['Method'] = 'Chunked'
                        except: 
                            start = time.time()
                            for line in self.run_wget(self.url, self.path):
                                sys.stdout.write(line)
                            print('Total time: %s min' % np.round(time.time() - start)/60, 3)
                            self.check_file_size(total_length)
                            self.summary['Method'] = 'Wget'
                else:
                    try: 
                        dl = 0
                        total_length = int(total_length)
                        for data in response.iter_content(chunk_size=4096 *64): # *64 found on stack overflow for stability?
                            dl += len(data)
                            myFile.write(data)
                            myFile.flush() #stability?
                            os.fsync(myFile.fileno()) #stability?
                            # show loading bar
                            done = int(50 * dl / total_length)
                            sys.stdout.write("\r[%s%s]" % ('=' * done, ' ' * (50-done)) )    
                            sys.stdout.flush()
                        sys.stdout.write("\n")
                        self.check_file_size(total_length)
                        self.summary['Method'] = 'Chunked'
                    except: 
                        start = time.time()
                        for line in self.run_wget(self.url, self.path):
                            sys.stdout.write(line, end='')
                            sys.stdout.flush()
                        print('Total time:', time.time() - start)
                        self.check_file_size(total_length)
                        self.summary['Method'] = 'Wget'   
            return
    
    def download_psicquic(self, query = 'query/taxidA:9606?taxidB:9606'): 
        """For psicquic the url needs a query extension"""
        self.url = self.url + query
        # the classic download works but most of the time the wget option is not successfull, so we try this at the very beginning
        try: 
            start = time.time()
            for line in self.run_wget(self.url, self.path):
                sys.stdout.write(line)
            print('Total time: %s min' % np.round(time.time() - start)/60, 3)
            # self.check_file_size(total_length)
            self.summary['Method'] = 'Wget'
        except: 
            self.download_http(url = self.url, timeout =(12.05, 60))
    
    def url_ok(self, url, timeout = (3, 5), max_retries = 8): 
        adapter = HTTPAdapter(max_retries=max_retries)
        session = requests.Session()
        session.mount(url, adapter)
        try:
            r = session.get(url, auth = (self.user, self.password), stream = True, timeout = timeout)
            r.raise_for_status()
        except requests.exceptions.HTTPError as err:
            self.summary['Server'] = r.status_code
            raise
        except requests.exceptions.ConnectionError as err:
            self.summary['Server'] = r.status_code
            raise
        except requests.exceptions.Timeout as err:
            self.summary['Server'] = r.status_code
            raise
        except requests.exceptions.RequestException as err:
            self.summary['Server'] = r.status_code
            raise
        except requests.exceptions.MissingSchema as err:
            self.summary['Server'] = r.status_code
            raise
        else: 
            self.summary['Server'] = r.status_code
            return r
    
    def run_wget(self, url, outfile):  
        """Another option to download the files"""
        cmd = ['wget', '--progress=dot:mega', '-O', outfile, url]
        p = subprocess.Popen(cmd, stderr=subprocess.PIPE, universal_newlines=True)
        for stderr_line in iter(p.stderr.readline, ""):
            yield stderr_line
        p.stderr.close()
        return_code = p.wait()
        if return_code:
            raise subprocess.CalledProcessError(return_code, cmd)

    def check_file_size(self, size_source): 
        """length source is the content length retrieved with request or urllib, deletes the file if failing"""
        size_stored = os.path.getsize(self.path)
        self.summary['Size_stored'] = str(np.round(size_stored/1e+6, 3)) + ' MB'
        print('The stored file has a size of: ~%s MB' % np.round(size_stored/1e+6, 3))
        if size_source != None: 
            try: 
                print('Stored: ' , size_stored)
                print('Source: ', size_source)
                assert int(size_source) == int(size_stored)
                self.summary['Size_correct'] = True
            except: 
                self.summary['Size_correct'] = False
        else: 
            self.summary['Size_correct'] = 'No reference'
            try: 
                assert size_stored != 0  
            except: 
                os.remove(self.path)
                raise

# ---------
# MAIN
# ---------
if __name__ == '__main__':  

    parser = argparse.ArgumentParser(description='download the databases used in the project')
    parser.add_argument('-n',
                        help    ='name of the db downloaded default downlaods all',
                        dest    ='db_name',
                        default ='all')
    parser.add_argument('-t',
                        help    ='db types such as mapper, interactome, association',
                        dest    ='type',
                        default = 'all')

    args = parser.parse_args()
    db_name_to_download = args.db_name
    db_type_to_download = args.type

    config = configparser.ConfigParser()
    config.read('config_downloads.ini')
    summary = {}
    print ('Starting download')
    for i in config.sections():
        if config[i].getboolean('download'):
            # Here you can manipulate to only download a certain category
            if (config[i]['type'] == db_type_to_download) or (db_type_to_download == 'all'): # ['mapper' , 'interactome', 'association']
                if (config[i]['name'] == db_name_to_download) or (db_name_to_download == 'all'):
                    download = BaseDownload(
                        section = i,
                        url = config[i]['url'], 
                        protocol = config[i]['protocol'], 
                        db_name = config[i]['name'],
                        db_type = config[i]['type'], 
                        user = config[i]['user'], 
                        password = config[i]['password'], 
                        versioned_url = config[i].getboolean('versioned_url'), 
                        version = config[i]['version'],
                        version_delimiter =  config[i]['version_delimiter'],
                        version_type =  config[i]['version_type'],
                        compressed = config[i].getboolean('compressed'),
                        rename = config[i]['rename'] ,
                        all_files = config[i].getboolean('all_files'),
                        file_of_interest = config[i]['file_of_interest'])
                    summary[i] = download.run()
                    if config[i].getboolean('needs_processing') and (summary[i]['Download'] == 'success'):
                        if config[i]['name'] == 'DrugBank': 
                            from databases.drugbank import parse_drugbank
                            parse_drugbank(ns = config[i]['ns'], folder = download.outdir)
                            summary[i]['Process'] = 'success'
                        elif i == 'gene_info from NCBI': 
                            from databases.adjust_gene_identifiers import adjust_NCBI_mapper
                            adjust_NCBI_mapper(download.fname, fdir = download.outdir, outfile = 'custom_gene_mapper_NCBI.txt') 
                            summary[i]['Process'] = 'success'
                        elif i == 'hgnc complete':
                            from databases.adjust_gene_identifiers import adjust_HGNC_complete_mapper
                            adjust_HGNC_complete_mapper(download.fname, fdir = download.outdir, outfile = 'custom_gene_mapper_HGNC_complete.txt') 
                            summary[i]['Process'] = 'success'
                        elif i in ['HPA_normal_tissue', 'HPA_consensus']: 
                            from human_protein_atlas import process_HPA
                            process_HPA(i, download.fname, fdir = download.outdir)
                            summary[i]['Process'] = 'success'
                        else: 
                            raise NotImplementedError

    print('\n\nDOWNLOAD OVERVIEW: \n')
    print(pd.DataFrame(summary).transpose())

