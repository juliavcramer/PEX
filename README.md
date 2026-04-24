# PEX
Repository for "Peroxisomal interactome mapping enables network-based modelling of function and disease" Gersting et. al (under submission) <br>
Thank you for using this repo. If this code helps your work, we would appreciate it if you could cite our publication.

### Requirements
This Repo is only tested on mac os Sequoia 15.7.4 and python 3.9.4 directly installed from python.org. <br>
As this project started in 2021, python version and package versions were not updated throught the project for reproducability reasons.

### Getting started 
1. Clone the repository: 

    > git clone git@github.com:UCRC/PEX.git <br>
    > cd ./PEX


2. Create a virtual environment (make sure you) have the correct python version installed (3.9.4)

    > python -m venv .venv <br>
    > source .venv/bin/activate

3. Please verify the python version by typing 

    > which python <br>

    Output should point to the directory of the current .venv
    
    > python --version 

    Output shall be 3.9.4 <br>
    Note: This code is only tested on python 3.9.4 

4. Update Pip and Install requirements (these are the requirements which can be used for a exact reproduction of the results)

    > pip install --upgrade pip <br>
    > pip install -r requirements.txt 

    Note: we used pip version 26.0.1 <br>

    If these requirements cannot be installed, we provide a second requirements with numpy, scipy, pandas, statsmodel and goatools versions not pinned strictly to the exact versions used for the paper for easier installation. Please note this second requirement_loose.txt is only tested for running but might not reproduce the exact same results as published and warnings might occur.

    > pip install -r requirements_loose.txt 

5. Clone flowcentrality from reemagit

    > git clone https://github.com/reemagit/flowcentrality.git 

6. Adapt the config files: <br>
   
    config_path_CHANGE.ini: <br>
    enter the path to the root directory (.../your/path/PEX) where the results will be stored. <br>
    save the file as "config_path.ini" <br>
    
    config_downloads_CHANGE.ini<br>
    enter your username and password for DrugBank database else your cant download them. <br>
    save the file as "config_downloads.ini"

7. Download the experimental data, the Interactome Data and the data where the respective version cannot be accessed via archives (HGNC and NCBI) from zenodo.org (DOI: 10.5281/zenodo.19710584) and paste them in the 'input' folder in your directory directly. <br>
   
    create folder named 'input' in your root directory (same as you set in the config_path.ini) and store the provided files from zenodo there <br>

8.  Adjust the two mapping databases from NCBI and HGNC, unfortunately these databases have no archive, so the used dataview is provided on the server see 7. 
   
    > python databases/adjust_gene_identifiers.py

9.  Download the databases by running (this requires some of the databases on the server from 7., so step 7 has to be conducted first) 

    > python databases/download.py <br>

    This will download and process the other publicly available databases needed for the analysis

10. Start the jupyter notebook: 

    > jupyter notebook

11.  Open the notebook (notebooks/PEX_interactome) and insert the path to the repo in the first block. 

Now you can start, have fun. 
