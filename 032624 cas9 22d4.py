#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Oct 14 15:43:12 2023

@author: ianferguson
"""
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Mar 18 20:19:19 2023

@author: ianferguson
"""
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
qPCR analysis script
input is Well Positions and Ct values, in one sheet of excel input
key is specified in a seccond sheet of excel input
calculates delta delta Ct values for input Ct matrix
user inputs ref

@author: ianferguson
"""


import os
import pandas as pd
import numpy as np
import matplotlib as mpl
from matplotlib import pyplot as plt
import statistics
import scipy.optimize as opt
#import seaborn as sns

# user sets path to data
path = '/Users/ianferguson/Desktop/Khavari Lab/3t3_L1_Diffs_22D4/032624 cas9 22d4'
os.chdir(path)


# parameters, set by user
# reference gene, set by user
ref = 'ActB'
# control sample, set by user
ctrl = 'ST'
# threshold forCp max, set by user
Cp_threshold = 35

# replicate strategy
# set to one of
# none, technical, biological
# rep_method = 'technical'

# qPCR data is input by user
# formatting note - stored as xlsx file,
# formatting - user puts the well position and Ct values in a sheet called data
# map genes to row IDs in sheet named targets
# map samples to column IDs in sheet named samples

excel_sheet = '032624 cas9 22d4.xlsx'

data = pd.read_excel(excel_sheet,
                     sheet_name = 'data')

# gene names
targets = pd.read_excel(excel_sheet,
                     sheet_name = 'targets')

# sample group info
samples = pd.read_excel(excel_sheet,
                     sheet_name = 'samples_group')

# genes can be columns and samples can be rows without changing script
# but a more complex plate setup would require some implementation

# extract rows and columns from position column in data file
# note that plate_row and plate_column
plate_row = []
plate_column = []

# from data extract plate column and row
for i in range(data.shape[0]):
    plate_row.append(str(data.Pos[i][0]))
    plate_column.append(int(data.Pos[i][1:]))

# add plate row and column info to the data
# match to gene names and samples
# gene_index and sample_index should be defined here depending on how the plate is set up
data['gene_index'] = plate_row
data['sample_index'] = plate_column

# add gene information to Ct data
data['Gene'] = ['none']*data.shape[0]

for i in range(targets.shape[0]):
    col = targets.ID[i]
    gene = str(targets.Gene[i])
    data['Gene'][data.gene_index == col] = gene


# Add sample info into dataframe
sample_list = []
# iterate through data
for i in range(data.shape[0]):
    row = data.sample_index[i]
    #print(row)
    # get sample info corresponding to plate column at current entry in dataframe
    if row in samples.ID.tolist():
        #print(col)
        match = str(samples[samples.ID == row]['Sample'].tolist()[0])
        #print(match)
    else:
        match = 'none'
    # print(match)
    # append matched sample name to sample list
    sample_list.append(match)
    

# add sample list to dataframe
data['Sample'] = sample_list

# remove rows where there is no gene
data = data[data.Gene != 'none']
# remove data points where no sample exists
data = data[data.Sample != 'none']


# replace NaN Cp values with the max, 35
data.Cp = data.Cp.replace(to_replace = np.nan, value = Cp_threshold)


# remove no dna column from Gene list and data
targets = targets[targets.Gene != 'no dna']
data = data[data.Gene != 'no dna']

# reduce data to relevant columns
data = data[['Gene', 'Sample', 'Cp']]

#data.to_csv('071822 fructose mannose v2_raw_data.csv')

# create two empty dataframes for holding calculations
# dataframe 1 - dCts - stores delta Ct values
# dCts stands for delta Ct values
dCts = pd.DataFrame()
dCts['Gene'] = data.Gene.unique()
for sample in data.Sample.unique():
    dCts[sample] = ['none']*dCts.shape[0]
# dataframe 2 - errors - stores standard deviations
errors = pd.DataFrame()
errors['Gene'] = data.Gene.unique()
for sample in data.Sample.unique():
    errors[sample] = ['none']*errors.shape[0]



# delta Ct values matrix using reference gene
# iterate through the genes
for gene in data.Gene.unique():
    # iterate through samples
    for sample in data.Sample.unique():
        Ct = data[data.Gene == gene][data.Sample == sample].Cp
        Ct_ref = data[data.Gene == ref][data.Sample == sample].Cp
        # print(gene, sample, Ct, Ct_ref)
        # get delta Cp value
        # ie the difference between Cp mean and ref Cp mean
        dCt = Ct.mean() - Ct_ref.mean()
        # calculate standard deviation of dCt, ie -
        # square root of the sum of the squares of the standard deviations of target gene and ref gene
        dCt_std = np.sqrt(np.square(Ct.std()) + np.square(Ct_ref.std()))
        # add these into storage dataframes
        dCts[sample][dCts['Gene'] == gene] = dCt
        errors[sample][dCts['Gene'] == gene] = dCt_std

# remove control gene from dCts and errors
dCts = dCts[dCts.Gene != ref]
errors = errors[errors.Gene != ref]

# create empty dataframes for storing Ct values
ddCts = pd.DataFrame()
ddCts['Gene'] = dCts.Gene.unique()
for sample in data.Sample.unique():
    ddCts[sample] = ['none']*dCts.shape[0]


# iterate through genes
for gene in dCts.Gene.unique():
    # iterate through samples
    for sample in data.Sample.unique():
        dCt_ctrl = dCts[dCts.Gene == gene][ctrl].item()
        dCt_sample = dCts[dCts.Gene == gene][sample].item()

        # get ddCt
        ddCt = dCt_ctrl - dCt_sample

        # error
        # error = errors[sample][errors.Gene == gene].item()
        ddCts[sample][ddCts.Gene == gene] = ddCt



# remove control condition from ddCts
ddCts = ddCts.drop([ctrl], axis = 1)
errors = errors.drop([ctrl], axis = 1)

# melt dataframe
ddCts = ddCts.melt(id_vars = 'Gene', var_name='Sample',
           value_name='ddCt')
errors = errors.melt(id_vars = 'Gene', var_name='Sample', value_name='error')

# add column to denote target gene expression relative to reference
ddCts['Target_relative_to_ref'] = 2**(ddCts['ddCt'])

# add column name to join dataframes
ddCts['Sample_Gene_ID']  = ddCts['Sample'] + '_' + ddCts['Gene']
errors['Sample_Gene_ID']  = errors['Sample'] + '_' + errors['Gene']


output = ddCts.merge(errors[['Sample_Gene_ID', 'error']],
                            on = 'Sample_Gene_ID' )

# final output
output['confidence_interval'] = (2**output['error'])*output['ddCt'] - output['ddCt']

# export output to csv for plotting with ggplot2
output.to_csv("rep1.csv")


# Make grouped barplot
def grouped_barplot(df, cat,subcat, val , err):
    #sns.set_theme(style="whitegrid")
    u = df[cat].unique()
    x = np.arange(len(u))
    subx = df[subcat].unique()
    offsets = (np.arange(len(subx))-np.arange(len(subx)).mean())/(len(subx)+1.)
    width= np.diff(offsets).mean()
    for i,gr in enumerate(subx):
        dfg = df[df[subcat] == gr]
        plt.bar(x+offsets[i], dfg[val].values, width=width,
                label="{}".format(gr), yerr=dfg[err].values)
    plt.xlabel('')
    plt.ylabel('')
    plt.xticks(x, u, rotation = 45)
    plt.legend(bbox_to_anchor=(1.04,1), loc="upper left")
    #plt.show()
    # if desired save plot
    plt.savefig("qPCR_plot.png", dpi=300)




grouped_barplot(df = output,
                cat = 'Gene',
                subcat = 'Sample',
                val = 'ddCt',
                err  = 'error'
                )


#grouped_barplot(df = output,
#                cat = 'Gene',
#                subcat = 'Sample',
#                val = 'Target_relative_to_ref',
                # err  = 'confidence_interval'
#                )
