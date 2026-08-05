#Import: internal
# from pylab import *
import pandas as pd
import sys
import csv
import os

"""
    Created on Fri 29 Mar 2019
    @Author: Luisa Fernanda Rodriguez Diaz
    @org: Aarhus University, Stellar Astrophysic Centre

    Adapted by Cis Lagae (July 2024)
"""


def get_hav(sim, ver, nsnap, path=os.getcwd(), MHD=False):
    """
        Store the information contained in the hav file.
        Keys are dispayed when file is loaded.
        To get the content of a specific key:
        model.information['key']

    """
    hav_file = path + '/' + ''.join([sim,ver])+ '_' + '%05d'%(int(nsnap),) + '.hav'
    dx_file = path + '/' + sim + ver + '.dx'

    #Read the grid size, which is is equal in all directions, from the *.dx file
    data_dx = open('%s'%dx_file).read().splitlines()
    mesh_sizes_temp = data_dx[0].strip().split('  ')
    mesh_sizes = [x for x in mesh_sizes_temp if x != '']
    xm = int(mesh_sizes[0]); zm = xm
    ym = int(mesh_sizes[1])

    data = open('%s'%hav_file).read().splitlines()
    #Dictionary that will storage the information
    information = {}
    #Information about the first 18 lines
    for i in range(18):
        if i == 0:
            title = data[i]
        elif i > 0 and i < 18:
            rows = data[i].strip().split(' = ')
            keys = rows[0]
            values = float(rows[1].strip().split(',')[0])
            information[keys] = values

    #Header of first table
    count_header = 19
    #First row
    count_data = count_header + 1
    #Number of rows in table
    len_data = count_data+ym
    #Read every table based on the header
    #Number of rows of data blocks
    if MHD:
        Nblock = 6
    else:
        Nblock = 5

    while count_header < 19 + ym*Nblock:
        header = data[count_header].split()
        data_columns = pd.read_csv(hav_file, skiprows= count_data, delim_whitespace=True,engine='python', names=header, nrows=ym)

        pd.set_option('display.float_format', '{:.5g}'.format)
        for i in range(len(header)):
            keys = header[i]
            val = data_columns[header[i]]
            values = (val).astype(float)
            information[keys] = values
        count_header += 1 + ym
        count_data += ym +1

    return information

   
