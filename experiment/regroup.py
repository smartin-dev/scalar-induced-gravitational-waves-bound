

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

from masked import read_bins
import numpy as np
from pathlib import Path
import csv
import argparse
if not __debug__: raise RuntimeError("Run without -O")
ap=argparse.ArgumentParser()
ap.add_argument("--extract")
f,c,s,m=read_bins(ap.parse_args().extract)
w=m/(32*f)
with open('grouped.csv','w') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['start_Hz','bins','kept','weight','contribution','variance','neighbour_cov_factor'])
    stdev=w*s
    nextdev=np.append(stdev[1:],0)
    for start in range(20,47):
        ix=(f>=start)&(f<start+1)
        writer.writerow([start,int(ix.sum()),int(m[ix].sum()),w[ix].sum(),w[ix]@c[ix],stdev[ix]@stdev[ix],2*stdev[ix]@nextdev[ix]])
miss=np.flatnonzero(m==0)
pairs=np.split(miss,np.flatnonzero(np.diff(miss)>1)+1)
print([(int(z[0]),int(z[-1])) for z in pairs])
with open('excluded.csv','w') as o:
    o.write('first_zero_based_index,last_zero_based_index\n')
    for z in pairs: o.write(f'{int(z[0])},{int(z[-1])}\n')
