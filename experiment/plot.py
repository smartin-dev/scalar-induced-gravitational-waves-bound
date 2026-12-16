"""Generate the grouped diagnostic plot from the processed LVK data."""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9.2, 'font.family':'DejaVu Sans','pdf.fonttype':42,
                     'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.labelcolor':'#152b3c','xtick.color':'#344456',
                     'ytick.color':'#344456','axes.edgecolor':'#597384',
                     'axes.linewidth':.65, 'lines.linewidth':1.7})
f,n,m,w,c,v,h=np.loadtxt('grouped.csv',delimiter=',',skiprows=1).T
x=f+n/64
fig,(ax,bx)=plt.subplots(2,1,figsize=(7.1,2.95),gridspec_kw={'height_ratios':[3.7,1]},sharex=True)
fig.subplots_adjust(left=.1,bottom=.18,right=.985,top=.96,hspace=.13)
ax.set_xlim(19.9,46.6)
ax.axhline(0,c='#506375',lw=.8)
ax.errorbar(x,c*1e9,yerr=np.sqrt(v)*1e9,fmt='o',ms=4,c='#006b63',ecolor='#4c9090',capsize=2,elinewidth=1.1)
ax.set_ylabel('Contribution to $Y$   ($10^{-9}$)')
ax.grid(axis='y',color='#dee6e6',lw=.45)
ax.tick_params(axis='x',length=0)
ax.spines['bottom'].set_visible(False)
bx.bar(x,100*m/n,width=n/34,color='#90b7bf')
bx.bar(x,100*(1-m/n),bottom=100*m/n,width=n/34,color='#ba5326')
bx.set_ylim(0,104)
bx.set_xticks(np.arange(20,47,2))
bx.set_yticks([0,100])
bx.set_ylabel('%')
bx.set_xlabel('Frequency (Hz)')
fig.savefig('diagnostic.pdf',bbox_inches='tight',pad_inches=.05,metadata={'Title': 'Hanford–Livingston O4a weighted contributions', 'Author': 'Sergio Martín', 'Subject': 'Project author and coordinator: Sergio Martín. Research, mathematical development, code and writing generated with OpenAI ChatGPT. Open for scientific review. v0.1.0', 'Creator': 'Sergio Martín, project coordinator, with OpenAI ChatGPT', 'Keywords': 'scalar-induced gravitational waves, v0.1.0', 'CreationDate': None, 'ModDate': None})
