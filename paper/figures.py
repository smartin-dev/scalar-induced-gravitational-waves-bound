"""Plotting only. Uses NumPy, SciPy, Matplotlib. Work in the script directory."""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

from pathlib import Path
import csv
from fractions import Fraction
import numpy as np
from scipy.special import roots_legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import FormatStrFormatter
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({'font.size':9.2, 'font.family':'DejaVu Sans', 'pdf.fonttype':42,
                     'mathtext.fontset':'stix', 'axes.labelsize':11,
                     'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.labelcolor':'#152b3c','xtick.color':'#344456',
                     'ytick.color':'#344456','axes.edgecolor':'#597384',
                     'axes.linewidth':.65, 'lines.linewidth':1.7})
teal='#007066'
rust='#b6421e'
navy='#163653'
out=Path('figures')
out.mkdir(exist_ok=True)
a,h,d=.4060645567143909657,.23063777383241465,.39614358939670069
c=(a*d-h*h)/(a+d-2*h)
w=(d-h)/(a+d-2*h)
u,weights=roots_legendre(176)
u=(u+1)/2
weights=weights/2


def kernel(p,q):
    # Integrate each side of the resonance with |1-x|=width*s^3.
    b=(p/q+q/p)/2
    lo=3/(2*p*q)-b
    hi=np.minimum(8/(p*q)-b,2*b+3)
    result=0
    for side,width in [(-1,1-lo),(1,hi-1)]:
        width=np.maximum(width,0.)
        for t,v in zip(u,weights):
            delta=width*t**3
            x=1+side*delta
            g=(9-(x-2*b)**2)/(6*(x+b))
            h0=2+x*np.log(np.maximum(delta,1.e-100)/(1+x))
            result += v*3*width*t*t*(x*g/2)**2*(h0*h0+(np.pi*x)**2*(side<0))
    return result


def headings(ax,s):
    ax.set_title(s,loc='left',fontsize=10,color=navy,pad=8,fontweight='semibold')


def heat():
    n=355
    z=np.linspace(1.,2.,n)
    p,q=np.meshgrid(z,z)
    k=kernel(p,q)
    assert np.allclose([k[0,0],k[0,-1],k[-1,-1]],[a,h,d],atol=1.e-8,rtol=0)
    # Use the high-precision corner estimates after checking the plot quadrature.
    k[0,0], k[0,-1], k[-1,0], k[-1,-1] = a,h,h,d
    b=a*(2-p)*(2-q)+h*((p-1)*(2-q)+(2-p)*(q-1))+d*(p-1)*(q-1)
    fig,ax=plt.subplots(1,2,figsize=(6.76,3.38))
    fig.subplots_adjust(left=.077,right=.99,top=.88,bottom=.15,wspace=.25)
    for i,arr in enumerate((k,k-b)):
        a0=ax[i]
        headings(a0,[r'(a)  Pair response  $K$',r'(b)  Interpolation gap  $K-B$'][i])
        cm=LinearSegmentedColormap.from_list('ink',['#f5f3d9','#81c9bb','#0a7e84','#112948'])
        im=a0.imshow(arr,origin='lower',extent=(1,2,1,2),aspect='equal',cmap=cm,
                     vmin=[.22,0][i],vmax=[.5,.15][i],interpolation='bilinear')
        cb=fig.colorbar(im,ax=a0,shrink=.87,aspect=24,pad=.035,ticks=[[.25,.30,.35,.40,.45,.50],[0,.03,.06,.09,.12,.15]][i])
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=8,length=2)
        a0.set_xticks(np.arange(1.,2.01,.25)); a0.set_yticks(np.arange(1.,2.01,.25))
        a0.tick_params(labelsize=8.1,length=2)
        a0.set_xlabel(r'$p$  (in units of $P$)',labelpad=2)
        a0.set_ylabel(r'$q$',rotation=0,labelpad=9)
    with open('boxes.csv',encoding='ascii') as f:
        for row in csv.DictReader(f):
            l,r,m,n=[float(Fraction(row[t])) for t in ['p_low','p_high','q_low','q_high']]
            for x,y,dx,dy in set([(l,m,r-l,n-m),(m,l,n-m,r-l)]):
                ax[1].add_patch(Rectangle((x,y),dx,dy,facecolor='none',edgecolor='white',linewidth=.46,alpha=.72))
    for p0 in (1,2):
        for q0 in (1,2):
            ax[1].plot(p0,q0,'o',color=rust,ms=3.5,clip_on=False)
    fig.savefig(out/'kernel.pdf',bbox_inches='tight',pad_inches=.05,metadata={'Title': 'Integrated response and interpolation gap', 'Author': 'Sergio Martín', 'Subject': 'Project author and coordinator: Sergio Martín. Research, mathematical development, code and writing generated with OpenAI ChatGPT. Open for scientific review. v0.1.0', 'Creator': 'Sergio Martín, project coordinator, with OpenAI ChatGPT', 'Keywords': 'scalar-induced gravitational waves, v0.1.0', 'CreationDate': None, 'ModDate': None})
    plt.close(fig)
    print('Sampled ranges of K and gap',k.min(),k.max(),(k-b).min(),(k-b).max())


def curves():
    fig,ax=plt.subplots(1,2,figsize=(6.76,2.85))
    fig.subplots_adjust(left=.085,right=.98,bottom=.2,top=.86,wspace=.30)
    for axis in ax:
        axis.grid(axis='y',color='#d5dee0',lw=.55)
        axis.set_axisbelow(True)
        axis.tick_params(labelsize=8.4)
        axis.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    headings(ax[0],'(a)  One scalar line')
    headings(ax[1],'(b)  Two endpoint lines')
    t=np.linspace(1,2,901)
    ax[0].plot(t,kernel(t,t),c=navy)
    ax[0].plot(2,d,'o',color=rust,ms=4.3,clip_on=False)
    ax[0].set(xlim=(1,2),ylim=(.385,.486),xticks=[1,1.25,1.5,1.75,2],
              xlabel=r'Line position $p$ (in units of $P$)',ylabel=r'Band energy $E/A^2$')
    ax[0].annotate(r'$d\simeq 0.39614$',xy=(2,d),xytext=(1.34,.392),color=rust,
                   arrowprops=dict(arrowstyle='-',color=rust,lw=.75))
    t=t-1
    ax[1].plot(t,a*t**2+2*h*t*(1-t)+d*(1-t)**2,color=teal)
    ax[1].axhline(d,ls='--',color=navy,lw=1)
    ax[1].plot(w,c,'o',color=rust,ms=4.3)
    ax[1].set(xlim=(0,1),ylim=(.30,.415),xticks=[0,.25,.5,.75,1],
              xlabel=r'Weight $w$ at the lower endpoint')
    ax[1].text(.5,.401,'Best single line',ha='center',color=navy,fontsize=8)
    ax[1].text(.5,.329,r'$C_*\simeq 0.31580$',ha='center',color=rust,fontsize=10.4)
    fig.savefig(out/'spectra.pdf',bbox_inches='tight',pad_inches=.05,metadata={'Title': 'Single-line and endpoint spectra', 'Author': 'Sergio Martín', 'Subject': 'Project author and coordinator: Sergio Martín. Research, mathematical development, code and writing generated with OpenAI ChatGPT. Open for scientific review. v0.1.0', 'Creator': 'Sergio Martín, project coordinator, with OpenAI ChatGPT', 'Keywords': 'scalar-induced gravitational waves, v0.1.0', 'CreationDate': None, 'ModDate': None})
    plt.close(fig)

if __name__=='__main__':
    heat()
    curves()
