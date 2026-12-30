"""Preprint typography and series identity, with explicit hatches and vector type."""
from pathlib import Path
import matplotlib as mpl
import numpy as np

navy,plum,sage,ochre,slate,brick,ink,grid=('#1F4E79','#6A4C7A','#2F6B55','#B8860B','#5A6570','#A63A3A','#1A1A1A','#D0D4D9')
order=[1,2,3,4,5,8,10,11,12,13,14,15,16,17,21,22,23,24,18,19,20]
def filename(key):return 'F%02d.pdf'%(order.index(key)+1)
def style():
    mpl.rcParams.update({
        'font.family':'serif','font.serif':['Times New Roman','STIXGeneral','DejaVu Serif'],
        'mathtext.fontset':'stix','font.size':9.0,'axes.titlesize':9.5,'axes.titleweight':'bold',
        'axes.labelsize':9.1,'xtick.labelsize':8.45,'ytick.labelsize':8.45,'legend.fontsize':8.,
        'axes.linewidth':.75,'xtick.major.width':.65,'ytick.major.width':.65,
        'xtick.major.size':3.2,'ytick.major.size':3.2,'xtick.direction':'in','ytick.direction':'in',
        'xtick.top':True,'ytick.right':True,'axes.spines.top':True,'axes.spines.right':True,
        'axes.edgecolor':ink,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
        'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white',
        'legend.frameon':False,'legend.handlelength':1.8,'legend.handletextpad':.48,'legend.labelspacing':.34,
        'grid.color':grid,'grid.linewidth':.45,'grid.linestyle':'--','grid.alpha':.9,'axes.axisbelow':True,
        'axes.titlepad':5,'lines.linewidth':1.4,'hatch.linewidth':.57,'pdf.fonttype':42,'pdf.compression':8})
def retention(fig,axes,a):
    # Original series encodings, recomputed values, labels consistent with the paper.
    styles=[(a.rd,'RD-MCAQ',navy,'o-'),(a.methods[3],'Entropy-RD',plum,'D--'),
            (a.methods[2],'Curvature-RD',sage,'^-.'),(a.u,'Bisection',ochre,'s--'),
            (a.methods[0],'Random (5 seeds)',slate,'x:')]
    ks=[10,20,35,50]
    for ax,k,label,title in zip(axes,[a.mainf,a.planf],['Complex','Planar'],['Complex components','Planar surfaces']):
        for m,text,col,line in styles:
            ax.plot(ks,[a.point(m,r,k) for r in a.rates],line,color=col,lw=1.42,ms=4.25,label=text)
        ax.set_xticks(ks,[str(v)+'%' for v in ks])
        ax.set_xlabel('Retained point budget');ax.set_ylabel(label+' F1 at 20 mm (%)')
        ax.set_title(title+' (five-scene mean)');ax.grid(axis='both')
        ax.legend(loc='lower right',fontsize=7.8,handlelength=1.75)
