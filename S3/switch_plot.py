"""Draw intervals of conditional contrasts with consistent axes."""
import csv,sys
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
sys.path.insert(0,'work/S1')
import theme
theme.style()
data=list(csv.DictReader(open('addition/switches.csv')))
fig,axes=plt.subplots(1,2,figsize=(6.45,2.42),sharex=True,sharey=True)
fig.subplots_adjust(left=.208,right=.93,bottom=.235,top=.81,wspace=.40)
for j,(ax,site,col) in enumerate(zip(axes,['CRAS','TUB1'],[theme.navy,theme.plum])):
    rows=[r for r in data if r['metric']=='error' and r['site']==site]
    ax.set_xlim(-11,53)
    ax.set_xticks([-10,0,10,20,30,40,50])
    ax.set_ylim(-.5,4.5)
    ax.set_yticks([4,3,2,1,0],['Plane offset','Tangent','Grouping','Opening test','Merged shape'])
    ax.set_title(['(a)  CRAS Lab','(b)  TUB1'][j],loc='left',size=10)
    ax.text(1.03,1.055,'Mean',transform=ax.transAxes,ha='left',fontsize=8.5,fontweight='bold')
    ax.axvline(0,c=theme.slate,lw=.8)
    ax.grid(axis='x')
    ax.tick_params(axis='y',length=0,pad=5)
    for y,r in zip(range(4,-1,-1),rows):
        lo,m,hi=[float(r[k]) for k in ('lo','avg','hi')]
        ax.plot([lo,hi],[y,y],lw=1.2,marker='|',ms=6,mew=1,color=col)
        ax.plot(m,y,marker=['o','s'][j],ms=5,mfc=col,mec='white',mew=.45)
        label=f'{m:+.2f}' if abs(m)>=.005 else '0.00' if m==0 else '<0.01'
        ax.text(1.026,y,label.replace('-','−'),transform=ax.get_yaxis_transform(),fontsize=8.55,va='center')
fig.text(.565,.04,'Change in absolute span error (percentage points)',size=9.3,ha='center')
target=Path(sys.argv[1])
fig.savefig(target,metadata={'CreationDate':None,'ModDate':None})

