"""Coarse plan of unassigned length. Uses reconstructed walls, no benchmark drawings."""
from common import *
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
sys.path.insert(0,'work/S1')
from theme import style,navy,plum,slate,ink,brick,grid
def compute():
    length=1.5
    ass=json.loads(Path('addition/assignments.json').read_text())
    rows=[];ends=[]
    for tag in 'EC':
        used={j for i,j in ass['UVigo_'+tag]['pairs']}
        pr=load(Path('inputs/UVigo')/(tag+'.ifc'))
        for j,o in enumerate(pr):
            if j in used:continue
            q=np.array(MultiPoint(o['verts'][:,:2]).minimum_rotated_rectangle.exterior.coords)[:4]
            v=np.roll(q,-1,axis=0)-q
            axis=v[np.argmax(np.linalg.norm(v,axis=1))]
            L=np.linalg.norm(axis);n=int(np.ceil(L/.01))
            ends.append((tag,q.mean(0)+((np.arange(n)+.5)/n-.5)[:,None]*axis,L/n))
    pos=np.vstack([s for t,s,w in ends]);lo=pos.min(0)
    size=np.floor((pos.max(0)-lo)/length).astype(int)+1
    for tag in 'EC':
        a=np.zeros(size[::-1])
        for t,s,w in ends:
            if tag==t:
                i,j=np.floor((s-lo)/length).astype(int).T
                np.add.at(a,(j,i),w)
        assert abs(a.sum()-next(float(z['unmatched_pred']) for z in csv.DictReader(open('addition/balance.csv')) if z['site']=='UVigo' and z['model']==tag))<1e-6
        for j,i in np.ndindex(a.shape):
            rows.append(dict(model=tag,r=j,c=i,metres=a[j,i]))
    dump('extension/uvigo_grid.csv',rows)
def plot(dest):
    style()
    rows=list(csv.DictReader(open('extension/uvigo_grid.csv')))
    n,m=[max(int(z[k]) for z in rows)+1 for k in ['r','c']]
    data={tag:np.array([float(z['metres']) for z in rows if z['model']==tag]).reshape(n,m) for tag in 'EC'}
    hi=max(a.max() for a in data.values())
    print(n,m,hi,[(k,a.sum(),(a>0).sum(),a.max()) for k,a in data.items()])
    cmap=LinearSegmentedColormap.from_list('length',['#fafafa','#c0d7e3','#5386a2','#173956'])
    fig,ax=plt.subplots(1,2,figsize=(6.75,4.63),gridspec_kw={'left':.018,'right':.982,'bottom':.225,'top':.884,'wspace':.07})
    for i,(tag,a) in enumerate(data.items()):
        x=ax[i]
        im=x.imshow(a,origin='lower',interpolation='nearest',norm=__import__("matplotlib").colors.PowerNorm(.5,vmin=0,vmax=np.ceil(hi)),cmap=cmap)
        x.set_xticks([]);x.set_yticks([])
        for sp in x.spines.values():sp.set_color('#99a5ad');sp.set_linewidth(.52)
        x.set_title(['(a)  Transitive','(b)  All-pairs'][i]+'   /   %.1f m'%a.sum(),loc='left',pad=5)
    cb=fig.colorbar(im,cax=fig.add_axes([.185,.106,.63,.028]),orientation='horizontal',ticks=[0,1,2,4,8,12,18])
    cb.ax.tick_params(direction='out',top=False,length=2,pad=2)
    cb.outline.set_linewidth(.5)
    cb.set_label('Unmatched predicted span (m per 1.5 m square)',labelpad=2)
    fig.savefig(dest,bbox_inches='tight',pad_inches=.025,metadata={'CreationDate':None})
if __name__=='__main__':
    if '--from-ifc' in sys.argv:compute()
    plot(sys.argv[1])
