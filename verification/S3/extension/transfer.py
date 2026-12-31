"""CPU inference with official pretrained RoomFormer weights. No reference geometry."""
from common import *
from patch import prism,stamp
from candidates import fingerprint
from shapely.geometry import Polygon
import argparse,subprocess,types,torch,torchvision,os,gc
base=Path('external/RoomFormer').resolve()
revision='e88a7e3a81e384e15ea5bdc02d893267a2b6cac1'
def cpu():
    assert subprocess.check_output(['git','-C',str(base),'rev-parse','HEAD'],text=True).strip()==revision
    subprocess.run(['git','-C',str(base),'diff','--exit-code','HEAD'],check=True)
    sys.path.insert(0,str(base))
    sys.modules['MultiScaleDeformableAttention']=types.ModuleType('MultiScaleDeformableAttention')
    # Training rasterization losses are not used at inference.
    skip=types.ModuleType('models.losses')
    skip.custom_L1_loss=skip.MaskRasterizationLoss=None
    sys.modules['models.losses']=skip
    import models
    from models.ops.functions.ms_deform_attn_func import MSDeformAttnFunction,ms_deform_attn_core_pytorch
    def apply(v,shape,idx,loc,w,step):
        assert torch.equal(idx,torch.cat([shape.new_zeros(1),shape.prod(1).cumsum(0)[:-1]]))
        return ms_deform_attn_core_pytorch(v,shape,loc,w)
    MSDeformAttnFunction.apply=staticmethod(apply)
    rf=torchvision.models.resnet50
    def local(*a,**kw):
        kw.pop('pretrained',None)
        return rf(*a,weights=None,**kw)
    torchvision.models.resnet50=local
    torch.manual_seed(42);torch.set_num_threads(1)
    args=argparse.Namespace(device='cpu',backbone='resnet50',lr_backbone=0,dilation=False,position_embedding='sine',position_embedding_scale=2*np.pi,num_feature_levels=4,enc_layers=6,dec_layers=6,dim_feedforward=1024,hidden_dim=256,dropout=.1,nheads=8,num_queries=800,num_polys=20,dec_n_points=4,enc_n_points=4,query_pos_type='sine',with_poly_refine=True,masked_attn=False,semantic_classes=-1,aux_loss=False)
    return models.build_model(args,train=False).eval()
def density(x,kind):
    low=x.min(0);high=x.max(0);span=high-low
    if kind=='stru3d':
        origin=low-.1*span;scale=(high+.1*span)-origin
    else:
        width=span.max();origin=(high+low)/2-width/2-.05*width;scale=np.full(2,width+.1*width)
    ij=np.clip(np.rint((x-origin)/scale*256),0,255).astype(np.int32)
    hist=np.bincount(ij[:,1]*256+ij[:,0],minlength=256*256).reshape(256,256).astype('f4')
    return (hist/hist.max()*255).astype('u1'),origin,scale
@torch.inference_mode()
def predict(net,kind,site,tag):
    src=Path('inputs')/site/'vox.npy'
    x=np.load(src).astype(float)
    low,high=np.percentile(x[:,2],[1,99])
    n=max(1,round((high-low)/3))
    bounds=np.linspace(low,high,n+1)
    walls=[];bands=[]
    for bi,(lo,hi) in enumerate(zip(bounds,bounds[1:])):
        pts=x[(x[:,2]>=lo)&(x[:,2]<hi),:2]
        edges=set();rooms=zero=dups=invalid=0
        if len(pts):
            img,origin,scale=density(pts,kind)
            out=net([(1/255)*torch.as_tensor(img[None])])
            prob=out['pred_logits'][0].sigmoid()
            corners=out['pred_coords'][0]
            assert torch.isfinite(prob).all() and torch.isfinite(corners).all()
            for confidence,xy in zip(prob,corners):
                poly=np.rint(xy[confidence>.5].numpy()*255).astype(int)
                if len(poly)<4 or Polygon(poly).area<100:continue
                rooms+=1
                invalid+=int(not Polygon(poly).is_valid)
                for p,q in zip(poly,np.roll(poly,-1,axis=0)):
                    if np.array_equal(p,q):zero+=1;continue
                    key=tuple(sorted([tuple(p),tuple(q)]))
                    if key in edges:dups+=1;continue
                    edges.add(key)
                    a,b=origin+np.array([p,q])/256*scale
                    walls.append(prism(a,b,.12,lo,hi,f'{tag}_{bi}_{len(edges)}'))
        bands.append(dict(points=len(pts),pixels_sha=hashlib.sha256(img.tobytes()).hexdigest() if len(pts) else None,rooms=rooms,invalid=invalid,zero=zero,duplicates=dups,walls=len(edges)))
    record=dict(site=site,model=tag,vox_sha=shafile(src),bands=bands,n=len(walls),issues=None,reload=None)
    if walls:
        dest=Path('work')/site/(tag+'.ifc')
        r=export_building_ifc4(walls,site+'_'+tag,dest)
        record['issues']=r['schema_validation_issues']
        new=load(dest)
        assert len(new)==len(walls) and not record['issues']
        record['reload']=fingerprint(new)
    print(stamp(),site,tag,len(walls),[b['rooms'] for b in bands],flush=True)
    return record
if __name__=='__main__':
    net=cpu()
    print(stamp(),'model built',flush=True)
    for kind,tag in [('stru3d','RS'),('scenecad','RC')]:
        path=Path('external/checkpoints')/('roomformer_'+kind+'.pth')
        with torch.serialization.safe_globals([argparse.Namespace]):
            state=torch.load(path,map_location='cpu',weights_only=True)
        print(kind,net.load_state_dict(state['model'],strict=True),flush=True)
        meta=dict(model=tag,training=kind,checkpoint_sha=shafile(path),code=revision,torch=str(torch.__version__),vision=str(torchvision.__version__),state_tensors=len(state['model']),outputs=[])
        del state;gc.collect()
        for site in ['TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']:
            meta['outputs'].append(predict(net,kind,site,tag))
        Path('extension/'+tag+'.json').write_text(json.dumps(meta,indent=2))

