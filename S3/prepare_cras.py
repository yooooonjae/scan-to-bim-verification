"""Prepare the full CRAS wall test from the provider files, with the fixed alignment."""
from common import *
from spatial_ai.phase38_cras_lab_external_eval import _stream_asc_zip_via_c_voxelizer
from spatial_ai.phase24_bim_object_merger import merge_shared_walls as current,unify_storey_slabs
from merger_557f029 import merge_shared_walls as earlier
from candidates import run,fingerprint
from copy import deepcopy
import pickle,shutil,zipfile,datetime
src=Path(sys.argv[1]).resolve()
dst=Path('inputs/CRAS')
dst.mkdir(parents=True,exist_ok=False)
def md5(path):
    with path.open('rb') as fp:return hashlib.file_digest(fp,'md5').hexdigest()
z=src/'craslabannotated.zip'
assert md5(z)=='e5ecedab8f2a1d1f91861a3aec028a72'
assert shafile(src/'craslabbim.ifc')=='a83e573037b0c4cbba30f1167ed96cda52eb51859091d2c7d47cec7a59e1a36b'
shutil.copyfile(src/'craslabbim.ifc',dst/'ref.ifc')
shutil.copyfile(Path(__file__).parent/'cras_icp.txt',dst/'cras_icp.txt')
print(datetime.datetime.now(datetime.timezone.utc),'source checks passed',flush=True)
with zipfile.ZipFile(z) as zz:assert 'CRASLAB_annotated.asc' in zz.namelist()
xyz,n=_stream_asc_zip_via_c_voxelizer(z,'CRASLAB_annotated.asc',.025,dst/'vox.npy')
assert n==584701977 and len(xyz)==3372215
np.save(dst/'vox.npy',xyz.astype('f4'))
assert shafile(dst/'vox.npy')=='0d291dc73eb8f5029703bcd634273b4e5a20f20745cc577f6d958c80b805a502'
print(datetime.datetime.now(datetime.timezone.utc),'25 mm cache matches',flush=True)
run('CRAS')
raw=pickle.loads(Path('work/CRAS.pkl').read_bytes())
known=json.loads((Path(__file__).parent/'CRAS_scores.json').read_text())['checks']
for k,merge in [('E',earlier),('C',current)]:
    assert fingerprint(raw)==known[k]['candidate']
    g=merge(deepcopy(raw))[0]
    g=unify_storey_slabs(g,z_tol_m=.22,wall_bridge_m=.14)[0]
    path=dst/(k+'.ifc')
    assert not export_building_ifc4(g,'CRAS_'+k,path)['schema_validation_issues']
    assert fingerprint(load(path))==known[k]['wall_mesh']
    print('Verified endpoint',k,flush=True)
