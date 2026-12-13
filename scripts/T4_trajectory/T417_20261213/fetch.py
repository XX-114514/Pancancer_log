from pathlib import Path
import json,subprocess,concurrent.futures
base='https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/208/S-BIAD2208/Files/'
files=[i for i in json.load(open('xenium.json')) if i['path'].endswith(('cell_feature_matrix.h5','cells.csv.gz','_coordinates.csv'))]
files += [i for i in json.load(open('xenium.json')) if i['path'].endswith('xenium_explorer_annotations.csv')]
assert len(files)==44
def get(i):
 path=i['path'];assert path.startswith('xenium/') and '..' not in path
 f=Path(path);f.parent.mkdir(exist_ok=True,parents=True)
 if f.exists() and f.stat().st_size==i['size']:return
 part=Path(str(f)+'.part')
 rc=subprocess.call(['curl','-fsSL','--connect-timeout','15','--max-time','300','--retry','3','-o',str(part),base+path])
 if rc or part.stat().st_size!=i['size']:print('fail',path,flush=True);return
 part.replace(f);print('ok',path,flush=True)
with concurrent.futures.ThreadPoolExecutor(5) as ex:list(ex.map(get,sorted(files,key=lambda x:x['size'])))
assert all(Path(i['path']).stat().st_size==i['size'] for i in files)
