from ranges import root,base
import json,subprocess,sys
files=json.load(open('xenium.json'))
def save(i):
 path=i['path'];dest=root/path;dest.parent.mkdir(exist_ok=True,parents=True)
 if dest.exists() and dest.stat().st_size==i['size']:return True
 for url in [base+path,'https://www.ebi.ac.uk/biostudies/files/S-BIAD2208/'+path]:
    temp=str(dest)+'.retry'
    r=subprocess.call(['curl','--max-time','500','--retry','3','--retry-all-errors','-fsSL',url,'-o',temp])
    if not r and __import__('os').stat(temp).st_size==i['size']:
        __import__('os').replace(temp,dest);print('done',path,flush=True);return True
 return False
def one(region):
 L=[i for i in files if '/'+region+'/' in i['path']]
 h=next(i for i in L if i['path'].endswith('cell_feature_matrix.h5'))
 if not save(h):
    for j in L:
        if '/cell_feature_matrix/' in j['path']:assert save(j)
if __name__=='__main__':
 import concurrent.futures as cf
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(one,sys.argv[1:]))
