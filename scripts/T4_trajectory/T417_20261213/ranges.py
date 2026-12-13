from pathlib import Path
import concurrent.futures as cf,subprocess,os,time,json
root=Path(os.getenv('T417_CACHE','cache'))
base='https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/208/S-BIAD2208/Files/'
def fetch(path,size,dest,workers=4):
 d=root/'chunks'/dest.name;d.mkdir(exist_ok=True,parents=True)
 def get(a):
    z=min(size,a+4000000);p=d/str(a)
    if p.exists() and p.stat().st_size==z-a:return p
    for j in range(4):
        r=subprocess.call(['curl','-fsSL','--max-time','120','--max-filesize',str(z-a),'-r',str(a)+'-'+str(z-1),base+path,'-o',str(p)])
        if r==0 and p.stat().st_size==z-a:
            print(dest.name,a,flush=True);return p
        time.sleep(2+j)
    raise RuntimeError(str(a))
 with cf.ThreadPoolExecutor(workers) as pool:parts=list(pool.map(get,range(0,size,4000000)))
 with open(str(dest)+'.tmp','wb') as w:
    for p in parts:w.write(p.read_bytes())
 assert Path(str(dest)+'.tmp').stat().st_size==size
 os.replace(str(dest)+'.tmp',dest)
if __name__=='__main__':fetch('IMC/IMC_data_aggregated_crc_atlas.csv',222211048,root/'imc.csv',5)
