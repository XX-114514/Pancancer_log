from mixture import *
import time
base=Path('../T4_cache/t411_lung')
def record(p):
 f=p/'eval.json'
 if not f.exists():
    import json
    result=evaluate(p)
    f.write_text(json.dumps(result,default=float))
    print('evaluated',p.name,len(result),flush=True)
def analyze():
 import json
 data=[]
 for f in sorted(base.glob('*/eval.json')):
    gsm,patient,stage=f.parent.name.split('_')
    data.append(dict(patient=patient,stage=stage.split('-')[0],**json.loads(f.read_text())))
 d=pd.DataFrame(data)
 d.to_csv(base/'stages_PRIVATE.tsv',sep='\t',index=False)
 if 'LUAD' not in d.stage.values:return
 a=d.groupby(['patient','stage']).mean(numeric_only=True)
 a.groupby(level=1).median().assign(donors=a.groupby(level=1).size(),slides=d.groupby('stage').size(),spots=d.groupby('stage').n.sum()).to_csv(out/'stage_summary.tsv',sep='\t')
 lu=a.xs('LUAD',level=1)
 if len(lu)>=3:summarize(lu).to_csv(out/'luad.tsv',sep='\t',index=False)
 rows=[]
 for g,sub in [('precursor',['AAH','AIS']),('MIA',['MIA']),('AAH',['AAH']),('AIS',['AIS'])]:
    b=a.loc[a.index.get_level_values(1).isin(sub)].groupby(level=0).mean()
    diff=(lu-b).dropna(how='all')
    if len(diff)<3:continue
    for key in ['state_near','fit_near','SPP1_near','state_specific','state_delta','mean_state','mean_hyp','mean_SPP1','mean_NR','fraction','candidate']:
        v=diff[key].dropna()
        if len(v)<3:continue
        rows.append([g,key,len(v),(v>0).sum(),v.median(),wilcoxon(v).pvalue])
 if rows:
    f=pd.DataFrame(rows,columns='comparison readout n positive median_delta p'.split())
    f['q']=false_discovery_control(f.p)
    f.to_csv(out/'paired.tsv',sep='\t',index=False)
if __name__=='__main__':
 while True:
    todo=[p.parent for p in base.glob('*/ok') if not (p.parent/'eval.json').exists()]
    for p in todo:record(p)
    if todo:analyze()
    if len(list(base.glob('*/eval.json')))==56 or 'once' in sys.argv:break
    time.sleep(10)
