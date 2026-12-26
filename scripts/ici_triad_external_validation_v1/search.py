import urllib.request,urllib.parse,json,time
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
q='(pembrolizumab OR nivolumab OR anti-PD-1) AND (single-cell OR scRNA-seq) AND (neoadjuvant OR paired) AND gse[ETYP]'
def get(action,**kw):
    time.sleep(.5)
    return json.load(urllib.request.urlopen(base+action+'.fcgi?'+urllib.parse.urlencode(dict(db='gds',retmode='json',**kw)),timeout=30))
ids=get('esearch',term=q,retmax=200)['esearchresult']['idlist']
print('accession\ttitle\tsamples')
for j in range(0,len(ids),10):
    batch=ids[j:j+10]
    result=get('esummary',id=','.join(batch))['result']
    for uid in batch:
        x=result[uid]
        print(x['accession'],x['title'],x['n_samples'],sep='\t')
