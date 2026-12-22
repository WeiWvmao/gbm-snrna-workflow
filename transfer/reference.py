"""Index a local GBM-space CSR h5ad. No expression data are copied."""
from prepare import *
import sys
p=Path('inputs')
src=Path(sys.argv[1]).resolve()
with h5py.File(src,'r') as f:
 def col(k):
  g=f['obs/'+k]
  if isinstance(g,h5py.Dataset):return g.asstr()[:]
  idx=g['codes'][:]
  assert idx.min()>=0
  return g['categories'].asstr()[:][idx]
 a=pd.DataFrame(dict(donor=col('donor_id'),binary=col('cell_status'),middle=col('annotation_coarse'),fine=col('annotation_granular')))
 a['source_row']=np.arange(len(a));a['cell_id']='DJ'+a.source_row.astype(str)
 key=a[['fine','middle','binary']].drop_duplicates().sort_values('fine')
 assert key.fine.is_unique and set(key.binary)=={'Malignant','TME'}
 key['code']=['L%03d'%i for i in range(1,len(key)+1)]
 gene=f['var'][sys.argv[2]].asstr()[:]
 assert len(set(gene))==len(gene)
 assert tuple(f['X'].attrs['shape'])==(len(a),len(gene)) and len(f['X/indptr'])==len(a)+1
 with h5py.File(p/'allgenes.h5','x') as out:
  out['gene_id']=gene.astype('S')
  for k,v in [('counts','data'),('ptr','indptr'),('index','indices')]:
   out[k]=h5py.ExternalLink(str(src),'/X/'+v)
 a.to_csv(p/'labels.tsv',sep='\t',index=False)
 key.to_csv(p/'classes.tsv',sep='\t',index=False)
with openatlas() as f:
 v=np.zeros((3,len(gene)))
 for x in blocks(f,a.source_row.values):
  for i,y in enumerate([None,x.data,x.data**2]):v[i]+=np.bincount(x.indices,weights=y,minlength=len(gene))
 n=len(a);mu=v[1]/n
 var=(v[2]-n*mu**2)/(n-1)
 symbols=rd('work/query_genes.tsv').set_index('gene_id').symbol.reindex(gene).fillna('')
 pd.DataFrame(dict(gene_id=gene,symbol=symbols.values,detected=v[0],mean=np.log1p(mu),dispersion=np.log(var.clip(1e-12)/mu.clip(1e-12)))).to_csv(p/'genes.tsv',sep='\t',index=False)
