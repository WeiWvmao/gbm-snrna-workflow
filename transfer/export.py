import pandas as pd,numpy as np
from pathlib import Path
d=Path('work')
def rd(p):return pd.read_table(p,keep_default_na=False)
x=rd('work/anchor.tsv.gz').rename(columns={'id':'cell_id','middle':'gbmspace_coarse','fine':'cell_subtype'})
cols='cell_id library barcode donor region umi genes mt_pct doublet_score ambient native native_genes cluster'.split()
q=rd('work/cells.tsv')
q['barcode']=q.cell_id.str.split('|',regex=False,n=1).str[1]
x=x.merge(q[cols+['umap_1','umap_2']],on='cell_id',validate='1:1')
assert len(x)==len(q)==len(rd('work/anchor.tsv.gz')) and x.cell_id.is_unique and (x.cell_id==x.library+'|'+x.barcode).all()
x['sample']=x.library
x['identity']=x.side.map(dict(M='Malignant',H='Host',U='Unresolved'))
x['hd_class']=x.identity.where(x.side!='H',x.gbmspace_coarse)
x['cell_type']=x.hd_class.replace({'Neurons (Exc)':'Neurons','Neurons (Inh)':'Neurons','Lymphocytes':'Lymphoid and dendritic'})
x['subtype']=x.gbmspace_coarse.replace({'U':'Unassigned'})
x['use_for_hd']=x.side!='U'
assert x.identity.notna().all()
x=x[['cell_id','sample','barcode','donor','region','identity','hd_class','cell_type','gbmspace_coarse','cell_subtype','margin','use_for_hd','library','subtype','side']+cols[5:]+['umap_1','umap_2']]
x.to_csv(d/'metadata.tsv.gz',sep='\t',index=False)
pd.crosstab(x.library,x.hd_class).to_csv(d/'counts.tsv',sep='\t')
print(x.hd_class.value_counts())
