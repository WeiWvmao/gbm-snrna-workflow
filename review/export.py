import pandas as pd,numpy as np
from pathlib import Path
o=Path('work')
def rd(f):
    return pd.read_table(o/f,keep_default_na=False).set_index('cell_id',verify_integrity=True)
q,m=[rd(k+'/work/candidate.tsv.gz') for k in ('quant','median')]
x=rd('cells.tsv').loc[q.index].copy()
assert set(m.index)==set(q.index) and q.library.equals(x.library)
x['barcode']=x.index.str.split('|',n=1,regex=False).str[-1]
x=x.join(q[['side','atlas','M','H','U','pattern','tested','candidate','switches']])
x['median_side']=m.candidate
x['changed']=x.side!=x.candidate
x['identity']=x.candidate.map({'M':'Malignant','H':'Host','Tie':'Unresolved'})
x['hd_class']=np.select([x.candidate=='M',x.candidate=='Tie',x.changed],['Malignant','Unresolved','Host_untyped'],default=x.atlas)
x['review']=np.select([x.side=='Tie',x.candidate!=x.median_side,x.changed,x.switches>0,~x.tested],['Tie','Model_disagreement','Changed','Reverted','Not_tested'],default='Stable')
x['subtype']=x.atlas.where(~x.changed&(x.side!='Tie'),'Unassigned')
assert not x.identity.isna().any()
x.to_csv(o/'hd57.tsv.gz',sep='\t',float_format='%.8g')
x.groupby(['library','hd_class','review']).size().reset_index(name='n').to_csv(o/'counts.tsv',index=False,sep='\t')
print(pd.crosstab(x.identity,x.review),x.hd_class.value_counts(),flush=True)
