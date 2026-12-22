from pathlib import Path
import pandas as pd,numpy as np,h5py,scipy.sparse as sp,hashlib
b=Path('work')
def rd(p,**kw):return pd.read_table(p,keep_default_na=False,**kw)
def save(x,n):x.to_csv(b/n,index=False,sep='\t')
def openatlas():return h5py.File('inputs/allgenes.h5','r')
def blocks(f,rows):
 ptr=f['ptr'][:];G=len(f['gene_id'])
 assert np.all(np.diff(rows)>0)
 for l in range(0,len(ptr)-1,10000):
  r=min(l+10000,len(ptr)-1);ii=rows[(rows>=l)&(rows<r)]-l
  if not len(ii):continue
  sl=slice(ptr[l],ptr[r])
  x=sp.csr_matrix((f['counts'][sl].astype('f'),f['index'][sl].astype('i'),ptr[l:r+1]-ptr[l]),shape=(r-l,G))[ii]
  x.sum_duplicates();x.sort_indices()
  u=x.sum(1).A1;assert u.min()>0
  x.data*=np.repeat(1e4/u,np.diff(x.indptr))
  yield x
