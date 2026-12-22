from prepare import *
from scipy.sparse.linalg import LinearOperator,eigsh
import os,sys
n,k,seed=map(int,sys.argv[1:4]);tmp=Path(os.environ['TMPDIR'])
b=Path("work")
a=rd("inputs/labels.tsv")
assert len(a)==n and a.cell_id.is_unique and np.array_equal(a.source_row,np.arange(n))
g=rd("inputs/genes.tsv")
u=rd("work/query_genes.tsv")
h=g[(g.symbol!="")&~g.symbol.duplicated(False)&(g.detected>=10)&~g.symbol.str.startswith(("MT-","RPS","RPL"))].copy()
h["idx"]=h.index
v=h.groupby(pd.cut(h["mean"],20),observed=True).dispersion
h["scaled"]=((h.dispersion-v.transform("mean"))/v.transform("std")).fillna(0)
h=h.sort_values(["scaled","gene_id"],ascending=[False,True]).head(k)
h.to_csv(b/"ranking.tsv",sep="\t",index=False)
paths=sorted(Path("work/libs").glob("*/cells.tsv"))
q=pd.concat([rd(p,usecols=["cell_id","library"]) for p in paths],ignore_index=True)
assert q.cell_id.is_unique and len(q)>0 and len(paths)>0
q.to_csv(b/"query.tsv.gz",sep="\t",index=False)
q[["library"]].to_csv(tmp/"query.tsv",index=False)
a[["cell_id","donor","fine"]].to_csv(tmp/"train.tsv",sep="\t",index=False)
f=openatlas()
assert np.array_equal(f['gene_id'].asstr()[:],g.gene_id) and len(f['ptr'])==n+1
idx=rd(b/'ranking.tsv').idx.values[:k] if k else np.arange(len(f['gene_id']))
assert len(idx)==k or not k
def log(x):
 x=x[:,idx].astype('f').tocsr()
 x.data=np.log1p(x.data)
 return x
A=sp.vstack([log(x) for x in blocks(f,a.source_row.values)],format='csr')
mu=np.bincount(A.indices,weights=A.data,minlength=A.shape[1])/n
sd=np.sqrt(((np.bincount(A.indices,weights=A.data**2,minlength=A.shape[1])-mu**2*n)/(n-1)).clip(0))
ok=sd>0;off=mu[ok]/sd[ok];F=len(off)
def scale(x):
 z=x[:,ok].tocsr();j=z.indices
 z.data=np.minimum(z.data/sd[ok][j],10+off[j])
 return z
A=scale(A)
print('fit',A.shape,A.nnz,flush=True)
def op(v):
 z=A@v-off@v
 return A.T@z-off*z.sum()
e,w=eigsh(LinearOperator((F,F),matvec=op,dtype=float),k=30,ncv=85,which='LA',v0=np.random.default_rng(42).normal(size=F),tol=1e-6)
w=w[:,::-1].copy()
ref=A@w-off@w
assert np.isfinite(ref).all() and np.allclose(ref.T@ref,np.diag(e[::-1]),rtol=1e-4,atol=.005)
ref.tofile(tmp/'ref.bin')
del A
np.savetxt(tmp/'w.tsv',w,delimiter='\t')
with open(tmp/'query.bin','wb') as stream:
 ix=pd.Index(u.gene_id).get_indexer(h.gene_id)
 assert min(ix)>=0, "Missing selected genes"
 for p in paths:
  assert rd(p.parent/"genes.tsv").gene_id.equals(u.gene_id)
  x=sp.load_npz(p.parent/"expression.npz")
  assert x.shape==(len(rd(p)),len(u))
  t=x@sp.csr_matrix((np.ones(sum(ix>=0),dtype="f"),(ix[ix>=0],np.flatnonzero(ix>=0))),shape=(len(u),k))
  (scale(t)@w-off@w).tofile(stream)
print("EMBEDDED",len(q))
