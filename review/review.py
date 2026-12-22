"""Replay the bidirectional group review with locked expression and CNA inputs."""
import numpy as np,pandas as pd,random,igraph as ig,hashlib,time,sys
from pathlib import Path
from sklearn.neighbors import NearestNeighbors
from scipy.spatial.distance import cdist
from scipy.sparse import triu
from threadpoolctl import threadpool_limits
if len(sys.argv)!=4 or sys.argv[1] not in ('quant','median'):
 raise SystemExit("python review/review.py quant INPUT OUTPUT")
base=Path(sys.argv[2]);o=Path(sys.argv[3]);o.mkdir(parents=True,exist_ok=False)
t=o/'tables';w=o/'work'
for d in (t,w,o/'manifests'):d.mkdir()
files=[base/f for f in ['cells.tsv.gz','latent.npz','cache.npz','events.tsv','data.npz']]
def sha():
 return [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]
orig=sha()
def save(df,name):df.to_csv(t/(name+'.tsv'),sep='\t',index=False)
x=pd.read_table(files[0],index_col='cell_id',keep_default_na=False)
p=np.load(files[1]);x=x.loc[p['ids']]
assert x.index.is_unique and x.side.isin(['H','M','Tie']).all()
a=pd.DataFrame(index=x.library.unique())
tie=x.side.eq('Tie').values;z=np.ascontiguousarray(p['z'][~tie]);y=x[~tie].copy()
q=np.load(files[2]);assert (q['ids']==y.index).all()
ci=q['i'];cd=q['d']
# Original archived inputs also carry historical single-nucleus calls.
# Only eligibility is needed. Missing descriptive hits are exported as NA.
ok=y.eligible_review.values if 'eligible_review' in y else y.C99.isin(['none','pair','single']).values
assert ok.dtype==bool
hit=y.hit.values if 'hit' in y else np.full(len(y),np.nan)
s=y.side.eq('M').values;start=s.copy();group=y.group.to_numpy(str)
lib=y.library.values
def nn(v,query):
 with threadpool_limits(limits=1,user_api='blas'):
  return NearestNeighbors(n_neighbors=18,algorithm='brute',n_jobs=1).fit(v).kneighbors(query)
def leiden(g,res):
 ig.set_random_number_generator(random.Random(42))
 return np.array(g.community_leiden(weights='weight' if res==2 else None,objective_function='modularity',resolution=res,n_iterations=3).membership)
def local(ix):
 n=len(ix)
 if n<=18:return np.zeros(n,int)
 v=z[ix]
 if n<1500:
  j=np.argpartition(cdist(v,v,'sqeuclidean'),17,axis=1)[:,:18]
 else:j=nn(v,v)[1]
 return leiden(ig.Graph(n=n,edges=np.column_stack([np.repeat(np.arange(n),18),j.ravel()])).simplify(),1)
# Recompute graphs within each side. Cache only accelerates neighbour search.
def rebuild():
 from scanpy.neighbors._connectivity import umap
 out=np.empty(len(s),'U10')
 for b,key in [(False,'H'),(True,'M')]:
  ix=np.flatnonzero(s==b);n=len(ix);inv=np.full(len(s),-1,int);inv[ix]=np.arange(n)
  cols=np.sort(np.where(s[ci[ix]]==b,np.arange(64,dtype=np.int16),64),axis=1)[:,:18]
  bad=cols[:,-1]==64;cols[bad]=0
  j=inv[ci[ix[:,None],cols]].astype('i');d=cd[ix[:,None],cols]
  if bad.any():d[bad],j[bad]=nn(z[ix],z[ix[bad]])
  assert (j>=0).all()
  A=umap(j,d,n_obs=n,n_neighbors=18)
  g=ig.Graph.Weighted_Adjacency(triu(A,1),mode='upper')
  cl=leiden(g,2)
  out[ix]=np.array([key+str(i+1).zfill(2) for i in range(cl.max()+1)])[cl]
  print(key,n,bad.sum(),cl.max()+1,time.ctime())
 return out

data=np.load(files[-1]);assert (data['ids']==y.index).all()
probs=np.arange(1,10)/10 if sys.argv[1]=='quant' else np.array([.5])
def quant(v):return np.quantile(v,probs,axis=0)
models={}
for l in a.index:
 if l not in data:continue
 events=data[l];dims=np.r_[events-1,events+21]
 X=np.ascontiguousarray(data['X'][:,dims])
 D=data['D'][:,dims]
 refs=[]
 for typ in ['AS','OPC']:
  u=data['kind']==typ;sam=data['sam'];don=data['don']
  refs.append(np.median([np.median([quant(D[u&(sam==i)]) for i in np.unique(sam[u&(don==h)])],axis=0) for h in np.unique(don[u])],axis=0))
 models[l]=(X,np.array(refs))
assert set(lib[ok]) <= set(models)
patterns=y.pattern.to_numpy(str)
ev=pd.read_table(files[-2]).iloc[:,0].str.split('.',expand=True)
accepted={l:sorted(u[1].unique()) for l,u in ev.groupby(0)}
def state():return np.packbits(s).tobytes()
seen={state():0};changes=np.zeros(len(s),int);hist=[];by=[];rec=[]
for r in range(1,31):
 if r>1:group=rebuild()
 nxt=s.copy();child=np.full(len(s),-1,int)


 for l in a.index:
  idx=np.flatnonzero((lib==l)&ok)
  if not len(idx):continue
  X,refs=models[l]
  gs=group[idx]
  pool=idx[s[idx]]
  pools={h:pool[patterns[pool]==h] for h in accepted[l]}
  cached={h:quant(X[b]) for h,b in pools.items() if len(b)}
  for g in np.unique(gs):
   ids=idx[gs==g];m=s[ids[0]];assert np.all(s[ids]==m)
   other=pool[group[pool]!=g]
   targets={}
   for h in cached:
    b=pools[h];keep=group[b]!=g
    if keep.any():targets[h]=(cached[h] if keep.all() else quant(X[b[keep]]),int(keep.sum()))
   names=list(targets)
   target=np.stack([targets[h][0] for h in names]) if names else None
   # Positive margin favours M. Leave the entire parent out, even for a child.
   def distances(i):
    v=quant(X[i]);dh=np.abs(refs-v).mean(axis=(1,2))
    if target is None:return np.nan,*dh,np.nan,'NA',0
    ds=np.abs(target-v).mean(axis=(1,2));j=ds.argmin();dm=ds[j]
    return dh.min()-dm,*dh,dm,names[j],targets[names[j]][1]
   def flip(v):return v < -1e-10 if m else v > 1e-10
   parent=distances(ids)[0]
   sub=local(ids) if flip(parent) else np.zeros(len(ids),int)
   child[ids]=sub
   for c in np.unique(sub):
    part=ids[sub==c];score,da,do,dm,best,num=distances(part);move=flip(parent) and flip(score)
    if move:nxt[part]=not m
    rec.append([r,g,l,len(ids),parent,c,len(part),hit[part].sum(),score,da,do,dm,sum(tar[1] for tar in targets.values()),best,num,len(targets),('MH' if m else 'HM') if move else 'keep'])
 diff=nxt!=s;changes+=diff
 def line(idx):return [int(v[idx].sum()) for v in (s,diff&~s,diff&s,nxt,nxt!=start,changes>1)]
 hist.append([r,len(set(group)),*line(slice(None))])
 for l in a.index:by.append([r,l,*line(lib==l)])
 np.savez_compressed(w/f'round{r:02}.npz',before=s,after=nxt,group=group,child=child)
 s=nxt
 names='M_before HM MH M_after changed_from_start switched_twice_or_more'.split()
 save(pd.DataFrame(hist,columns=['round','groups']+names),'rounds')
 save(pd.DataFrame(by,columns=['round','library']+names),'by_library_round')
 save(pd.DataFrame(rec,columns='round group library parent_n parent_margin child n k margin dAS dOPC dM trainN best bestN modes decision'.split()),'decisions')
 print(hist[-1],time.ctime())
 if not diff.any():reason='fixed';break
 if state() in seen:reason='cycle from '+str(seen[state()]);break
 seen[state()]=r;reason='cap'
assert np.array_equal(s[~ok],start[~ok]) and orig==sha()
with open(o/'manifests/original.sha256','w') as f:
 for h,path in zip(orig,files):print(h,path,file=f)
x['candidate']=x.side;x.loc[~tie,'candidate']=np.where(s,'M','H')
x['switches']=0;x.loc[~tie,'switches']=changes
x['tested']=False;x.loc[~tie,'tested']=ok
x.to_csv(w/'candidate.tsv.gz',sep='\t')
for name,keys in [('summary',['library','scope']),('orig_group',['group','library','scope']),('atlas',['atlas'])]:
 save(x.groupby(keys+['side','candidate','tested'],dropna=False).size().reset_index(name='n'),name)
(t/'stop.txt').write_text(reason)
print(reason,'PASS')
