"""Adapter for the group review. Curated pattern membership and controls are locked inputs."""
from pathlib import Path
import pandas as pd
import numpy as np
import scanpy as sc
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits
def read(p):
    return pd.read_table(p,keep_default_na=False)
def top(s,k):
    z=s[k.fine].T.groupby(k.middle.values).sum().T
    return z.idxmax(axis=1).where(z.max(axis=1)-np.partition(z.values,-2,axis=1)[:,-2]>1e-10,'No_middle')
def call(s,k):
    m=k[k.binary=='Malignant']
    h=k[(k.binary=='TME')&(k.middle!='Undefined')]
    assert np.isfinite(s.values).all() and (s.values>=0).all() and np.allclose(s.sum(axis=1),1)
    x=pd.DataFrame(index=s.index)
    x['M']=s[m.fine].sum(axis=1)
    x['H']=s[h.fine].sum(axis=1)
    x['U']=s[k[k.middle=='Undefined'].fine].sum(axis=1)
    x['side']=np.select([abs(x.M-x.H)<=1e-10,x.M>x.H],['Tie','M'],'H')
    x['atlas']=top(s,m).where(x.side=='M',top(s,h)).where(x.side!='Tie','No_middle')
    return x
def main():
    o=Path('work/locked');o.mkdir(exist_ok=False)
    graph=sc.read_h5ad('work/graph.h5ad')
    z=graph.obsm['X_harmony']
    x=graph.obs[['library','cluster']].copy()
    x.index.name='cell_id'
    assert x.index.is_unique
    np.savez(o/'latent.npz',ids=x.index.to_numpy(str),z=z)
    k=read('work/ref/classes.tsv')
    signals=[];scores=[]
    for l in x.library.unique():
        ids=x.index[x.library==l]
        def align(p):
            a=read(p).set_index('cell_id',verify_integrity=True)
            assert set(a.index)==set(ids)
            return a.loc[ids]
        scores.append(call(align(f'work/annotation/atlas/{l}.scores.tsv.gz'),k))
        cols=['c'+str(i) for i in range(1,23)]
        signals.append(pd.concat([align(f'work/libs/{l}/{ref}.tsv')[cols] for ref in ('MY','EC')],axis=1))
    x=x.join(pd.concat(scores))
    patterns=read('work/patterns.tsv').set_index('cell_id',verify_integrity=True)
    assert set(patterns.index)==set(x.index)
    assert (x.library.to_numpy()==patterns.library.loc[x.index].to_numpy()).all()
    x['pattern']=patterns.pattern
    e=read('inputs/events.tsv')
    e['key']=e.library+'.'+e.pattern+'.'+e.event.astype(int).astype(str)
    assert not e.key.duplicated().any() and e.event.abs().between(1,22).all()
    e[['key']].to_csv(o/'events.tsv',sep='\t',index=False)
    events={l:np.unique(t.event.abs().to_numpy(int)) for l,t in e.groupby('library')}
    for l,t in e.groupby('library'):
        assert set(t.pattern)<=set(x.pattern[x.library==l])
    # Old binary indicators are needed only for descriptive counts, never for distances.
    ok=x.library.isin(events)&((x.side=='M')|x.atlas.isin(['Astrocytes','OPCs']))
    x['eligible_review']=ok
    x['scope']=x.atlas
    x['group']='Tie'
    for side in ['H','M']:
        mask=(x.side==side).values
        a=sc.AnnData(z[mask]);a.obsm['Z']=a.X
        sc.pp.neighbors(a,n_neighbors=18,use_rep='Z',random_state=42)
        sc.tl.leiden(a,resolution=2,flavor='igraph',n_iterations=3,directed=False,random_state=42)
        x.loc[mask,'group']=[side+str(int(i)+1).zfill(2) for i in a.obs.leiden]
    x.to_csv(o/'cells.tsv.gz',sep='\t')
    keep=(x.side!='Tie').values
    ids=x.index[keep].to_numpy(str)
    v=np.ascontiguousarray(z[keep])
    with threadpool_limits(limits=1,user_api='blas'):
        d,i=NearestNeighbors(n_neighbors=64,algorithm='brute',n_jobs=1).fit(v).kneighbors(v)
    np.savez(o/'cache.npz',ids=ids,d=d.astype('f'),i=i.astype('i'))
    ctrl=read('inputs/controls.tsv.gz')
    D=ctrl[[r+str(j) for r in ('MY','EC') for j in range(1,23)]].to_numpy(float)
    X=pd.concat(signals).loc[ids].to_numpy(float)
    assert set(ctrl.kind)=={'AS','OPC'} and np.isfinite(D).all() and np.isfinite(X).all()
    np.savez(o/'data.npz',ids=ids,X=X,D=D,**events,**{j:ctrl[j].to_numpy(str) for j in ('kind','sam','don')})
if __name__=='__main__':
    main()
