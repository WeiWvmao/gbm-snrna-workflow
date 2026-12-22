from prepare import *
import sys,os
tmp=Path(os.environ['TMPDIR']);out=Path(sys.argv[1]);out.mkdir(exist_ok=True)
key=rd('inputs/classes.tsv')
q=rd("work/query.tsv.gz")
n=len(q)
def score(w,m):
 assert w.shape==(n,len(key)) and np.isfinite(w).all()
 z=pd.DataFrame(w,columns=key.fine)
 r=z.T.groupby(key.set_index('fine').middle).sum().T
 a=r[key.loc[key.binary=='Malignant','middle'].unique()]
 h=r[key.loc[(key.binary=='TME')&(key.middle!='Undefined'),'middle'].unique()]
 delta=(a.sum(axis=1)-h.sum(axis=1)).values
 pred=np.where(abs(delta)<=1e-10,'U',np.where(delta>0,'M','H'))
 mid=np.where(pred=='M',a.idxmax(axis=1),np.where(pred=='H',h.idxmax(axis=1),'U'))
 fine=np.full(n,'U',object)
 for k in set(mid)-{'U'}:
  i=mid==k;fine[i]=z.loc[i,key.fine[key.middle==k]].idxmax(axis=1)
 panel=pd.DataFrame(dict(id=list(q.cell_id),side=pred,middle=mid,fine=fine,margin=delta))
 assert panel.id.is_unique
 panel.to_csv(out/(m+'.tsv.gz'),sep='\t',index=False,float_format='%.6g')
 print(panel.side.value_counts())
score(np.fromfile(tmp/"anchor.bin").reshape(n,-1),"anchor")
