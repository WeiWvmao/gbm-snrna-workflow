exec(open('supplement/base.py').read())
cache=np.load(d/'cache.npz');kn=cache['kn'];m=cache['m']
df=pd.read_table(d/'anchor.tsv.gz',keep_default_na=False).set_index('id',verify_integrity=True).loc[ids]
df.index.name='cell_id';df['library']=lib;df['mode']=m
assert df.side.isin(['M','H','U']).all()
side=df.side.values.copy()
modes=[np.flatnonzero((m==k)&(side=='M')) for k in np.unique(m)]
pool=[(b,Q(X[b])) for b in modes if len(b)]
print(len(pool),df.side.value_counts())
seen={side.tobytes():0};sw=np.zeros(len(z),int);hist=[]
for r in range(1,31):
 parents=sum([group(np.flatnonzero(side==s),z,2,True) for s in ['H','M']],[])
 nxt=side.copy();pc=np.full(len(z),-1);child=pc.copy();log=[]
 for j,o in enumerate(parents):
  pc[o]=j;T=[]
  for b,q in pool:
   u=b[pc[b]!=j]
   if len(u):T.append(q if len(u)==len(b) else Q(X[u]))
  if not T:continue
  T=np.stack(T);M=side[o[0]]=='M'
  for l in np.unique(lib[o]):
   I=o[lib[o]==l]
   def move(i,k):
    qs=Q(X[i]);dh=np.abs(refs-qs).mean(1).mean(1).min();dm=np.abs(T-qs).mean((1,2)).min()
    ok=(dh-dm)*(-1 if M else 1)>1e-10
    log.append([j,l,k,len(i),side[i[0]],dh,dm,ok])
    return ok
   if move(I,-1):
    for k,J in enumerate(group(I,z,1)):
     child[J]=k
     if move(J,k):nxt[J]='H' if M else 'M'
 diff=nxt!=side;sw+=diff
 stop='fixed' if not diff.any() else 'cycle' if nxt.tobytes() in seen else 'cap' if r==30 else 'continue'
 hist.append([r,len(parents),sum(diff&(side=='H')),sum(diff&(side=='M')),sum(nxt=='M'),sum(nxt=='H'),sum(nxt=='U'),sum(sw>1),stop])
 print(hist[-1],flush=True)
 df['round_'+str(r)]=nxt
 np.savez_compressed(d/f'round{r}.npz',parent=pc,child=child,side=nxt.astype('U1'))
 pd.DataFrame(log,columns='parent library child n current host_dist tumor_dist opposite'.split()).to_csv(d/f'dist{r}.tsv.gz',sep='\t',index=False)
 pd.DataFrame(hist,columns='round clusters HM MH M H U repeated stop'.split()).to_csv(d/'iterations.tsv',sep='\t',index=False)
 side=nxt;seen[side.tobytes()]=r
 if stop!='continue':break
df['final']=side;df['switches']=sw
df['retained_class']=df.middle.where(df.side==df.final,'reassigned')
df.to_csv(d/'nuclei.tsv.gz',sep='\t')
