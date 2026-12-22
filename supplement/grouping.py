def group(I,V,res,main=False):
 if len(I)<=18:return [I] if len(I) else []
 if main:
  inv=np.full(len(z),-1);inv[I]=np.arange(len(I))
  c=inv[kn[I]]
  take=np.argsort(c<0,axis=1,kind='stable')[:,:18]
  j=np.take_along_axis(c,take,axis=1)
  bad=j[:,-1]<0
 else:bad=np.ones(len(I),bool);j=np.empty((len(I),18),int)
 if bad.any():
  v=V[I]
  near=NearestNeighbors(n_neighbors=19,algorithm='brute').fit(v).kneighbors(v[bad],return_distance=False)
  j[bad]=near[:,1:]
 g=ig.Graph(n=len(I),edges=np.column_stack([np.arange(len(I)).repeat(18),j.ravel()])).simplify()
 ig.set_random_number_generator(random.Random(42))
 l=np.array(g.community_leiden(objective_function='modularity',resolution=res,n_iterations=3).membership)
 return [I[l==k] for k in np.unique(l)]
def Q(t):return np.quantile(t,np.arange(1,10)/10,axis=0)
