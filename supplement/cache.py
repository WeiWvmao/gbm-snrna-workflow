exec(open('supplement/base.py').read())
m=np.zeros(len(z),int);j=0
for l in np.unique(lib):
 for i in group(np.flatnonzero(lib==l),X,.6):
  j+=1;m[i]=j
print('modes',j)
kn=NearestNeighbors(n_neighbors=100,algorithm='brute',n_jobs=1).fit(z).kneighbors(z,return_distance=False)[:,1:]
np.savez('supplement/cache.npz',m=m,kn=kn.astype('i4'))
