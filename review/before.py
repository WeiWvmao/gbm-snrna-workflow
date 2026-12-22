from pathlib import Path
import numpy as np,scanpy as sc
a=sc.read_h5ad('work/graph.h5ad')
v=sc.AnnData(a.obsm['X_pca'])
v.obsm['pc']=v.X
sc.pp.neighbors(v,n_neighbors=18,use_rep='pc',random_state=42)
sc.tl.umap(v,random_state=42,maxiter=125,min_dist=.32)
np.savez_compressed('work/before.npz',ids=a.obs_names.to_numpy(str),xy=v.obsm['X_umap'])
