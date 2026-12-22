"""Synthetic transfer test. Does not open study inputs."""
from pathlib import Path
import os,sys,tempfile,subprocess,h5py,numpy as np,pandas as pd
from scipy import sparse
root=Path(__file__).resolve().parent
def go(*args):subprocess.run(args,check=True,cwd=path)
with tempfile.TemporaryDirectory(dir=root) as path:
 os.environ['TMPDIR']=path
 p=Path(path)/'work/libs/A';p.mkdir(parents=True);(Path(path)/'inputs').mkdir()
 rng=np.random.default_rng(42);py=sys.executable
 x=sparse.csr_matrix(rng.poisson(.7,(1000,180)))
 genes=['g'+str(i) for i in range(180)]
 with h5py.File(Path(path)/'atlas.h5ad','w') as f:
  f['var/id']=np.array(genes,dtype='S')
  for k in ['data','indices','indptr']:f['X/'+k]=getattr(x,k)
  f['X'].attrs['shape']=x.shape
  for k,v in dict(donor_id=['D','E'],cell_status=['Malignant','TME'],annotation_coarse=['AC','OPCs'],annotation_granular=['AC1','OPC1']).items():
   f['obs/'+k]=np.repeat(np.array(v,dtype='S'),500)
 for dest in [p/'genes.tsv',Path(path)/'work/query_genes.tsv']:
  pd.DataFrame(dict(gene_id=genes,symbol=genes)).to_csv(dest,index=False,sep='\t')
 a=x[::2][:400];y=a.multiply(1e4/a.sum(1).A1[:,None]).tocsr();y.data=np.log1p(y.data)
 sparse.save_npz(p/'expression.npz',y)
 q=pd.DataFrame(dict(cell_id=['A|'+str(i) for i in range(400)],library='A',donor='D',region='T'))
 for c in 'umi genes mt_pct doublet_score ambient native native_genes cluster umap_1 umap_2'.split():q[c]=1
 for dest in [p/'cells.tsv',Path(path)/'work/cells.tsv']:q.to_csv(dest,index=False,sep='\t')
 t=root/'transfer'
 go(py,t/'reference.py','atlas.h5ad','id')
 go(py,t/'embed.py','1000','150','42')
 go('Rscript','--vanilla',t/'map.R')
 go(py,t/'score.py','work')
 go(py,t/'export.py')
 assert pd.read_table(Path(path)/'work/metadata.tsv.gz').cell_id.tolist()==q.cell_id.tolist()
 assert set(pd.read_table(Path(path)/'work/metadata.tsv.gz').side)=={'M','H'}
 print('PASS')
