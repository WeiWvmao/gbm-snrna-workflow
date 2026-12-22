import pandas as pd,numpy as np,random,igraph as ig
from pathlib import Path
from sklearn.neighbors import NearestNeighbors
d=Path('supplement')
a=np.load(d/'data.npz')
z,X,refs,ids=[a[k] for k in ['z','X','refs','ids']]
lib=pd.read_table(d/'query.tsv.gz').set_index('cell_id').loc[ids].library.values
exec((d/'grouping.py').read_text())
