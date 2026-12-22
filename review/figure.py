"""Render aggregate PNGs. No identifiers or point tables are exported."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,Wedge
import numpy as np,pandas as pd
import sys
root=Path(sys.argv[1]);o=root/'fig';o.mkdir(exist_ok=True)
x=pd.read_table(root/'hd57.tsv.gz',keep_default_na=False)
pre=np.load(root/'before.npz')
assert np.array_equal(x.cell_id,pre['ids'])
xy=x[['umap_1','umap_2']].values
ref=np.load(root/'coords41.npz')
rxy=ref['X_umap'];lab=ref['annotation_coarse_key'][ref['annotation_coarse']]
d=pd.read_table(root/'decisions.tsv')
h=pd.read_table(root/'rounds.tsv')
red='#D64D55';blue='#337DAD';ink='#183651'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#adc0ce'})
mal=['AC-progenitor-like','AC-gliosis-like','Gliosis-like','Hypoxic','NPC-neuronal-like','OPC-NPC-like','OPC-like','OPC-neuronal-like','Proliferative']
pal=dict(zip(mal,['#9D3F2E','#CC7350','#953861','#E793B0','#9489B3','#749B3B','#B2BD39','#E6B231','#34A4C6']))
pal.update(dict(zip(['Astrocytes','OPCs','Oligodendrocytes','Neurons (Exc)','Neurons (Inh)','Myeloid','Lymphocytes','Vascular-associated','Undefined','No_middle','Unassigned','Host_untyped','Unresolved'],['#176594','#25A3AE','#7985C6','#DBA062','#AD7156','#2E8867','#7CC49E','#404452','#b7bdc8','#b7bdc8','#b7bdc8','#b7bdc8','#b7bdc8'])))
donors=sorted(x.donor.unique());np.random.default_rng(57).shuffle(donors)
dc=dict(zip(donors,['#43659b','#dc8758','#57a89a','#9b5d89','#7f9f4e','#b74f52','#7956a5','#ecb84b','#537886']))
def key(c):return [Patch(color=v,label=k) for k,v in c.items()]
def put(ax,xy,l,c,size=.4):
 assert set(l)<=set(c) and np.isfinite(xy).all() and len(l)==len(xy)
 i=np.random.default_rng(42).permutation(len(l))
 ax.scatter(*xy[i].T,c=pd.Series(l).map(c).values[i],s=size,lw=0,alpha=.68,rasterized=True)
 ax.set_aspect('equal');ax.axis('off')
def save(f,n):
 f.savefig(o/(n+'.png'),dpi=165,bbox_inches='tight',facecolor='white');plt.close(f)
def panels(name,pairs,c):
 f,ax=plt.subplots(1,2,figsize=(13,6));f.subplots_adjust(bottom=.17,wspace=.06)
 for a,(title,z,l) in zip(ax,pairs):
  put(a,z,l,c,.15 if len(z)>300000 else .48);a.set_title(title,loc='left',weight='bold',color=ink)
 legend={'Donor '+chr(65+i):v for i,v in enumerate(c.values())} if name=='integration' else {k:v for k,v in c.items() if k not in ['Unassigned','Host_untyped','Unresolved']}
 f.legend(handles=key(legend),loc='lower center',ncol=5,fontsize=9,frameon=False)
 save(f,name)
panels('integration',[('a   Before Harmony   /   PCA',pre['xy'],x.donor),('b   After Harmony   /   same nuclei',xy,x.donor)],dc)
panels('transfer',[('c   GBM-space   /   published UMAP, full atlas',rxy,lab),('d   Query   /   initial transfer, sampled reference',xy,x.atlas)],pal)
f,ax=plt.subplots(1,2,figsize=(12,4),layout='constrained')
a=ax[0];v=d[d['round']==1]
for k,color in [('keep','#bdcbd5'),('HM',red),('MH',blue)]:
 b=v[v.decision==k];a.scatter(b.parent_margin,b.margin,s=8+np.sqrt(b.n)*2,c=color,lw=0,alpha=.75,label={'keep':'Retained','HM':'Host to malignant','MH':'Malignant to host'}[k])
a.axhline(0,color=ink,lw=.6);a.axvline(0,color=ink,lw=.6);a.legend(frameon=False,fontsize=8)
a.set(xlabel='Parent margin',ylabel='Local margin');a.set_title('e   Round 1   /   chromosome profile distances',loc='left',weight='bold')
a=ax[1]
for k,dx,color in [('HM',-.19,red),('MH',.19,blue)]:
 a.bar(h['round']+dx,h[k],width=.36,color=color)
 for r,n in zip(h['round'],h[k]):a.text(r+dx,n+.36,str(n),ha='center',fontsize=8)
a.set_yscale('symlog',linthresh=1);a.set_ylim(0,4000);a.set(xlabel='Round',ylabel='Nuclei moved (linear to 1, then log)')
a.set_title('f   Bidirectional reassignment',loc='left',weight='bold');save(f,'review')
f=plt.figure(figsize=(12.4,9));a=f.add_axes([.01,.03,.69,.94],aspect='equal')
c=(xy.min(0)+xy.max(0))/2;z=xy-c;z=z/np.linalg.norm(z,axis=1).max()*.86
broad={'Malignant':red,'Host':blue,'Unresolved':'#ccc'}
put(a,z,x.identity,broad,.55);a.set_xlim(-1.22,1.22);a.set_ylim(-1.22,1.22)
def arc(l,r,ri,ro,col):
 a.add_patch(Wedge((0,0),ro,90-r,90-l,width=ro-ri,facecolor=col,edgecolor='none'))
l=0
for g,col in broad.items():
 b=x[x.identity==g];r=l+360*len(b)/len(x);arc(l,r,.89,.938,col)
 for k in list(pal):
  rows=b[b.subtype==k]
  if not len(rows):continue
  end=l+len(rows)*360/len(x);arc(l,end,.95,1.04,pal[k])
  if end-l>6:
   angle=90-(l+end)/2;rad=np.deg2rad(angle)
   a.text(1.156*np.cos(rad),1.156*np.sin(rad),str(list(pal).index(k)+1),rotation=angle-90+(180 if angle< -90 else 0),ha='center',va='center',weight='bold')
  for don,n in rows.donor.value_counts().reindex(donors,fill_value=0).items():
   if n:arc(l,l+n*360/len(x),1.05,1.114,dc[don])
   l+=n*360/len(x)
 assert abs(l-r)<1e-6
assert abs(l-360)<1e-6
f.text(.018,.983,'g   Adjusted identity   /   Harmony UMAP',weight='bold',fontsize=14)
def leg(c,y,title,n=1):
 f.legend(handles=key(c),loc='upper left',bbox_to_anchor=(.707,y),title=title,title_fontsize=10,alignment='left',fontsize=9,ncol=n,frameon=False)
leg({k+'   '+format(int((x.identity==k).sum()),','):v for k,v in broad.items()},.97,'Center & inner ring   /   origin')
leg({str(i+1)+'   '+k+'    '+format(int((x.subtype==k).sum()),','):v for i,(k,v) in enumerate(pal.items()) if (x.subtype==k).any()},.83,'Middle ring   /   retained atlas class')
leg({chr(65+i):v for i,v in enumerate(dc.values())},.27,'Outer ring   /   donor within class',3)
f.text(.715,.06,'Arc length = fraction of all nuclei.\nUnassigned includes changed identities\nand tied predictions.',fontsize=9)
save(f,'adjusted')
