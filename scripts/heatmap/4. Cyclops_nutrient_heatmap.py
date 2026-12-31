from pathlib import Path
import os,re
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,leaves_list
from scipy.spatial.distance import pdist
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
P=Path(__file__).resolve().parent
meta=pd.read_csv(P/'1. cyclops_metadata.csv')
c=pd.read_csv(P/'2. count_matrix_cyclops.csv')
d=pd.read_csv(P/'3. Cyclops_Nutrient_Complete_DGE_Master.csv',low_memory=False)
# Original matrix columns and metadata have different treatment orders.
column_map={('Control','r1'):'Control',('Control','r2'):'Control.1',('16:1','r1'):'16:1',('16:1','r2'):'16:1.1',('64:1','r1'):'64:1',('64:1','r2'):'64:1.1'}
meta['treatment']=meta.treatment.astype(str).str.strip()
meta['replicate']=meta.replicate.astype(str).str.strip().str.lower()
meta['_sort']=meta.treatment.map({'Control':0,'16:1':1,'64:1':2})
meta=meta.sort_values(['_sort','replicate'],kind='stable').drop(columns='_sort')
keys=list(zip(meta.treatment,meta.replicate))
assert len(keys)==6 and set(keys)==set(column_map),f'Unexpected samples: {keys}'
columns=[column_map[k] for k in keys]
c=c.rename(columns={'gene id':'transcript_id'}).set_index('transcript_id')
assert set(columns).issubset(c.columns)
c=c[columns].apply(pd.to_numeric)
patterns={'Stress response':r'Heat shock and protein folding|Oxidative stress and detoxification','Energy metabolism':r'Energy metabolism','DNA repair & signaling':r'DNA repair and cellular signaling','Growth & molting':r'Growth development and molting','Protein turnover':r'Protein degradation|Protein synthesis'}
d['group']=d.transcript_id.astype(str).str.extract(r'_g(\d+)_i\d+$',expand=False)
d['family']=None
for family,pattern in patterns.items():
 mask=d.family.isna() & d.functional_families.fillna('').str.contains(pattern,case=False,regex=True)
 d.loc[mask,'family']=family
d=d[d.family.notna() & d.group.notna() & d.transcript_id.isin(c.index)].copy()
d['padj']=pd.to_numeric(d.padj,errors='coerce');d['log2FoldChange']=pd.to_numeric(d.log2FoldChange,errors='coerce')
d['significant']=d.padj.lt(.05)
d['score']=np.where(d.significant,-np.log10(d.padj.clip(lower=1e-300)),0)+.12*d.log2FoldChange.abs().clip(upper=15).fillna(0)
d=d.sort_values(['significant','score'],ascending=False).drop_duplicates('transcript_id').drop_duplicates('group')
s=pd.concat([d[d.family.eq(f)].head(6) for f in patterns],ignore_index=True)
assert len(s)==30,f'Only {len(s)} selected groups'
M=np.log2(c.loc[s.transcript_id,columns].to_numpy(dtype=float)+1)
Z=(M-M.mean(axis=1,keepdims=True))/np.maximum(M.std(axis=1,keepdims=True),1e-9)
order=leaves_list(linkage(pdist(Z),method='average'))
s=s.iloc[order].reset_index(drop=True);Z=Z[order]
labels=[]
for _,r in s.iterrows():
 symbol=str(r.get('candidate_gene_symbol','')).strip()
 if symbol.lower() in ('','nan','none'):symbol=str(r.get('representative_protein_name','')).strip()
 if symbol.lower() in ('','nan','none'):symbol='Putative gene'
 symbol=re.sub(r'\s+OS=.*','',symbol)
 labels.append(f'{symbol[:30]} (g{r.group})')
plt.rcParams.update({'font.family':'Arial','font.weight':'bold','axes.titleweight':'bold'})
fig=plt.figure(figsize=(11.5,10.8),facecolor='white')
ax=fig.add_axes([.055,.145,.38,.755])
im=ax.imshow(Z,aspect='auto',cmap=LinearSegmentedColormap.from_list('expression',['#2463A6','#F7F7F7','#B82D35']),vmin=-2,vmax=2,interpolation='nearest')
ax.set_xticks(range(6),[f'{t}_{r.upper()}' for t,r in keys],rotation=55,ha='right',fontsize=12,fontweight='bold')
ax.set_yticks(range(30),labels,fontsize=10.5,fontweight='bold');ax.yaxis.tick_right();ax.tick_params(axis='y',length=0,pad=5);ax.tick_params(axis='x',length=0)
fig.canvas.draw();renderer=fig.canvas.get_renderer()
label_right=max(t.get_window_extent(renderer).x1 for t in ax.get_yticklabels())
bar_left=label_right/fig.get_window_extent(renderer).width+.038
if bar_left+.11>=1:raise RuntimeError('Increase figure width for labels')
cax=fig.add_axes([bar_left,.345,.018,.34]);cb=fig.colorbar(im,cax=cax,orientation='vertical');cb.set_ticks([-2,-1,0,1,2]);cb.ax.tick_params(labelsize=11,pad=5)
for tick in cb.ax.get_yticklabels():tick.set_fontweight('bold')
cb.ax.set_title('Row Z-score',fontsize=12,fontweight='bold',pad=10)
fig.text((.055+bar_left+.078)/2,.965,'Selected gene-associated expression profiles',ha='center',va='center',fontsize=17,fontweight='bold')
fig.text(.055,.027,'One representative transcript per de novo assembly gene group; putative gene identities.',fontsize=9,color='#555555')
output=P/'Cyclops_nutrient_selected_genes_heatmap.png'
fig.savefig(output,dpi=int(os.environ.get('HEATMAP_DPI','1200')),bbox_inches='tight',pad_inches=.12,facecolor='white');plt.close(fig)
print('Sample order:',[f'{t}_{r.upper()}' for t,r in keys]);print('Selected:',s.groupby('family').size().to_dict());print('Significant groups:',int(s.significant.sum()));print('Saved:',output)
