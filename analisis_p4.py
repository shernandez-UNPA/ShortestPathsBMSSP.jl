import pandas as pd, numpy as np, glob
fs=sorted(glob.glob('resultados/fase4/*_?.csv'))
df=pd.concat([pd.read_csv(f) for f in fs]); df.to_csv('todo4.csv',index=False)
k=['familia','n','origen','rep']
t=df.pivot_table(index=k,columns='variante',values='tiempo_ms').reset_index()
djs=['DJ-B','DJ-4','DJ-8','DJ-R']; t['mejor']=t[[c for c in djs if c in t]].min(axis=1)
rng=np.random.default_rng(4)
def ci(v,B=2000):
    v=np.asarray(v); v=v[~np.isnan(v)]; b=np.median(rng.choice(v,(B,len(v))),axis=1); return np.median(v),*np.percentile(b,[2.5,97.5])
rows=[]
for (f,n),g in t.groupby(['familia','n']):
    for nom,num,den in [('opt_vs_wc','BM-WC','BM-Opt'),('wc_vs_djb','BM-WC','DJ-B'),('opt_vs_djb','BM-Opt','DJ-B'),('wc_vs_mejor','BM-WC','mejor'),('opt_vs_mejor','BM-Opt','mejor')]:
        m,lo,hi=ci(g[num]/g[den]); rows.append(dict(familia=f,n=n,medida=nom,razon=m,ci_lo=lo,ci_hi=hi))
r=pd.DataFrame(rows); r.to_csv('resumen_p4.csv',index=False)
pd.set_option('display.width',220)
for f in ['D3int','H3int','gridR','gridED']:
    print('\n',f); print(r[r.familia==f].pivot(index='n',columns='medida',values='razon').round(2).to_string())
# replicación: BM-WC/DJ-B fase2 vs fase4
r2=pd.read_csv('resultados/fase2/resumen_p2.csv'); a=r2[r2.variante=='DJ-B'].set_index(['familia','n']).razon
b=r[r.medida=='wc_vs_djb'].set_index(['familia','n']).razon
q=(b/a).dropna(); print('\nreplicación BM-WC/DJ-B (fase4/fase2):', q.describe().round(3).to_dict())

import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=pd.read_csv('resumen_p4.csv')
fams=[('D3int','Aleatorio D3'),('H3int','Aleatorio H3'),('gridR','Grilla, pesos aleatorios'),('gridED','Grilla euclídea')]
ser=[('wc_vs_mejor','BM-WC vs. mejor Dijkstra','#6a4ce2','-'),('opt_vs_mejor','BM-Opt vs. mejor Dijkstra','#f47230','-'),('opt_vs_djb','BM-Opt vs. heap binario (DJ-B)','#257de0','--')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bbbbbb','xtick.color':'#666666','ytick.color':'#666666'})
fig,axs=plt.subplots(2,2,figsize=(10,7.4),sharey=True)
for ax,(f,t) in zip(axs.flat,fams):
    d=r[r.familia==f]
    ax.axhline(1,color='#191919',lw=1.2,zorder=1)
    for m,lab,c,ls in ser:
        g=d[d.medida==m].sort_values('n'); x=np.log2(g.n)
        ax.fill_between(x,g.ci_lo,g.ci_hi,color=c,alpha=.18,lw=0)
        ax.plot(x,g.razon,color=c,lw=2,ls=ls,marker='o',ms=3.5,label=lab,zorder=3)
    ax.set_yscale('log',base=2); ax.set_yticks([1,2,4,8]); ax.set_yticklabels(['1×','2×','4×','8×'])
    ax.set_ylim(0.85,13); ax.set_xlim(9.7,23.3)
    ax.set_xticks(range(10,24,2)); ax.set_xticklabels([f'$2^{{{k}}}$' for k in range(10,24,2)])
    ax.grid(axis='y',color='#eeeeee',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
    ax.set_title(t,loc='left',fontsize=11,color='#191919',fontweight='bold')
axs[1,1].text(23.2,1.05,'Dijkstra varió hasta 30 % entre corridas\nen esta familia: leer como rango',ha='right',va='bottom',fontsize=7.8,color='#666666')
for ax in axs[1]: ax.set_xlabel('Vértices (n)')
fig.supylabel('Veces más lento que Dijkstra (1× = empate)',fontsize=10,color='#191919',x=.012)
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h,l,loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.955),fontsize=9.2)
fig.suptitle('BM-Opt casi empata con el heap binario en grafos aleatorios grandes, pero sigue ~3× detrás del mejor Dijkstra',
             x=.02,ha='left',fontsize=11.5,color='#191919')
fig.text(.02,.008,'Mediana de razones pareadas (mismo origen y repetición); banda: IC 95 % bootstrap. Mejor Dijkstra: el más rápido entre DJ-B, DJ-4, DJ-8 y DJ-R en cada par.\nCorrida del 20–21/12/2026. Julia, un núcleo, notebook de 16 GB.',fontsize=7.6,color='#666666')
fig.tight_layout(rect=(0,.045,1,.93))
fig.savefig('p4_brecha_final.png',dpi=200)
