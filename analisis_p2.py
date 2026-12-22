import pandas as pd, numpy as np, glob
fs=sorted(glob.glob('resultados/fase2/*_?.csv'))
df=pd.concat([pd.read_csv(f) for f in fs]); df.to_csv('todo2.csv',index=False)
bm=df[df.variante=='BM-WC'][['familia','n','origen','rep','tiempo_ms']].rename(columns={'tiempo_ms':'tbm'})
x=df[df.variante!='BM-WC'].merge(bm,on=['familia','n','origen','rep']); x['razon']=x.tbm/x.tiempo_ms
# mejor dijkstra por par
best=df[df.variante!='BM-WC'].groupby(['familia','n','origen','rep']).tiempo_ms.min().rename('tmin').reset_index()
y=bm.merge(best,on=['familia','n','origen','rep']); y['razon']=y.tbm/y.tmin; y['variante']='mejor'
z=pd.concat([x[['familia','n','variante','razon']],y[['familia','n','variante','razon']]])
rng=np.random.default_rng(2)
def ci(v,B=2000):
    v=np.asarray(v); b=np.median(rng.choice(v,(B,len(v))),axis=1); return np.median(v),*np.percentile(b,[2.5,97.5])
rows=[]
for (f,n,v),g in z.groupby(['familia','n','variante']):
    m,lo,hi=ci(g.razon.values); rows.append(dict(familia=f,n=n,variante=v,razon=m,ci_lo=lo,ci_hi=hi,k=len(g)))
r=pd.DataFrame(rows); r.to_csv('resumen_p2.csv',index=False)
pd.set_option('display.width',200)
for f in ['D3int','H3int','gridR','gridED']:
    print('\n',f,'BM-WC / variante (veces más lento)'); print(r[r.familia==f].pivot(index='n',columns='variante',values='razon').round(2).to_string())
# BMSSP op counts at max n
c=df[df.variante=='BM-WC'].groupby(['familia','n'])[['tiempo_ms','relajaciones','llamadas','casos_base','findpivots','inserciones','extracciones','anteposiciones','divisiones','selecciones','bytes']].median().reset_index()
c['rel_por_arco']=c.relajaciones/df.groupby(['familia','n']).m.first().values
print(c[c.n>4e6].round(2).to_string())
# consistency DJ-B vs fase1
p1=pd.read_csv('todo.csv'); 
a=p1[p1.variante=='DJ-B'].groupby(['familia','n']).tiempo_ms.median(); b=df[df.variante=='DJ-B'].groupby(['familia','n']).tiempo_ms.median()
print('\nDJ-B fase2/fase1:', (b/a).describe().round(3).to_dict())
print((b/a).groupby(level=0).agg(['min','max']).round(2))

import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=pd.read_csv('resumen_p2.csv')
fams=[('D3int','Aleatorio D3'),('H3int','Aleatorio H3'),('gridR','Grilla, pesos aleatorios'),('gridED','Grilla euclídea')]
ser=[('DJ-B','vs. heap binario (DJ-B)','#257de0'),('mejor','vs. mejor Dijkstra de cada corrida','#f47230')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bbbbbb','xtick.color':'#666666','ytick.color':'#666666'})
fig,axs=plt.subplots(2,2,figsize=(10,7.2),sharey=True)
for ax,(f,t) in zip(axs.flat,fams):
    d=r[r.familia==f]
    ax.axhline(1,color='#191919',lw=1.2,zorder=1)
    for v,lab,c in ser:
        g=d[d.variante==v].sort_values('n'); x=np.log2(g.n)
        ax.fill_between(x,g.ci_lo,g.ci_hi,color=c,alpha=.18,lw=0)
        ax.plot(x,g.razon,color=c,lw=2,marker='o',ms=4,label=lab,zorder=3)
    ax.set_yscale('log',base=2); ax.set_yticks([1,2,4,8]); ax.set_yticklabels(['1×','2×','4×','8×'])
    ax.set_ylim(0.85,13); ax.set_xlim(9.7,23.3)
    ax.set_xticks(range(10,24,2)); ax.set_xticklabels([f'$2^{{{k}}}$' for k in range(10,24,2)])
    ax.grid(axis='y',color='#eeeeee',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
    ax.set_title(t,loc='left',fontsize=11,color='#191919',fontweight='bold')
for ax in axs[1]: ax.set_xlabel('Vértices (n)')
fig.supylabel('Veces más lento que Dijkstra (1× = empate)',fontsize=10,color='#191919',x=.012)
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h,l,loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.5,.955),fontsize=9.5)
fig.suptitle('BMSSP-WC se acerca al heap binario en grafos aleatorios (1,8× en 2^23), pero queda 4–8× detrás del mejor Dijkstra',
             x=.02,ha='left',fontsize=11.5,color='#191919')
fig.text(.02,.008,'Mediana de razones pareadas (mismo origen y repetición); banda: IC 95 % bootstrap. Mejor Dijkstra: el más rápido entre DJ-B, DJ-4, DJ-8 y DJ-R en cada par.\nJulia, un núcleo, notebook de 16 GB.',fontsize=7.6,color='#666666')
fig.tight_layout(rect=(0,.045,1,.93))
fig.savefig('p2_brecha.png',dpi=200)
