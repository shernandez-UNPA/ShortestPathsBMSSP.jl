import pandas as pd, numpy as np, glob
fs=sorted(glob.glob('resultados/*_?.csv'))
df=pd.concat([pd.read_csv(f) for f in fs]); df.to_csv('todo.csv',index=False)
print(df.groupby('familia').size())
# razón por par (familia,n,origen,rep): t(DJ-B)/t(v)
base=df[df.variante=='DJ-B'][['familia','n','origen','rep','tiempo_ms']].rename(columns={'tiempo_ms':'tb'})
x=df.merge(base,on=['familia','n','origen','rep']); x['acel']=x.tb/x.tiempo_ms
rng=np.random.default_rng(1)
def ci(v,B=2000):
    v=np.asarray(v); b=np.median(rng.choice(v,(B,len(v))),axis=1); return np.median(v),*np.percentile(b,[2.5,97.5])
rows=[]
for (f,n,var),g in x.groupby(['familia','n','variante']):
    med,lo,hi=ci(g.acel.values)
    rows.append(dict(familia=f,n=n,variante=var,t_med_ms=g.tiempo_ms.median(),acel=med,ci_lo=lo,ci_hi=hi,
      iqr_rel=(g.tiempo_ms.quantile(.75)-g.tiempo_ms.quantile(.25))/g.tiempo_ms.median(),
      ins_por_v=g.inserciones.median()/n, dec_por_v=g.decrementos.median()/n, gc_ms=g.gc_ms.median(), k=len(g)))
r=pd.DataFrame(rows); r.to_csv('resumen.csv',index=False)
pd.set_option('display.width',200)
for f in ['D3int','H3int','gridR','gridED']:
    t=r[r.familia==f].pivot(index='n',columns='variante',values='acel')
    print('\n',f,'aceleración vs DJ-B (mediana de razones pareadas)'); print(t.round(2).to_string())
print('\nmax iqr_rel', r.groupby('familia').iqr_rel.max().round(2).to_dict())
print('gc max', r.gc_ms.max())
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=pd.read_csv('resumen.csv')
col={'DJ-R':'#257de0','DJ-8':'#f47230','DJ-4':'#00b894','DJ-Bdk':'#6a4ce2','DJ-P':'#ec4647'}
lab={'DJ-R':'Radix','DJ-8':'8-ario','DJ-4':'4-ario','DJ-Bdk':'Binario + decrease-key','DJ-P':'Pairing'}
fams=[('D3int','Aleatorio D3'),('H3int','Aleatorio H3'),('gridR','Grilla, pesos aleatorios'),('gridED','Grilla euclídea')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bbbbbb','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
fig,axs=plt.subplots(2,2,figsize=(10,7.2),sharey=True)
for ax,(f,t) in zip(axs.flat,fams):
    d=r[r.familia==f]
    ax.axhline(1,color='#191919',lw=1.2,zorder=1)
    for v in ['DJ-R','DJ-8','DJ-4','DJ-Bdk','DJ-P']:
        g=d[d.variante==v].sort_values('n')
        if g.empty: continue
        x=np.log2(g.n)
        ax.fill_between(x,g.ci_lo,g.ci_hi,color=col[v],alpha=.18,lw=0)
        ax.plot(x,g.acel,color=col[v],lw=2,marker='o',ms=4,label=lab[v],zorder=3)
    ax.set_yscale('log',base=2); ax.set_yticks([0.25,0.5,1,2,4]); ax.set_yticklabels(['¼×','½×','1×','2×','4×'])
    ax.set_ylim(0.3,3.2); ax.set_xlim(9.7,23.3)
    ax.set_xticks(range(10,24,2)); ax.set_xticklabels([f'$2^{{{k}}}$' for k in range(10,24,2)])
    ax.grid(axis='y',color='#eeeeee',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
    ax.set_title(t,loc='left',fontsize=11,color='#191919',fontweight='bold')
for ax in axs[1]: ax.set_xlabel('Vértices (n)')
fig.supylabel('Aceleración vs. binario perezoso (DJ-B = 1×)',fontsize=10,color='#191919',x=.012)
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h,l,loc='upper center',ncol=5,frameon=False,bbox_to_anchor=(.5,.955),fontsize=9.5)
fig.suptitle('En grafos aleatorios el radix heap llega a 2,5× sobre el heap binario; en grillas ninguna variante pasa de 1,1×',
             x=.02,ha='left',fontsize=11.5,color='#191919')
fig.text(.02,.01,'Mediana de razones pareadas (mismo origen y repetición), banda: IC 95 % bootstrap. Julia, un núcleo, notebook de 16 GB. Las grillas euclídeas tienen pesos reales: sin radix heap.',fontsize=7.8,color='#666666')
fig.tight_layout(rect=(0,.03,1,.93))
fig.savefig('p1_aceleracion.png',dpi=200)
