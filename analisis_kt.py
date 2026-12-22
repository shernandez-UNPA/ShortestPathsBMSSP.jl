import pandas as pd, numpy as np, glob
fs=sorted(glob.glob('resultados/kt/*.csv'))
df=pd.concat([pd.read_csv(f) for f in fs]); df.to_csv('todo_kt.csv',index=False)
k=['familia','n','origen','rep']
t=df.pivot_table(index=k,columns='variante',values='tiempo_ms').reset_index()
t['mejor']=t[[c for c in ['DJ-B','DJ-4','DJ-8','DJ-R'] if c in t]].min(axis=1)
rng=np.random.default_rng(6)
def ci(v,B=2000):
    v=np.asarray(v); v=v[~np.isnan(v)]; b=np.median(rng.choice(v,(B,len(v))),axis=1); return np.median(v),*np.percentile(b,[2.5,97.5])
rows=[]
for (f,n),g in t.groupby(['familia','n']):
    for nom,num,den in [('opt_vs_tuned','BM-Opt','BM-Tuned'),('tuned_vs_mejor','BM-Tuned','mejor'),('opt_vs_mejor','BM-Opt','mejor'),('tuned_vs_djb','BM-Tuned','DJ-B')]:
        m,lo,hi=ci(g[num]/g[den]); rows.append(dict(familia=f,n=n,medida=nom,razon=m,ci_lo=lo,ci_hi=hi))
r=pd.DataFrame(rows); r.to_csv('resumen_kt.csv',index=False)
pd.set_option('display.width',200)
print(r.pivot_table(index=['familia','n'],columns='medida',values='razon').round(2).to_string())
pk=df[df.variante.isin(['BM-Opt','BM-Tuned'])].groupby(['familia','n','variante'])[['k','t','l']].first().unstack()
print(pk.loc[pk.index.get_level_values(1)>=2**21])
