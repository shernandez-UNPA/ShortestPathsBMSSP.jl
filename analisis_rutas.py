import pandas as pd, numpy as np, glob
base='resultados/rutas/'
rng=np.random.default_rng(5)
def ci(v,B=2000):
    v=np.asarray(v); b=np.median(rng.choice(v,(B,len(v))),axis=1); return np.median(v),*np.percentile(b,[2.5,97.5])
filas=[]
for red in ['NY','BAY','COL']:
    d=pd.read_csv(base+f'{red}_dijkstra.csv'); b=pd.read_csv(base+f'{red}_bmssp.csv')
    k=['origen','rep']
    td=d.pivot_table(index=k,columns='variante',values='tiempo_ms'); tb=b.pivot_table(index=k,columns='variante',values='tiempo_ms')
    n=int(d.n.iloc[0]); m=int(d.m.iloc[0])
    # fase 1: aceleración vs DJ-B
    for v in ['DJ-Bdk','DJ-4','DJ-8','DJ-P','DJ-R']:
        a,lo,hi=ci(td['DJ-B']/td[v]); filas.append(dict(red=red,n=n,m=m,medida='acel_'+v,valor=a,lo=lo,hi=hi))
    mejor=tb[['DJ-B','DJ-4','DJ-8','DJ-R']].min(axis=1)
    for nom,num,den in [('opt_vs_wc',tb['BM-WC'],tb['BM-Opt']),('wc_vs_djb',tb['BM-WC'],tb['DJ-B']),('opt_vs_djb',tb['BM-Opt'],tb['DJ-B']),('wc_vs_mejor',tb['BM-WC'],mejor),('opt_vs_mejor',tb['BM-Opt'],mejor)]:
        a,lo,hi=ci(num/den); filas.append(dict(red=red,n=n,m=m,medida=nom,valor=a,lo=lo,hi=hi))
    filas.append(dict(red=red,n=n,m=m,medida='djb_ms',valor=td['DJ-B'].median(),lo=np.nan,hi=np.nan))
    filas.append(dict(red=red,n=n,m=m,medida='opt_ms',valor=tb['BM-Opt'].median(),lo=np.nan,hi=np.nan))
r=pd.DataFrame(filas); r.to_csv('resumen_rutas.csv',index=False)
pd.set_option('display.width',200)
print(r.pivot(index='medida',columns='red',values='valor')[['NY','BAY','COL']].round(2))
print(r[r.medida.isin(['opt_vs_mejor','opt_vs_djb','acel_DJ-4','acel_DJ-R'])][['red','medida','lo','hi']].round(2).to_string(index=False))
