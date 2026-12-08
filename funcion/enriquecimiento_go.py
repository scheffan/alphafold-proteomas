"""Enriquecimiento de terminos GO en las proteinas muy desordenadas, por organismo.

Uso (desde la raiz del repositorio):
    python funcion/enriquecimiento_go.py [metricas_proteomas.csv] [go_uniprot_4proteomas.csv] [salida.csv]

"Muy desordenada" = 30% o mas de los residuos con pLDDT < 50, comparada con el resto del
mismo proteoma. Terminos GO directos de UniProt (sin propagar a los ancestros), con al menos
5 proteinas en el organismo. Prueba exacta de Fisher (dos colas) y correccion de
Benjamini-Hochberg dentro de cada organismo. OR con correccion de 0,5 (Haldane-Anscombe).
"""
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

UMBRAL_DESORDEN = 30.0
MIN_PROTEINAS = 5
ORIGINALES = ['METJA', 'ECOLI', 'YEAST', 'PLAF7']  # los GO se bajaron solo para estos cuatro proteomas


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    c = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    q[o] = np.minimum(c, 1)
    return q


def enriquecer(metricas, go, organismos=ORIGINALES):
    metricas = metricas[metricas.organismo.isin(organismos)]
    go = go.copy()
    go.columns = ['u', 'ids', 'txt']
    m = metricas[['uniprot', 'organismo', 'pct_lt50']].rename(columns={'uniprot': 'u'}).merge(go, on='u', how='left')
    m['muy'] = m.pct_lt50.apply(lambda v: round(float(v), 1)) >= UMBRAL_DESORDEN  # redondeo a 1 decimal, igual que el tablero
    nombres = {}
    for t in m.txt.dropna():
        for parte in t.split('; '):
            mm = re.match(r'(.*) \[(GO:\d+)\]$', parte)
            if mm:
                nombres[mm.group(2)] = mm.group(1)
    m['gos'] = m.ids.fillna('').apply(lambda s: set(x for x in s.split('; ') if x))
    filas = []
    for o, g in m.groupby('organismo'):
        a, b = g[g.muy], g[~g.muy]
        cuenta = {}
        for s in g.gos:
            for t in s:
                cuenta[t] = cuenta.get(t, 0) + 1
        for t, c in cuenta.items():
            if c < MIN_PROTEINAS:
                continue
            x = sum(t in s for s in a.gos)
            y = sum(t in s for s in b.gos)
            _, p = fisher_exact([[x, len(a) - x], [y, len(b) - y]])
            orh = ((x + .5) * (len(b) - y + .5)) / ((len(a) - x + .5) * (y + .5))
            filas.append(dict(org=o, go=t, nombre=nombres.get(t, ''), n_muy=x, n_resto=y,
                              N_muy=len(a), N_resto=len(b), OR=orh, p=p))
    r = pd.DataFrame(filas)
    r['q'] = 1.0
    for o in r.org.unique():
        i = r.org == o
        r.loc[i, 'q'] = bh(r.loc[i, 'p'])
    return r.sort_values(['org', 'p']).reset_index(drop=True)


if __name__ == '__main__':
    met = sys.argv[1] if len(sys.argv) > 1 else 'metricas_proteomas.csv'
    go = sys.argv[2] if len(sys.argv) > 2 else 'funcion/go_uniprot_4proteomas.csv'
    out = sys.argv[3] if len(sys.argv) > 3 else 'funcion/go_enriquecimiento_recalculado.csv'
    r = enriquecer(pd.read_csv(met), pd.read_csv(go))
    r.to_csv(out, index=False)
    print(len(r), 'terminos;', r[r.q < .05].groupby('org').size().to_dict(), 'significativos (q<0,05)')
