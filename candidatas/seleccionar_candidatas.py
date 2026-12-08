"""Selecciona las proteinas "uncharacterized" de alta confianza y forma compacta.

Uso (desde la raiz del repositorio):
    python candidatas/seleccionar_candidatas.py [metricas_proteomas.csv] [salida.csv]

Criterios (los mismos del tablero): nombre con "uncharacterized", pLDDT medio >= 85,
5% o menos de residuos con pLDDT < 50, entre 80 y 800 residuos, y radio de giro a lo
sumo 15% mayor que el esperado para una proteina compacta de ese organismo. El esperado
sale de un ajuste log-log del radio de giro contra la longitud, hecho con las proteinas
bien plegadas del propio organismo (pLDDT medio > 70, menos de 10% de desorden, 50 o mas
residuos). Se excluyen los fragmentos.
"""
import sys
import numpy as np
import pandas as pd

# Las pistas de funcion (InterPro) y GO se bajaron solo para estos cuatro proteomas.
ORIGINALES = ['METJA', 'ECOLI', 'YEAST', 'PLAF7']


def seleccionar(df, organismos=ORIGINALES):
    df = df[(df.fragmento == 1) & df.organismo.isin(organismos)].copy()
    df['unc'] = df.nombre.str.contains(r'uncharacteri[sz]ed', case=False, regex=True)
    for _, g in df.groupby('organismo'):
        h = g[(g.plddt_mean > 70) & (g.pct_lt50 < 10) & (g.n_res >= 50)]
        b, a = np.polyfit(np.log10(h.n_res), np.log10(h.rg), 1)
        df.loc[g.index, 'rg_ratio'] = g.rg / 10 ** (a + b * np.log10(g.n_res))
    crit = (df.unc & (df.plddt_mean >= 85) & (df.pct_lt50 <= 5)
            & df.n_res.between(80, 800) & (df.rg_ratio <= 1.15))
    cand = df[crit].sort_values('plddt_mean', ascending=False).copy()
    cand['url_alphafold'] = 'https://alphafold.ebi.ac.uk/entry/' + cand.uniprot
    cand['url_uniprot'] = 'https://www.uniprot.org/uniprotkb/' + cand.uniprot + '/entry'
    cols = ['organismo', 'uniprot', 'nombre', 'n_res', 'plddt_mean', 'pct_gt90', 'pct_lt50',
            'rg', 'rg_ratio', 'url_alphafold', 'url_uniprot']
    return cand[cols].round(3)


if __name__ == '__main__':
    entrada = sys.argv[1] if len(sys.argv) > 1 else 'metricas_proteomas.csv'
    salida = sys.argv[2] if len(sys.argv) > 2 else 'candidatas/candidatas_recalculadas.csv'
    c = seleccionar(pd.read_csv(entrada))
    c.to_csv(salida, index=False)
    print(len(c), 'candidatas;', c.groupby('organismo').size().to_dict())
