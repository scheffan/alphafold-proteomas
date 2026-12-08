"""
Analisis estadistico de los proteomas de AlphaFold (preguntas 1-3).

Entrada : metricas_proteomas.csv (salida de extraer_metricas.py)
Salida  : resultados_analisis.json y tablas CSV en la carpeta de salida.
Uso     : python analisis_estadistico.py <metricas_proteomas.csv> <carpeta_salida>
Semilla fija (SEED) para que los intervalos bootstrap sean reproducibles.
"""
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

SEED = 20261130
B_MEDIAN = 2000   # remuestreos bootstrap para medianas y proporciones
B_SLOPE = 1000    # remuestreos para pendientes y Spearman
ORDEN = ["METJA", "ECOLI", "YEAST", "PLAF7", "TRYCC", "HUMAN"]
NOMBRES = {"METJA": "M. jannaschii", "ECOLI": "E. coli",
           "YEAST": "S. cerevisiae", "PLAF7": "P. falciparum",
           "TRYCC": "T. cruzi", "HUMAN": "H. sapiens"}
UMBRAL_DESORDEN = 30.0  # una proteina "muy desordenada" tiene >= 30 % de residuos con pLDDT < 50

ORIGINALES = ["METJA", "ECOLI", "YEAST", "PLAF7"]
MAX_THEILSEN = 8000  # el estimador de Theil-Sen compara todos los pares: con mas puntos se usa una muestra al azar

rng = np.random.default_rng(SEED)
# Los organismos agregados despues usan otros generadores, asi las cifras de los cuatro originales no cambian.
rng_nuevos = np.random.default_rng(SEED + 1)
rng_muestra = np.random.default_rng(SEED + 2)


def gen(o):
    return rng if o in ORIGINALES else rng_nuevos


def boot_ci(x, fn, B, alpha=0.05, g=None):
    g = g or rng
    x = np.asarray(x)
    n = len(x)
    est = np.array([fn(x[g.integers(0, n, n)]) for _ in range(B)])
    return [float(np.percentile(est, 100 * alpha / 2)), float(np.percentile(est, 100 * (1 - alpha / 2)))]


def wilson(k, n, z=1.959964):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [float(c - h), float(c + h)]


def holm(pvals):
    m = len(pvals)
    orden = np.argsort(pvals)
    ajust = np.empty(m)
    previo = 0.0
    for rango, i in enumerate(orden):
        previo = max(previo, (m - rango) * pvals[i])
        ajust[i] = min(1.0, previo)
    return ajust


def pregunta1(df):
    res = {"por_organismo": {}, "kruskal_wallis": {}, "pares": []}
    for o in ORDEN:
        x = df.loc[df.organismo == o, "pct_lt50"].to_numpy()
        k = int((x >= UMBRAL_DESORDEN).sum())
        res["por_organismo"][o] = {
            "n": int(len(x)),
            "media": float(x.mean()),
            "mediana": float(np.median(x)),
            "mediana_ic95": boot_ci(x, np.median, B_MEDIAN, g=gen(o)),
            "media_ic95": boot_ci(x, np.mean, B_MEDIAN, g=gen(o)),
            "prop_muy_desordenadas": k / len(x),
            "prop_muy_desordenadas_ic95": wilson(k, len(x)),
        }
    grupos = [df.loc[df.organismo == o, "pct_lt50"].to_numpy() for o in ORDEN]
    h, p = stats.kruskal(*grupos)
    res["kruskal_wallis"] = {"H": float(h), "p": float(p), "gl": len(ORDEN) - 1}
    filas = []
    for a, b in itertools.combinations(ORDEN, 2):
        xa = df.loc[df.organismo == a, "pct_lt50"].to_numpy()
        xb = df.loc[df.organismo == b, "pct_lt50"].to_numpy()
        u, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
        delta = 2 * u / (len(xa) * len(xb)) - 1  # P(a>b) - P(a<b)
        filas.append({"a": a, "b": b, "U": float(u), "p": float(p), "cliff_delta_a_vs_b": float(delta)})
    aj = holm([f["p"] for f in filas])
    for f, pa in zip(filas, aj):
        f["p_holm"] = float(pa)
    res["pares"] = filas
    return res


def ols_slope(lx, ly):
    return float(np.polyfit(lx, ly, 1)[0])


def pregunta2(df):
    """Rg ~ N^b en log-log. Se prueban variantes para ver que mueve el exponente."""
    # Filtros de calidad: (pLDDT medio minimo, % maximo de residuos con pLDDT<50)
    # "ordenadas" = pLDDT medio > 70 y menos de 10 % de residuos desordenados.
    variantes = []
    for (plddt_min, dis_max) in ((None, None), (70, None), (80, None), (70, 10.0)):
        for (lmin, lmax) in ((50, None), (50, 500), (100, 500)):
            variantes.append((plddt_min, dis_max, lmin, lmax))
    filas = []
    for o in ORDEN:
        d0 = df[df.organismo == o]
        for plddt_min, dis_max, lmin, lmax in variantes:
            d = d0[d0.n_res >= lmin]
            if lmax is not None:
                d = d[d.n_res <= lmax]
            if plddt_min is not None:
                d = d[d.plddt_mean > plddt_min]
            if dis_max is not None:
                d = d[d.pct_lt50 < dis_max]
            lx, ly = np.log(d.n_res.to_numpy(float)), np.log(d.rg.to_numpy(float))
            n = len(d)
            b_ols = ols_slope(lx, ly)
            idx = gen(o).integers(0, n, (B_SLOPE, n))
            bs = np.array([ols_slope(lx[i], ly[i]) for i in idx])
            if n > MAX_THEILSEN:
                k = np.sort(rng_muestra.choice(n, MAX_THEILSEN, replace=False))
                ts = stats.theilslopes(ly[k], lx[k], alpha=0.95)
            else:
                ts = stats.theilslopes(ly, lx, alpha=0.95)
            filas.append({
                "organismo": o, "plddt_min": plddt_min, "desorden_max": dis_max, "n_min": lmin, "n_max": lmax, "n_prot": int(n),
                "b_ols": b_ols, "b_ols_ic95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                "theilsen_n": int(min(n, MAX_THEILSEN)), "b_theilsen": float(ts.slope), "b_theilsen_ic95": [float(ts.low_slope), float(ts.high_slope)],
                "r2": float(np.corrcoef(lx, ly)[0, 1] ** 2),
            })
    # Todos los organismos juntos, variante principal (pLDDT>70, N>=50)
    d = df[(df.n_res >= 50) & (df.plddt_mean > 70)]
    lx, ly = np.log(d.n_res.to_numpy(float)), np.log(d.rg.to_numpy(float))
    conjunto = {"n_prot": int(len(d)), "b_ols": ols_slope(lx, ly)}
    return {"variantes": filas, "conjunto_pLDDT70_N50": conjunto}


def spearman_ic(x, y, B, g=None):
    g = g or rng
    x, y = np.asarray(x, float), np.asarray(y, float)
    rho = float(stats.spearmanr(x, y).statistic)
    n = len(x)
    est = []
    for _ in range(B):
        i = g.integers(0, n, n)
        est.append(stats.spearmanr(x[i], y[i]).statistic)
    return rho, [float(np.percentile(est, 2.5)), float(np.percentile(est, 97.5))]


def pregunta3(df):
    res = {}
    for o in ORDEN:
        d = df[df.organismo == o]
        r1, ic1 = spearman_ic(d.n_res, d.plddt_mean, B_SLOPE, gen(o))
        r2, ic2 = spearman_ic(d.n_res, d.pct_lt50, B_SLOPE, gen(o))
        res[o] = {"n": int(len(d)),
                  "longitud_vs_plddt_media": {"rho": r1, "ic95": ic1},
                  "longitud_vs_pct_desorden": {"rho": r2, "ic95": ic2}}
    return res


def main():
    ruta, salida = sys.argv[1], sys.argv[2]
    os.makedirs(salida, exist_ok=True)
    df = pd.read_csv(ruta)
    # Una fila por proteina: se descartan los fragmentos (F2, F3...) de las proteinas de mas de 2700 aa (solo el humano los tiene).
    df = df[df.fragmento == 1].copy()
    assert set(ORDEN) == set(df.organismo.unique()), "organismos inesperados"
    out = {"semilla": SEED, "n_total": int(len(df)),
           "p1_desorden": pregunta1(df), "p2_escala": pregunta2(df), "p3_longitud_confianza": pregunta3(df)}
    with open(os.path.join(salida, "resultados_analisis.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    pd.DataFrame(out["p2_escala"]["variantes"]).to_csv(os.path.join(salida, "escala_variantes.csv"), index=False)
    pd.DataFrame(out["p1_desorden"]["pares"]).to_csv(os.path.join(salida, "desorden_pares.csv"), index=False)
    print("listo:", salida)


if __name__ == "__main__":
    main()
