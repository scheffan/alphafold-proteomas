import os

import numpy as np
import pandas as pd
from enriquecimiento_go import bh, enriquecer

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_bh_conocido():
    q = bh([0.01, 0.04, 0.03, 0.005])
    assert np.allclose(q, [0.02, 0.04, 0.04, 0.02])
    assert (q <= 1).all() and (q >= np.array([0.01, 0.04, 0.03, 0.005])).all()


def test_el_enriquecimiento_se_reproduce():
    met = pd.read_csv(os.path.join(RAIZ, 'metricas_proteomas.csv'))
    go = pd.read_csv(os.path.join(RAIZ, 'funcion', 'go_uniprot_4proteomas.csv'))
    nuevo = enriquecer(met, go).sort_values(['org', 'go']).reset_index(drop=True)
    guardado = pd.read_csv(os.path.join(RAIZ, 'funcion', 'go_enriquecimiento_desordenadas.csv'))
    guardado = guardado.sort_values(['org', 'go']).reset_index(drop=True)
    assert (nuevo.go == guardado.go).all()
    assert np.allclose(nuevo.q, guardado.q) and np.allclose(nuevo.OR, guardado.OR)
    sig = nuevo[nuevo.q < 0.05].groupby('org').size().to_dict()
    assert sig == {'PLAF7': 41, 'YEAST': 173}
