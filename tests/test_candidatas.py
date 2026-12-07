import os

import pandas as pd
from seleccionar_candidatas import seleccionar

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_las_805_candidatas_se_reproducen():
    met = pd.read_csv(os.path.join(RAIZ, 'metricas_proteomas.csv'))
    nuevas = seleccionar(met)
    guardadas = pd.read_csv(os.path.join(RAIZ, 'candidatas', 'candidatas_uncharacterized_todas.csv'))
    assert len(nuevas) == len(guardadas) == 805
    assert set(nuevas.uniprot) == set(guardadas.uniprot)


def test_criterios_se_cumplen():
    t = pd.read_csv(os.path.join(RAIZ, 'candidatas', 'candidatas_uncharacterized_todas.csv'))
    assert t.nombre.str.contains('uncharacterized', case=False).all()
    assert (t.plddt_mean >= 85).all() and (t.pct_lt50 <= 5).all()
    assert t.n_res.between(80, 800).all() and (t.rg_ratio <= 1.15).all()


def test_top_son_a_lo_sumo_25_por_organismo_y_estan_en_todas():
    top = pd.read_csv(os.path.join(RAIZ, 'candidatas', 'candidatas_uncharacterized_top.csv'))
    todas = pd.read_csv(os.path.join(RAIZ, 'candidatas', 'candidatas_uncharacterized_todas.csv'))
    assert len(top) == 88
    assert top.groupby('organismo').size().max() <= 25
    assert set(top.uniprot) <= set(todas.uniprot)


def test_pistas_de_funcion_completas():
    t = pd.read_csv(os.path.join(RAIZ, 'candidatas', 'candidatas_uncharacterized_todas.csv'))
    assert set(t.pista_cat) <= {'A', 'B', 'C'}
    assert t.pista_cat.value_counts().to_dict() == {'A': 681, 'B': 70, 'C': 54}
