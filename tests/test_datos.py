import json
import os

import numpy as np
import pandas as pd
import pytest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ESPERADOS = {'METJA': 1773, 'ECOLI': 4370, 'YEAST': 6055, 'PLAF7': 5168}


@pytest.fixture(scope='module')
def met():
    return pd.read_csv(os.path.join(RAIZ, 'metricas_proteomas.csv'))


def test_cantidad_de_proteinas(met):
    assert len(met) == 17366
    assert met.uniprot.is_unique
    assert met.groupby('organismo').size().to_dict() == ESPERADOS


def test_rangos_validos(met):
    assert met.plddt_mean.between(0, 100).all()
    assert (met.n_res > 0).all() and (met.rg > 0).all()
    bandas = met[['pct_lt50', 'pct_50_70', 'pct_70_90', 'pct_gt90']].sum(axis=1)
    assert np.allclose(bandas, 100, atol=0.2)


def test_tabla_combinada_igual_a_las_de_cada_organismo(met):
    partes = pd.concat([pd.read_csv(os.path.join(RAIZ, f'metricas_{o}.csv')) for o in ESPERADOS])
    assert len(partes) == len(met)
    assert set(partes.uniprot) == set(met.uniprot)


def test_cifras_del_readme_salen_del_analisis():
    R = json.load(open(os.path.join(RAIZ, 'resultados', 'resultados_analisis.json'), encoding='utf-8'))
    media = {o: v['media'] for o, v in R['p1_desorden']['por_organismo'].items()}
    esperado = {'METJA': 3.6, 'ECOLI': 3.1, 'YEAST': 18.8, 'PLAF7': 33.0}
    for o, v in esperado.items():
        assert round(media[o], 1) == v
        assert f'{v:.1f}'.replace('.', ',') + '%' in open(os.path.join(RAIZ, 'README.md'), encoding='utf-8').read()
