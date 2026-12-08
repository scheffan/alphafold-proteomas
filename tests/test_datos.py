import json
import os

import numpy as np
import pandas as pd
import pytest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# modelos en la tabla (el humano incluye fragmentos de proteinas de mas de 2700 aa)
ESPERADOS = {'METJA': 1773, 'ECOLI': 4370, 'YEAST': 6055, 'PLAF7': 5168, 'TRYCC': 19036, 'HUMAN': 23586}
# proteinas distintas (solo fragmento 1)
PROTEINAS = {'METJA': 1773, 'ECOLI': 4370, 'YEAST': 6055, 'PLAF7': 5168, 'TRYCC': 19036, 'HUMAN': 20550}


@pytest.fixture(scope='module')
def met():
    return pd.read_csv(os.path.join(RAIZ, 'metricas_proteomas.csv'))


def test_cantidad_de_proteinas(met):
    assert len(met) == 59988
    assert not met.duplicated(['uniprot', 'fragmento']).any()
    assert met.groupby('organismo').size().to_dict() == ESPERADOS
    completas = met[met.fragmento == 1]
    assert len(completas) == 56952 and completas.uniprot.is_unique
    assert completas.groupby('organismo').size().to_dict() == PROTEINAS


def test_solo_el_humano_tiene_fragmentos(met):
    assert set(met[met.fragmento > 1].organismo) == {'HUMAN'}


def test_rangos_validos(met):
    assert met.plddt_mean.between(0, 100).all()
    assert (met.n_res > 0).all() and (met.rg > 0).all()
    bandas = met[['pct_lt50', 'pct_50_70', 'pct_70_90', 'pct_gt90']].sum(axis=1)
    assert np.allclose(bandas, 100, atol=0.2)


def test_tabla_combinada_igual_a_las_de_cada_organismo(met):
    partes = pd.concat([pd.read_csv(os.path.join(RAIZ, f'metricas_{o}.csv')) for o in ESPERADOS])
    assert len(partes) == len(met)
    assert set(zip(partes.uniprot, partes.fragmento)) == set(zip(met.uniprot, met.fragmento))


def test_cifras_del_readme_salen_del_analisis():
    R = json.load(open(os.path.join(RAIZ, 'resultados', 'resultados_analisis.json'), encoding='utf-8'))
    media = {o: v['media'] for o, v in R['p1_desorden']['por_organismo'].items()}
    esperado = {'METJA': 3.6, 'ECOLI': 3.1, 'YEAST': 18.8, 'PLAF7': 33.0, 'TRYCC': 26.1, 'HUMAN': 22.7}
    for o, v in esperado.items():
        assert round(media[o], 1) == v
        assert f'{v:.1f}'.replace('.', ',') + '%' in open(os.path.join(RAIZ, 'README.md'), encoding='utf-8').read()
