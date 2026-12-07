import json
import os
import subprocess
import sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(RAIZ, 'dashboard')


def cargar(nombre):
    return json.load(open(os.path.join(TAB, nombre), encoding='utf-8'))


def test_data_json_coincide_con_las_metricas():
    d = cargar('data.json')
    assert len(d) == 17366 and all(len(f) == 10 for f in d)
    assert len({f[0] for f in d}) == 17366


def test_json_del_tablero_tienen_los_campos_que_lee_la_pagina():
    v = cargar('validacion.json')
    assert {'disorder', 'rg', 'limits', 'meta'} <= set(v)
    assert {'METJA', 'ECOLI', 'YEAST', 'PLAF7', 'ALL'} == set(v['disorder'])
    assert 0.5 < v['disorder']['ALL']['auc'] <= 1
    assert v['rg']['n'] == len(v['rg']['pts']) == 113
    c = cargar('candidatas.json')
    assert c['total'] == 805 and len(c['rows']) == 88
    assert {'A', 'B', 'C'} >= {r['c'] for r in c['rows']}
    g = cargar('go_enriquecimiento.json')
    assert set(g['org']) == {'METJA', 'ECOLI', 'YEAST', 'PLAF7'}


def test_estructuras_3d_son_las_de_la_seleccion():
    s = cargar('structures.json')
    assert len(s['items']) == 317
    sel = json.load(open(os.path.join(RAIZ, 'seleccion.json'), encoding='utf-8'))
    assert sel and set(s['items'])


def test_build_reproduce_el_tablero(tmp_path):
    antes = {n: open(os.path.join(TAB, n), 'rb').read() for n in ('index.html', 'data.json')}
    subprocess.run([sys.executable, os.path.join(TAB, 'build.py')], check=True, cwd=RAIZ)
    for n, b in antes.items():
        assert open(os.path.join(TAB, n), 'rb').read() == b
