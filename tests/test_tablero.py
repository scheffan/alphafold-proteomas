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
    assert len(d) == 56952 and all(len(f) == 10 for f in d)
    assert len({f[0] for f in d}) == 56952
    assert {f[1] for f in d} == {'METJA', 'ECOLI', 'YEAST', 'PLAF7', 'TRYCC', 'HUMAN'}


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
    sel = json.load(open(os.path.join(RAIZ, 'seleccion.json'), encoding='utf-8'))
    assert len(s['items']) == 477 == sum(len(v) for v in sel.values())
    assert set(s['items']) == {u for v in sel.values() for u in v}
    assert {v['o'] for v in s['items'].values()} == {'METJA', 'ECOLI', 'YEAST', 'PLAF7', 'TRYCC', 'HUMAN'}
    for v in s['items'].values():
        assert len(v['c']) == 3 * len(v['p'])


def test_build_reproduce_el_tablero(tmp_path):
    antes = {n: open(os.path.join(TAB, n), 'rb').read() for n in ('index.html', 'data.json')}
    subprocess.run([sys.executable, os.path.join(TAB, 'build.py')], check=True, cwd=RAIZ)
    for n, b in antes.items():
        assert open(os.path.join(TAB, n), 'rb').read() == b


def test_version_de_github_pages_solo_tiene_el_estilo_intermedio(tmp_path):
    salida = tmp_path / 'index.html'
    subprocess.run([sys.executable, os.path.join(TAB, 'solo_intermedio.py'), os.path.join(TAB, 'index.html'), str(salida)],
                   check=True, cwd=RAIZ)
    h = salida.read_text(encoding='utf-8')
    assert "s0='intermedio';" in h and "localStorage.getItem('af-style2')" not in h
    assert "h==='sobrio'" not in h and 'openFromHash' in h and '.ctls{display:none}' in h


def test_tablero_tiene_enlaces_directos_comparacion_y_exportar():
    h = open(os.path.join(RAIZ, "dashboard", "index.html"), encoding="utf-8").read()
    for ident in ("b-cmp", "sel3d2", "cv3d2", "same-scale", "b-link", "dl-csv", "dl-bars", "dl-bands", "dl-3d"):
        assert 'id="%s"' % ident in h, ident
    assert "function openFromHash" in h and "function exportCsv" in h and "function composePng" in h
