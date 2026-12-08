"""Reconstruye dashboard/data.json y dashboard/index.html.

Uso (desde la raiz del repositorio): python dashboard/build.py
Lee metricas_proteomas.csv y resultados/resultados_analisis.json, e inyecta las cifras en la plantilla.
"""
import csv, json, os
AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
R = json.load(open(os.path.join(RAIZ, 'resultados', 'resultados_analisis.json'), encoding='utf-8'))
rows = list(csv.DictReader(open(os.path.join(RAIZ, 'metricas_proteomas.csv'), encoding='utf-8')))
rows = [r for r in rows if r['fragmento'] == '1']  # una fila por proteina (sin fragmentos)
recs = []
for r in rows:
    recs.append([r['uniprot'], r['organismo'], int(r['n_res']), round(float(r['plddt_mean']), 1),
                 round(float(r['pct_lt50']), 1), round(float(r['pct_50_70']), 1), round(float(r['pct_70_90']), 1),
                 round(float(r['pct_gt90']), 1), round(float(r['rg']), 1), r['nombre']])
with open(os.path.join(AQUI, 'data.json'), 'w', encoding='utf-8') as f:
    f.write('[\n' + ',\n'.join(json.dumps(x, ensure_ascii=False, separators=(',', ':')) for x in recs) + '\n]\n')
p1, p2, p3 = R['p1_desorden'], R['p2_escala'], R['p3_longitud_confianza']
S = {}
for o, v in p1['por_organismo'].items():
    main = [x for x in p2['variantes'] if x['organismo'] == o and x['plddt_min'] == 70 and x['desorden_max'] is None and x['n_min'] == 50 and x['n_max'] is None][0]
    S[o] = {'n': v['n'], 'media': v['media'], 'media_ic': v['media_ic95'], 'mediana': v['mediana'], 'mediana_ic': v['mediana_ic95'],
            'prop': v['prop_muy_desordenadas'], 'prop_ic': v['prop_muy_desordenadas_ic95'],
            'rho_d': {'rho': p3[o]['longitud_vs_pct_desorden']['rho'], 'ic': p3[o]['longitud_vs_pct_desorden']['ic95']},
            'ts': {'b': main['b_theilsen'], 'ic': main['b_theilsen_ic95'], 'nprot': main['n_prot']}}
html = open(os.path.join(AQUI, 'index.template.html'), encoding='utf-8').read()
assert '/*STATS*/null' in html
html = html.replace('/*STATS*/null', json.dumps(S, separators=(',', ':')))
open(os.path.join(AQUI, 'index.html'), 'w', encoding='utf-8').write(html)
print(len(recs), 'registros;', round(len(open(os.path.join(AQUI, 'data.json')).read())/1e6, 2), 'MB data.json')
