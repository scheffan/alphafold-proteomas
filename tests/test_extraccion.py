import csv
import gzip
import io
import os
import subprocess
import sys
import tarfile

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def pdb(nombre, plddts):
    lineas = [f"COMPND    MOLECULE: {nombre};"]
    for i, p in enumerate(plddts, 1):
        lineas.append("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           C" % (i, i, i * 3.8, 0.0, 0.0, p))
    return ("\n".join(lineas) + "\nEND\n").encode()


def hacer_tar(carpeta, proteoma, organismo, proteinas):
    ruta = os.path.join(carpeta, f"{proteoma}_1_{organismo}_v6.tar")
    with tarfile.open(ruta, "w") as t:
        for acc, nombre, pl in proteinas:
            datos = gzip.compress(pdb(nombre, pl))
            ti = tarfile.TarInfo(f"AF-{acc}-F1-model_v6.pdb.gz")
            ti.size = len(datos)
            t.addfile(ti, io.BytesIO(datos))
    return ruta


def correr(carpeta, *extra):
    subprocess.run([sys.executable, os.path.join(RAIZ, 'extraer_metricas.py'), str(carpeta), *extra], check=True, capture_output=True)


def leer(ruta):
    return list(csv.DictReader(open(ruta, newline='', encoding='utf-8')))


def test_extrae_metricas_y_arma_tabla_combinada(tmp_path):
    hacer_tar(tmp_path, 'UP1', 'AAA', [('P00001', 'PROTEINA UNO', [90, 95, 40, 30]), ('P00002', 'OTRA', [60, 80, 99])])
    correr(tmp_path)
    f = {r['uniprot']: r for r in leer(tmp_path / 'metricas_AAA.csv')}
    assert f['P00001']['n_res'] == '4' and f['P00001']['pct_lt50'] == '50.0' and f['P00001']['max_dis_run'] == '2'
    assert f['P00001']['nombre'] == 'PROTEINA UNO' and f['P00002']['pct_gt90'] == '33.33'
    assert len(leer(tmp_path / 'metricas_proteomas.csv')) == 2


def test_borrar_tar_y_no_perder_organismos_anteriores(tmp_path):
    t1 = hacer_tar(tmp_path, 'UP1', 'AAA', [('P00001', 'UNO', [90, 95, 40, 30])])
    correr(tmp_path, '--borrar-tar')
    assert not os.path.exists(t1) and os.path.exists(tmp_path / 'metricas_AAA.csv')
    hacer_tar(tmp_path, 'UP2', 'BBB', [('Q00001', 'DOS', [70, 75, 80])])
    correr(tmp_path, '--borrar-tar')
    assert {r['organismo'] for r in leer(tmp_path / 'metricas_proteomas.csv')} == {'AAA', 'BBB'}
    assert not [x for x in os.listdir(tmp_path) if x.endswith('.tar')]


def test_no_reprocesa_si_ya_existe_el_csv(tmp_path):
    hacer_tar(tmp_path, 'UP1', 'AAA', [('P00001', 'UNO', [90, 95, 40, 30])])
    correr(tmp_path)
    antes = (tmp_path / 'metricas_AAA.csv').read_bytes()
    hacer_tar(tmp_path, 'UP1', 'AAA', [('P99999', 'DISTINTA', [10, 20])])
    correr(tmp_path)
    assert (tmp_path / 'metricas_AAA.csv').read_bytes() == antes
    correr(tmp_path, '--rehacer')
    assert [r['uniprot'] for r in leer(tmp_path / 'metricas_AAA.csv')] == ['P99999']
