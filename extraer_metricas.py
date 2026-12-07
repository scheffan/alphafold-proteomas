"""
Extrae metricas por proteina de los proteomas de AlphaFold DB (.tar con .pdb.gz).

Sin dependencias externas (solo libreria estandar de Python 3.8+).
Uso:  python extraer_metricas.py [carpeta_con_los_tar] [--borrar-tar] [--rehacer]
Por defecto usa la carpeta donde esta este script.
  --borrar-tar : borra cada .tar despues de guardar sus metricas (ahorra espacio).
  --rehacer    : vuelve a procesar aunque ya exista metricas_<ORGANISMO>.csv.
Si ya existe el CSV de un organismo no se lo reprocesa; la tabla combinada se arma
con todos los metricas_<ORGANISMO>.csv de la carpeta.

Para cada proteina calcula (usando solo los carbonos alfa, CA):
  - n_res        : longitud (cantidad de residuos)
  - plddt_mean   : confianza media (pLDDT guardado en la columna B-factor)
  - pct_lt50 / pct_50_70 / pct_70_90 / pct_gt90 : % de residuos por banda de confianza
  - rg           : radio de giro en angstroms, sqrt(media de distancia^2 al centroide)
  - max_dis_run  : racha mas larga de residuos consecutivos con pLDDT < 50
Salida: metricas_<ORGANISMO>.csv por cada .tar y metricas_proteomas.csv combinado.
"""
import csv
import gzip
import math
import os
import re
import sys
import tarfile
import time

NAME_RE = re.compile(r"AF-([A-Z0-9]+)-F(\d+)-model_v(\d+)\.pdb\.gz$")
TAR_RE = re.compile(r"(UP\d+)_(\d+)_([A-Z0-9]+)_v(\d+)\.tar$")
FIELDS = ["proteoma", "organismo", "uniprot", "nombre", "fragmento", "modelo_v",
          "n_res", "plddt_mean", "pct_lt50", "pct_50_70", "pct_70_90", "pct_gt90",
          "rg", "max_dis_run"]


def parse_pdb(text):
    """Devuelve (nombre, lista de (x,y,z,plddt) de los CA)."""
    nombre_partes = []
    en_nombre = False
    ca = []
    for line in text.splitlines():
        if line.startswith("COMPND"):
            body = line[10:].strip()
            if body.startswith("MOLECULE:"):
                en_nombre = True
                nombre_partes.append(body[len("MOLECULE:"):].strip())
            elif en_nombre and not re.match(r"^[A-Z_]+:", body):
                nombre_partes.append(body)
            else:
                en_nombre = False
        elif line.startswith("ATOM") and line[12:16].strip() == "CA":
            ca.append((float(line[30:38]), float(line[38:46]),
                       float(line[46:54]), float(line[60:66])))
    nombre = " ".join(nombre_partes).rstrip(";").strip()
    return nombre, ca


def metricas(ca):
    n = len(ca)
    pl = [a[3] for a in ca]
    cx = sum(a[0] for a in ca) / n
    cy = sum(a[1] for a in ca) / n
    cz = sum(a[2] for a in ca) / n
    rg = math.sqrt(sum((a[0] - cx) ** 2 + (a[1] - cy) ** 2 + (a[2] - cz) ** 2
                       for a in ca) / n)
    racha = max_racha = 0
    for v in pl:
        if v < 50:
            racha += 1
            max_racha = max(max_racha, racha)
        else:
            racha = 0
    pct = lambda cond: round(100.0 * sum(1 for v in pl if cond(v)) / n, 2)
    return {
        "n_res": n,
        "plddt_mean": round(sum(pl) / n, 2),
        "pct_lt50": pct(lambda v: v < 50),
        "pct_50_70": pct(lambda v: 50 <= v < 70),
        "pct_70_90": pct(lambda v: 70 <= v < 90),
        "pct_gt90": pct(lambda v: v >= 90),
        "rg": round(rg, 3),
        "max_dis_run": max_racha,
    }


def procesar_tar(ruta, salida_csv):
    m = TAR_RE.search(os.path.basename(ruta))
    proteoma, organismo = (m.group(1), m.group(3)) if m else ("?", "?")
    filas, errores, t0 = [], 0, time.time()
    with tarfile.open(ruta, "r:") as tar:
        for miembro in tar:
            mm = NAME_RE.search(miembro.name)
            if not mm or not miembro.isfile():
                continue
            try:
                texto = gzip.decompress(tar.extractfile(miembro).read()).decode("ascii", "replace")
                nombre, ca = parse_pdb(texto)
                if not ca:
                    raise ValueError("sin carbonos alfa")
                fila = {"proteoma": proteoma, "organismo": organismo,
                        "uniprot": mm.group(1), "nombre": nombre,
                        "fragmento": int(mm.group(2)), "modelo_v": int(mm.group(3))}
                fila.update(metricas(ca))
                filas.append(fila)
            except Exception as e:  # una proteina rota no debe frenar todo
                errores += 1
                print(f"  ERROR en {miembro.name}: {e}", flush=True)
            if len(filas) % 500 == 0 and filas:
                print(f"  {organismo}: {len(filas)} proteinas ({time.time()-t0:.0f}s)", flush=True)
    with open(salida_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(filas)
    print(f"{organismo}: {len(filas)} proteinas, {errores} errores, {time.time()-t0:.0f}s -> {salida_csv}", flush=True)
    return filas


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    borrar = "--borrar-tar" in sys.argv
    rehacer = "--rehacer" in sys.argv
    carpeta = args[0] if args else os.path.dirname(os.path.abspath(__file__))
    tars = sorted(f for f in os.listdir(carpeta) if TAR_RE.search(f))
    print(f"Carpeta: {carpeta}\nProteomas encontrados: {tars}", flush=True)
    for t in tars:
        org = TAR_RE.search(t).group(3)
        salida = os.path.join(carpeta, f"metricas_{org}.csv")
        if os.path.exists(salida) and not rehacer:
            print(f"{org}: ya existe {os.path.basename(salida)}, no se vuelve a procesar (--rehacer para forzarlo)", flush=True)
        else:
            procesar_tar(os.path.join(carpeta, t), salida)
        if borrar and os.path.exists(salida):
            os.remove(os.path.join(carpeta, t))
            print(f"{org}: se borro {t} (las metricas ya estan guardadas)", flush=True)
    # La tabla combinada se arma con todos los metricas_<ORGANISMO>.csv que haya,
    # asi no se pierden organismos cuyo .tar ya se borro.
    todas = []
    for f in sorted(os.listdir(carpeta)):
        if re.fullmatch(r"metricas_[A-Z0-9]+\.csv", f):
            with open(os.path.join(carpeta, f), newline="", encoding="utf-8") as fh:
                todas += list(csv.DictReader(fh))
    ruta = os.path.join(carpeta, "metricas_proteomas.csv")
    with open(ruta, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(todas)
    print(f"LISTO: {len(todas)} proteinas en total -> {ruta}", flush=True)


if __name__ == "__main__":
    main()
