"""
Extrae los carbonos alfa (Calpha) y el pLDDT de una seleccion de proteinas de los .tar de AlphaFold DB
y los guarda en structures.json, para el visor 3D del tablero.

Sin dependencias externas (solo biblioteca estandar de Python 3.8+).
Uso: python extraer_estructuras.py [carpeta]   (por defecto, la carpeta de este script)
Lee   : seleccion.json   {"ECOLI": ["P0AA25", ...], ...}
Escribe: structures.json {"v":1, "items": {"P0AA25": {"o":"ECOLI","c":[x,y,z,...],"p":[...]}}}
Las coordenadas se centran en el centroide y se guardan en decimas de angstrom (enteros).
"""
import gzip
import json
import os
import re
import sys
import tarfile

NAME_RE = re.compile(r"AF-([A-Z0-9]+)-F1-model_v\d+\.pdb\.gz$")
TAR_RE = re.compile(r"UP\d+_\d+_([A-Z0-9]+)_v\d+\.tar$")


def calpha(texto):
    xyz, pl = [], []
    for linea in texto.splitlines():
        if linea.startswith("ATOM") and linea[12:16].strip() == "CA":
            xyz.append((float(linea[30:38]), float(linea[38:46]), float(linea[46:54])))
            pl.append(float(linea[60:66]))
    return xyz, pl


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    sel = json.load(open(os.path.join(carpeta, "seleccion.json"), encoding="utf-8"))
    items, faltan = {}, []
    for f in sorted(os.listdir(carpeta)):
        m = TAR_RE.search(f)
        if not m or m.group(1) not in sel:
            continue
        org = m.group(1)
        quiero = set(sel[org])
        print(f"{org}: buscando {len(quiero)} proteinas en {f}", flush=True)
        hallados = set()
        with tarfile.open(os.path.join(carpeta, f), "r:") as tar:
            for miembro in tar:
                mm = NAME_RE.search(miembro.name)
                if not mm or mm.group(1) not in quiero or not miembro.isfile():
                    continue
                acc = mm.group(1)
                texto = gzip.decompress(tar.extractfile(miembro).read()).decode("ascii", "replace")
                xyz, pl = calpha(texto)
                n = len(xyz)
                cx, cy, cz = (sum(p[i] for p in xyz) / n for i in range(3))
                c = []
                for (x, y, z) in xyz:
                    c += [round((x - cx) * 10), round((y - cy) * 10), round((z - cz) * 10)]
                items[acc] = {"o": org, "c": c, "p": [round(v) for v in pl]}
                hallados.add(acc)
                if len(hallados) == len(quiero):
                    break
        perdidos = sorted(quiero - hallados)
        faltan += perdidos
        print(f"  {org}: {len(hallados)} extraidas, {len(perdidos)} no encontradas", flush=True)
    salida = os.path.join(carpeta, "structures.json")
    with open(salida, "w", encoding="utf-8") as fh:
        fh.write('{"v":1,"items":{\n')
        fh.write(",\n".join(json.dumps(k, ensure_ascii=False) + ":" + json.dumps(v, separators=(",", ":")) for k, v in items.items()))
        fh.write("\n}}\n")
    print(f"LISTO: {len(items)} estructuras -> {salida}; no encontradas: {faltan}", flush=True)


if __name__ == "__main__":
    main()
