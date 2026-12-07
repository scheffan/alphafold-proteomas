"""Genera una copia de index.html que solo tiene el estilo "intermedio" (oscuro).

Uso (desde la raiz del repositorio): python dashboard/solo_intermedio.py entrada.html salida.html
Es la version que se publica en GitHub Pages: sin los botones de estilo ni de fondo, y sin
leer el estilo guardado en el navegador ni en la direccion (#sobrio, #llamativo).
El tablero completo, con los tres estilos, sigue en dashboard/index.html.
"""
import sys

ENTRADA = sys.argv[1] if len(sys.argv) > 1 else 'dashboard/index.html'
SALIDA = sys.argv[2] if len(sys.argv) > 2 else '_site/index.html'

h = open(ENTRADA, encoding='utf-8').read()


def cambiar(viejo, nuevo):
    global h
    assert h.count(viejo) == 1, viejo[:60]
    h = h.replace(viejo, nuevo)


cambiar("if(h0==='sobrio'||h0==='llamativo'||h0==='intermedio')s0=h0;else{try{s0=localStorage.getItem('af-style2');}catch(e){}}",
        "s0='intermedio';")
cambiar("var m0=null;try{m0=localStorage.getItem('af-mode');}catch(e){}", "var m0='dark';")
cambiar("window.addEventListener('hashchange',function(){var h=location.hash.replace('#','');if(h==='sobrio'||h==='llamativo'||h==='intermedio')setStyle(h,true);});", "")
cambiar("</style>", ".ctls{display:none}</style>") if h.count("</style>") == 1 else cambiar("</head>", "<style>.ctls{display:none}</style></head>")
open(SALIDA, 'w', encoding='utf-8').write(h)
print('escrito', SALIDA)
