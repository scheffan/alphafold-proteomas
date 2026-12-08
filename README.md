# Proteomas de AlphaFold: ¿cuánto desorden y qué tamaño tienen las proteínas de seis organismos?

Análisis exploratorio de **56.952 estructuras predichas por AlphaFold** (modelo v6) de seis proteomas completos: una arquea, una bacteria, una levadura, los parásitos de la malaria y del mal de Chagas, y el ser humano. Para cada proteína se calcularon la confianza de la predicción, la fracción de residuos desordenados y el radio de giro, y se respondieron tres preguntas con estadística explícita (intervalos de confianza, tamaños de efecto, correcciones por comparaciones múltiples).

> **Alcance.** Es un ejercicio de análisis de datos sobre predicciones públicas, no un descubrimiento. Las estructuras de AlphaFold son *modelos computacionales*, no mediciones experimentales. Los términos técnicos están definidos en el [glosario](#glosario).

## Contenido
1. [Resumen de resultados](#resumen-de-resultados)
2. [Datos](#datos)
3. [Métodos](#métodos)
4. [Resultados](#resultados)
5. [Extensiones: tablero, validación, candidatas y funciones](#extensiones-tablero-validación-candidatas-y-funciones)
6. [Limitaciones](#limitaciones)
7. [Cómo reproducirlo](#cómo-reproducirlo)
8. [Estructura del repositorio](#estructura-del-repositorio)
9. [Glosario](#glosario)
10. [Referencias y licencia](#referencias-y-licencia)

## Resumen de resultados

1. **Desorden.** La fracción de residuos con confianza muy baja (pLDDT < 50) es de 3,6% (media) en *M. jannaschii*, 3,1% en *E. coli*, 18,8% en *S. cerevisiae*, 22,7% en *H. sapiens*, 26,1% en *T. cruzi* y 33,0% en *P. falciparum*. Los cuatro eucariotas se separan de los dos procariotas con tamaños de efecto grandes (|δ| entre 0,62 y 0,79). La arquea y la bacteria difieren muy poco entre sí, y el humano queda por debajo de los dos parásitos protistas, de modo que **no hay un gradiente creciente con la "complejidad"**, sino un salto procariota-eucariota con los protistas parásitos en el extremo alto.
2. **Escala del tamaño.** El radio de giro crece con la longitud de la proteína con un exponente que, con una regresión robusta, queda entre 0,29 y 0,34 según el organismo (variante principal) (para comparar, 1/3 corresponde a un objeto compacto). El valor depende bastante del método, el filtro y el rango de longitudes, así que se informa el rango y no un único número.
3. **Longitud y confianza.** En *P. falciparum* las proteínas largas tienen claramente más desorden (ρ de Spearman = 0,62 entre longitud y % de desorden); en el humano la relación es moderada (0,36), en *T. cruzi* y la levadura es más débil (0,18 y 0,28) y en la bacteria y la arquea es muy débil.

Con solo seis organismos (dos procariotas y cuatro eucariotas) estos resultados describen **estos proteomas**; no alcanzan para afirmar leyes generales sobre procariotas y eucariotas (ver [Limitaciones](#limitaciones)).

## Datos

Fuente: [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk/download) (EMBL-EBI y Google DeepMind), descarga masiva de proteomas de referencia, modelo **v6**. Los cuatro primeros se descargaron el 30-nov-2026 y *T. cruzi* y el humano el 7-dic-2026. Licencia de los datos: CC-BY-4.0.

| Organismo | Grupo | Archivo | Proteínas analizadas |
|---|---|---|---|
| *M. jannaschii* | arquea | `UP000000805_243232_METJA_v6.tar` | 1.773 |
| *E. coli* | bacteria | `UP000000625_83333_ECOLI_v6.tar` | 4.370 |
| *S. cerevisiae* | eucariota (levadura) | `UP000002311_559292_YEAST_v6.tar` | 6.055 |
| *P. falciparum* | eucariota (parásito) | `UP000001450_36329_PLAF7_v6.tar` | 5.168 |
| *T. cruzi* (CL Brener) | eucariota (parásito) | `UP000002296_353153_TRYCC_v6.tar` | 19.036 |
| *H. sapiens* | eucariota (humano) | `UP000005640_9606_HUMAN_v6.tar` | 20.550 |
| **Total** | | | **56.952** |

Cada archivo trae, por proteína, un modelo en formato PDB y otro en mmCIF. En cinco de los seis proteomas todos los modelos son completos. El archivo humano trae 23.586 modelos: AlphaFold parte las proteínas de más de 2.700 aminoácidos en fragmentos de 1.400 aminoácidos que se solapan (F1, F2…), así que 3.036 modelos son fragmentos de 215 proteínas gigantes. `metricas_proteomas.csv` conserva todos los modelos (59.988 filas), pero el análisis y el tablero cuentan una sola fila por proteína (`fragmento` = 1), es decir, 20.550 en el humano. Los `.tar` pesan en total unos 10,8 GB (2,9 GB los cuatro primeros, 3,0 GB *T. cruzi* y 4,9 GB el humano) y **no se incluyen** en el repositorio; los dos últimos se borraron apenas se extrajeron las métricas. Para los cinetoplástidos (*T. cruzi* es uno), AlphaFold DB pide citar además a Wheeler (2021); no se verificó si todos los modelos de este proteoma provienen de ese conjunto.

## Métodos

### 1. Extracción de métricas por proteína (`extraer_metricas.py`)

El script lee cada archivo `.pdb.gz` directamente del `.tar` y, usando solo los **carbonos alfa** (Cα) de cada residuo, calcula:

| Columna | Qué es |
|---|---|
| `n_res` | longitud: cantidad de residuos |
| `plddt_mean` | confianza media de la predicción (el pLDDT de cada residuo está guardado en la columna B-factor del PDB) |
| `pct_lt50`, `pct_50_70`, `pct_70_90`, `pct_gt90` | porcentaje de residuos en cada banda de pLDDT |
| `rg` | radio de giro en ångströms: raíz de la media de las distancias al cuadrado de cada Cα al centroide de la proteína |
| `max_dis_run` | racha más larga de residuos consecutivos con pLDDT < 50 |

**Definiciones operativas** (importantes para interpretar todo lo demás):
- *Residuo desordenado* = residuo con pLDDT < 50. El pLDDT bajo **se asocia** a regiones sin estructura fija, pero no es una medición directa del desorden.
- *Proteína muy desordenada* = al menos 30% de sus residuos con pLDDT < 50.

### 2. Análisis estadístico (`analisis_estadistico.py`)

Semilla fija; intervalos bootstrap con 2.000 remuestreos (medianas, medias) o 1.000 (pendientes y correlaciones). *T. cruzi* y el humano usan generadores aleatorios propios, de modo que las cifras de los cuatro primeros organismos son idénticas a las del análisis original.

- **Pregunta 1, desorden por organismo.** Los datos son muy asimétricos (muchas proteínas casi sin desorden y unas pocas con muchísimo), por eso se usan pruebas que no asumen distribución normal: Kruskal-Wallis para los seis organismos y Mann-Whitney para los 15 pares, con corrección de Holm. Como con miles de proteínas el p-valor es diminuto casi siempre, el resultado principal es el **tamaño de efecto** (delta de Cliff). Se informan además la mediana y la media con IC 95% por bootstrap y la proporción de proteínas muy desordenadas con IC de Wilson.
- **Pregunta 2, escala del tamaño.** Se ajusta log(Rg) = a + b·log(N) por mínimos cuadrados (OLS, con IC bootstrap) y por regresión de Theil-Sen (robusta a valores extremos). Cuando hay más de 8.000 proteínas, el Theil-Sen se calcula sobre una muestra al azar de 8.000 (afecta a *T. cruzi* y al humano). La variante principal usa proteínas de 50 residuos o más y pLDDT medio > 70. Para ver cuánto depende el exponente de las decisiones del análisis, se repite con 12 variantes por organismo (3 filtros de calidad × 3 rangos de longitud, más un filtro de proteínas "ordenadas": pLDDT medio > 70 y menos de 10% de residuos desordenados).
- **Pregunta 3, longitud y confianza.** Correlación de Spearman con IC bootstrap, entre longitud y pLDDT medio, y entre longitud y % de desorden.

## Resultados

### Pregunta 1: ¿cuánto desorden tiene cada proteoma?

| Organismo | n | % desordenado, mediana [IC 95%] | % desordenado, media [IC 95%] | Proteínas muy desordenadas [IC 95%] |
|---|---|---|---|---|
| *M. jannaschii* | 1.773 | 0,52 [0,41; 0,64] | 3,64 [3,21; 4,08] | 2,8% [2,1; 3,6] |
| *E. coli* | 4.370 | 0,89 [0,80; 0,97] | 3,08 [2,87; 3,29] | 1,2% [0,9; 1,6] |
| *S. cerevisiae* | 6.055 | 11,92 [11,31; 12,42] | 18,79 [18,30; 19,31] | 22,9% [21,9; 24,0] |
| *P. falciparum* | 5.168 | 27,34 [26,52; 28,51] | 32,97 [32,26; 33,70] | 47,1% [45,7; 48,5] |
| *T. cruzi* | 19.036 | 20,46 [20,07; 20,90] | 26,05 [25,73; 26,37] | 36,0% [35,4; 36,7] |
| *H. sapiens* | 20.550 | 16,36 [16,01; 16,67] | 22,69 [22,37; 22,98] | 29,0% [28,4; 29,7] |

Kruskal-Wallis entre los seis organismos: H = 10229, 5 grados de libertad, p < 1e-300 (por debajo de la precisión numérica).

Comparaciones de a pares (Mann-Whitney, p corregido por Holm; delta de Cliff positivo = el primero tiene más desorden):

| Par (A vs B) | δ de Cliff | Magnitud | p (Holm) |
|---|---|---|---|
| *M. jannaschii* vs *E. coli* | -0,076 | despreciable | 1,6e-06 |
| *M. jannaschii* vs *S. cerevisiae* | -0,625 | grande | < 1e-300 |
| *M. jannaschii* vs *P. falciparum* | -0,786 | grande | < 1e-300 |
| *M. jannaschii* vs *T. cruzi* | -0,775 | grande | < 1e-300 |
| *M. jannaschii* vs *H. sapiens* | -0,729 | grande | < 1e-300 |
| *E. coli* vs *S. cerevisiae* | -0,618 | grande | < 1e-300 |
| *E. coli* vs *P. falciparum* | -0,791 | grande | < 1e-300 |
| *E. coli* vs *T. cruzi* | -0,782 | grande | < 1e-300 |
| *E. coli* vs *H. sapiens* | -0,732 | grande | < 1e-300 |
| *S. cerevisiae* vs *P. falciparum* | -0,331 | mediana | 1,1e-200 |
| *S. cerevisiae* vs *T. cruzi* | -0,223 | pequeña | 1,8e-150 |
| *S. cerevisiae* vs *H. sapiens* | -0,132 | despreciable | 2,1e-54 |
| *P. falciparum* vs *T. cruzi* | 0,140 | despreciable | 2,6e-53 |
| *P. falciparum* vs *H. sapiens* | 0,224 | pequeña | 3,9e-136 |
| *T. cruzi* vs *H. sapiens* | 0,097 | despreciable | 1,5e-61 |

Los umbrales de magnitud para |δ| (0,147 / 0,33 / 0,474) son convenciones habituales, no leyes.

**Lectura.** Los dos procariotas se diferencian de los cuatro eucariotas con efectos grandes (|δ| entre 0,62 y 0,79). Entre *M. jannaschii* y *E. coli* la diferencia es despreciable, y de hecho la media y la mediana apuntan en sentidos opuestos (3,64 vs 3,08 de media, 0,52 vs 0,89 de mediana): unas pocas proteínas muy desordenadas de la arquea suben su media, pero la proteína típica de la bacteria tiene algo más. Entre los eucariotas el orden es levadura < humano < *T. cruzi* < *P. falciparum*, con efectos de despreciables a medianos: la diferencia más grande es *P. falciparum* contra la levadura (δ = 0,33, mediano) y las más chicas son el humano contra *T. cruzi* (0,10) y contra la levadura (0,13), despreciables. Que el humano quede por debajo de los dos parásitos va en contra de la idea de que el desorden crece con la complejidad del organismo.

**Contexto con la literatura.** Se suele considerar que el desorden estructural es mucho más frecuente en eucariotas que en procariotas (véanse los primeros estudios, entre ellos el de Ward et al., 2004, que estimó la frecuencia de desorden en genomas de los tres reinos de la vida). En un análisis de 194 proteomas eucariotas y 87 procariotas, Pancsa y Tompa (2012) encontraron que el desorden distingue a ambos grupos, pero que sus rangos se solapan mucho y que los niveles más altos aparecen en protistas, a menudo por encima de organismos eucariotas más complejos. Eso es coherente con lo observado aquí: los cuatro eucariotas superan a los dos procariotas, y los dos parásitos (protistas) superan a la levadura y al humano. En *P. falciparum* se conoce además la abundancia de regiones de baja complejidad (Pizzi y Frontali, 2001), y una revisión reporta alrededor de 32,7% de desorden predicho para su proteoma. Esa cifra es de orden similar a la de este análisis, pero proviene de predictores basados en la secuencia, por lo que sirve como referencia de magnitud y no como validación.

### Pregunta 2: ¿cómo crece el tamaño de la proteína con su longitud?

Para proteínas compactas se espera Rg ∝ N^b con b cercano a 1/3 (polímero colapsado); estudios de estructuras cristalográficas de proteínas globulares encuentran exponentes entre 0,33 y 0,4 (Logan et al., 2025). Variante principal (N ≥ 50, pLDDT medio > 70):

| Organismo | Proteínas | b (Theil-Sen) [IC 95%] | b (OLS) [IC 95%] | R² |
|---|---|---|---|---|
| *M. jannaschii* | 1681 | 0,335 [0,322; 0,348] | 0,308 [0,287; 0,327] | 0,43 |
| *E. coli* | 4102 | 0,326 [0,316; 0,335] | 0,296 [0,281; 0,309] | 0,36 |
| *S. cerevisiae* | 4220 | 0,312 [0,300; 0,324] | 0,269 [0,257; 0,281] | 0,33 |
| *P. falciparum* | 2408 | 0,292 [0,274; 0,310] | 0,270 [0,255; 0,288] | 0,25 |
| *T. cruzi* | 10513 | 0,336* [0,327; 0,344] | 0,304 [0,296; 0,313] | 0,30 |
| *H. sapiens* | 13576 | 0,344* [0,334; 0,353] | 0,327 [0,320; 0,334] | 0,36 |

\* En *T. cruzi* y *H. sapiens* el estimador de Theil-Sen se calculó sobre una muestra al azar de 8.000 proteínas (el cálculo exacto compara todos los pares de puntos y necesita memoria proporcional al cuadrado de la cantidad de proteínas). El IC de esa fila refleja la muestra de 8.000, no la cantidad total de proteínas. OLS y R² usan todas. Control (variante principal): con 10 muestras distintas de 8.000 el exponente varió entre 0,330 y 0,339 en *T. cruzi* y entre 0,343 y 0,348 en el humano, y el cálculo exacto con todos los pares dio 0,335 y 0,344, es decir, la muestra mueve el valor menos que el ancho del IC.

**Sensibilidad.** Rango del exponente a través de las 12 variantes de filtro y de rango de longitudes (detalle completo en `resultados/escala_variantes.csv`):

| Organismo | b (Theil-Sen), mín-máx | b (OLS), mín-máx |
|---|---|---|
| *M. jannaschii* | 0,30 – 0,35 | 0,26 – 0,32 |
| *E. coli* | 0,27 – 0,34 | 0,22 – 0,32 |
| *S. cerevisiae* | 0,18 – 0,32 | 0,11 – 0,30 |
| *P. falciparum* | 0,20 – 0,35 | 0,17 – 0,33 |
| *T. cruzi* | 0,23 – 0,34 | 0,19 – 0,30 |
| *H. sapiens* | 0,19 – 0,34 | 0,17 – 0,33 |

**Lectura, con sus límites:**
- La estimación robusta (Theil-Sen) da exponentes algo mayores que OLS en todas las variantes, lo que sugiere que los valores extremos (por ejemplo, proteínas de forma alargada) influyen en la recta OLS; no se verificó cuáles son.
- Con la variante principal, la arquea, la bacteria, *T. cruzi* y el humano quedan en torno a 1/3 (0,33 a 0,34); la levadura y *P. falciparum* quedan algo por debajo (0,31 y 0,29). Ninguna de las variantes de ningún organismo supera 0,35 (Theil-Sen) y por lo tanto ninguna alcanza 0,38, el extremo alto del rango citado de la literatura, y no se probó qué lo explica.
- Restringir a proteínas "ordenadas" **no** subió el exponente de forma apreciable (en la levadura, *P. falciparum*, *T. cruzi* y el humano lo bajó), así que la hipótesis de que las colas desordenadas lo distorsionan **no se sostiene** con estos datos. En la levadura, dentro de 50–500 residuos y con ese filtro, el ajuste es casi plano (OLS b = 0,11, R² = 0,05); lo que explica esa falta de relación queda sin resolver (se podría deber a proteínas de varios dominios o con regiones de confianza intermedia, pero no se verificó).
- El exponente de una regresión log-log depende del rango de longitudes elegido; por eso se informa el rango y no un único valor.

**Control de calidad.** La extracción no produjo errores de lectura ni filas anómalas (longitud o radio de giro no positivos, pLDDT fuera de 0–100). Los únicos fragmentos son los de 215 proteínas gigantes del humano, que se descartan del análisis. Pendiente: contrastar a mano algunas proteínas con su ficha en AlphaFold DB y el radio de giro con valores experimentales.

### Pregunta 3: ¿las proteínas más largas son más o menos confiables y desordenadas?

| Organismo | n | Longitud vs pLDDT medio, ρ [IC 95%] | Longitud vs % desorden, ρ [IC 95%] |
|---|---|---|---|
| *M. jannaschii* | 1773 | 0,134 [0,084; 0,184] | 0,052 [0,005; 0,097] |
| *E. coli* | 4370 | 0,170 [0,139; 0,200] | 0,112 [0,083; 0,141] |
| *S. cerevisiae* | 6055 | -0,116 [-0,139; -0,092] | 0,279 [0,254; 0,303] |
| *P. falciparum* | 5168 | -0,566 [-0,585; -0,548] | 0,625 [0,607; 0,643] |
| *T. cruzi* | 19036 | -0,069 [-0,083; -0,055] | 0,183 [0,168; 0,196] |
| *H. sapiens* | 20550 | -0,223 [-0,236; -0,210] | 0,358 [0,345; 0,371] |

**Lectura.** En *P. falciparum* la longitud se asocia fuerte y negativamente con la confianza (ρ = -0,57) y positivamente con el desorden (ρ = 0,62): las proteínas largas de este parásito son en buena parte desordenadas. En el humano es moderada (ρ = 0,36 con el desorden y −0,22 con el pLDDT medio), en la levadura es moderada a débil (ρ = 0,28), en *T. cruzi* es débil (ρ = 0,18) y en la arquea y la bacteria es muy débil (ρ entre 0,05 y 0,11). Una correlación no indica causa: aquí longitud y desorden están entrelazados y no se separó un efecto del otro.

## Extensiones: tablero, validación, candidatas y funciones

Estas partes se agregaron después del análisis principal. Se corrieron el 7-dic-2026 y consultan bases públicas (RCSB PDB, AlphaFold DB, UniProt, InterPro). Los resultados crudos están en el repositorio.

### Tablero interactivo (`dashboard/`)
Una página HTML sin dependencias que muestra los resultados de los seis proteomas, un visor 3D simple de 477 proteínas (80 por organismo nuevo, bajadas una por una de AlphaFold DB; en los cuatro primeros, 317 extraídas de los `.tar`) (solo el esqueleto, un punto por aminoácido) y las secciones de abajo (validación, candidatas y funciones, que siguen cubriendo solo los cuatro primeros proteomas). Está publicada en https://scheffan.github.io/alphafold-proteomas/ (GitHub Pages, se actualiza sola con cada cambio en `dashboard/`), solo con el estilo oscuro "intermedio"; `dashboard/solo_intermedio.py` genera esa versión a partir de `dashboard/index.html`, que conserva los tres estilos. Cada proteína tiene enlace directo (`#P0AA25`), y `#A+B` abre dos lado a lado con la misma rotación y zoom (casilla "Misma escala" para compararlas a tamaño real). El tablero también descarga la tabla filtrada en CSV y los gráficos y los modelos 3D en PNG. Para verla en tu máquina hay que servirla por HTTP, porque lee sus datos con `fetch`: `cd dashboard && python -m http.server` y abrir `http://localhost:8000`. `python dashboard/build.py` la reconstruye a partir de `metricas_proteomas.csv` y `resultados/resultados_analisis.json`.

### Validación contra estructuras medidas (`validacion/`)
Se comparó AlphaFold con estructuras resueltas en el laboratorio (Protein Data Bank), con 35 proteínas al azar por organismo (140 en total, semilla 20261201).
- **Desorden.** Se tomó como proxy del desorden experimental a los residuos que no aparecen en la estructura medida dentro del tramo construido. El acierto de pLDDT para predecirlos es AUC 0,94 (IC 95% 0,91 a 0,96, bootstrap por proteína): 0,83 en *M. jannaschii*, 0,91 en *E. coli*, 0,93 en levadura y 0,97 en *P. falciparum*. Con el corte pLDDT < 50, la precisión es 81% y la sensibilidad 49%.
- **Tamaño.** En 113 proteínas, el radio de giro de AlphaFold y el medido tienen correlación de Spearman 0,95, diferencia mediana 0,6%, y el 93% queda a menos de 5%. El peor caso (79%) es una estructura de RMN de 173 residuos.
- **Límites.** Que un tramo falte en el experimento no siempre significa que sea desordenado. Las proteínas con estructura medida suelen ser las más fáciles de estudiar, así que las muy desordenadas están subrepresentadas. El código que consultó el PDB corrió dentro de un entorno de asistente y no se incluye; `validacion_por_proteina.jsonl` guarda los datos por proteína y `validacion_analisis.py` las funciones estadísticas.

### Candidatas "uncharacterized" (`candidatas/`)
De las proteínas cuyo nombre en UniProt es "uncharacterized" (sin función demostrada), `seleccionar_candidatas.py` elige las que AlphaFold predice con mucha seguridad y de forma compacta: pLDDT medio ≥ 85, 5% o menos de residuos con pLDDT < 50, entre 80 y 800 residuos y radio de giro a lo sumo 15% mayor que el esperado. Solo se calculó para los cuatro primeros proteomas. Salen **805** (272 de *E. coli*, 455 de *M. jannaschii*, 13 de *P. falciparum* y 65 de levadura). Las 88 más seguras (hasta 25 por organismo) están en `candidatas_uncharacterized_top.csv`; 22 de ellas ya tienen una estructura medida en el PDB y 66 no.
- **Pista de función (InterPro).** Por parecido de secuencia, 681 de las 805 tienen un dominio o una familia con función conocida (643 con familia o dominio y 38 solo con una superfamilia amplia), 70 solo se parecen a familias de función desconocida (DUF y similares) y 54 no se parecen a nada anotado. Es una predicción por parecido, no una función demostrada. No se hizo una búsqueda por parecido de estructura (por ejemplo con Foldseek).

### Funciones de las proteínas muy desordenadas (`funcion/`)
Se compararon las proteínas muy desordenadas (30% o más de residuos con pLDDT < 50) con el resto de su proteoma, usando los términos GO directos de UniProt (`go_uniprot_4proteomas.csv`). `enriquecimiento_go.py` aplica la prueba exacta de Fisher y la corrección de Benjamini-Hochberg dentro de cada organismo, con términos de al menos 5 proteínas.
- **Levadura** (1.388 muy desordenadas): se enriquecen la unión al ADN de factores de transcripción, los elementos Ty y el "bud neck". **P. falciparum** (2.436): unión a receptores de la célula huésped, adhesión y nudos de la célula infectada. Son menos frecuentes en mitocondria, ribosoma y traducción. En *E. coli* (54) y *M. jannaschii* (49) ninguna diferencia resiste la corrección, por falta de poder.
- **Cautelas.** Varias señales vienen de familias con muchas copias casi iguales (Ty, proteínas de superficie), que no son independientes. Las proteínas muy desordenadas están peor anotadas (89% con alguna función contra 97% en levadura). No se propagaron los términos a sus ancestros.

## Limitaciones

- **Son modelos, no mediciones.** AlphaFold predice estructuras; un pLDDT bajo señala falta de confianza en la predicción y se asocia a desorden, pero no lo mide.
- **Solo seis organismos.** Con dos procariotas y cuatro eucariotas, las comparaciones describen estos proteomas. No sostienen una afirmación general sobre "procariotas" y "eucariotas". Además, la validación contra el PDB, las candidatas y el enriquecimiento de GO se hicieron solo con los cuatro primeros: no se extendieron a *T. cruzi* ni al humano.
- **Theil-Sen sobre una muestra en los dos proteomas grandes.** Para *T. cruzi* y el humano el estimador se calculó con 8.000 proteínas al azar, y su IC refleja esa muestra.
- **Las proteínas de un genoma no son muestras independientes.** Hay familias de genes parecidos. Los p-valores y los IC suponen independencia, así que probablemente son más optimistas de lo que deberían.
- **Radio de giro solo con carbonos alfa**, y calculado sobre el modelo completo, incluidas sus regiones de baja confianza.
- **La ley de escala no está resuelta.** El exponente varía con el método, el filtro y el rango, y no se identificó la causa de que quede por debajo de lo publicado para estructuras cristalográficas.
- **Umbrales elegidos por el autor** (pLDDT < 50, ≥ 30% de residuos, pLDDT medio > 70 y < 10% de desorden para "ordenadas"): son decisiones razonables pero arbitrarias.
- **Funciones predichas.** Las pistas de InterPro y los términos GO de UniProt son predicciones por parecido o anotaciones inferidas, y no mediciones. La validación contra el PDB usa una muestra con sesgo hacia proteínas fáciles de estudiar.
- **Análisis exploratorio.** No se registró de antemano qué se iba a probar; los resultados sirven para describir y generar preguntas.

## Cómo reproducirlo

Requisitos: Python 3.8 o superior. El paso 1 usa solo la biblioteca estándar; el resto necesita `numpy`, `scipy` y `pandas` (`pip install -r requirements.txt`; versiones usadas: numpy 2.5.3, scipy 1.18.1, pandas 3.0.5).

Sin descargar nada, ya se pueden reproducir los pasos 3 a 6 y los tests, porque las tablas intermedias están en el repositorio.

1. Descargar los seis proteomas de la [página de descargas de AlphaFold DB](https://alphafold.ebi.ac.uk/download) (archivos de la tabla de [Datos](#datos), modelo v6; pesan ≈ 10,8 GB en total, conviene hacerlo de a dos o tres) y dejar los `.tar` junto a los scripts.
2. Extraer las métricas (≈ 1,5 minutos para los cuatro primeros y ≈ 4 para *T. cruzi* y el humano): `python extraer_metricas.py`. En Windows también se puede hacer doble clic en `correr_extraccion.bat`, que deja el registro en `run_log.txt`. Genera `metricas_<ORGANISMO>.csv` y `metricas_proteomas.csv`.
3. Correr el análisis (≈ 1 minuto): `python analisis_estadistico.py metricas_proteomas.csv resultados`. Genera `resultados/resultados_analisis.json`, `resultados/escala_variantes.csv` y `resultados/desorden_pares.csv`. Los intervalos bootstrap son reproducibles gracias a la semilla fija.
4. Seleccionar las candidatas: `python candidatas/seleccionar_candidatas.py metricas_proteomas.csv candidatas/candidatas_recalculadas.csv`.
5. Enriquecimiento de GO: `python funcion/enriquecimiento_go.py metricas_proteomas.csv funcion/go_uniprot_4proteomas.csv funcion/go_enriquecimiento_recalculado.csv`.
6. Reconstruir el tablero: `python dashboard/build.py`.
7. Correr los tests (≈ 7 segundos): `python -m pytest -q`. También corren solos en cada `push` (GitHub Actions).

**Sumar organismos.** Bajar el `.tar` del proteoma nuevo de AlphaFold DB a la carpeta del proyecto y correr `python extraer_metricas.py . --borrar-tar` (en Windows, `agregar_organismos.bat`). El script procesa solo los organismos que no tienen todavía su `metricas_<ORGANISMO>.csv`, borra cada `.tar` al terminar y rearma `metricas_proteomas.csv` con todos los organismos. Así el pico de disco es un solo archivo grande a la vez.

Las descargas de GO, InterPro y PDB no tienen script en el repositorio: se hicieron con las llamadas de un asistente a las API públicas (UniProt, InterPro, RCSB PDB) y sus resultados crudos están en `funcion/` y `validacion/`.

## Estructura del repositorio

```
README.md                       este documento
requirements.txt                dependencias (numpy, pandas, scipy, pytest)
extraer_metricas.py             paso 1: métricas por proteína desde los .tar (--borrar-tar, --rehacer)
agregar_organismos.bat          atajo de Windows: procesa los .tar nuevos y los borra
extraer_estructuras.py          extrae las estructuras 3D del tablero desde los .tar
correr_extraccion.bat           atajo para Windows (doble clic)
correr_estructuras.bat          idem, para las estructuras 3D
analisis_estadistico.py         paso 2: estadística de las preguntas 1-3
metricas_proteomas.csv          una fila por modelo (59.988 filas; 56.952 proteínas, sin fragmentos)
metricas_<ORGANISMO>.csv        la misma tabla, por organismo
seleccion.json                  proteínas elegidas para el visor 3D
resultados/                     JSON y tablas del análisis
dashboard/                      tablero HTML, sus datos y build.py
validacion/                     comparación con estructuras medidas (PDB)
candidatas/                     proteínas "uncharacterized" candidatas y su pista de función
funcion/                        términos GO, enriquecimiento y dominios InterPro
tests/                          tests de pytest
.github/workflows/ci.yml        corre los tests en cada push
.github/workflows/pages.yml     publica el tablero en GitHub Pages
.gitignore                      excluye los .tar descargados
```

## Glosario

**AlphaFold.** Sistema de inteligencia artificial de Google DeepMind que predice la estructura tridimensional de una proteína a partir de su secuencia de aminoácidos.

**AlphaFold DB.** Base de datos pública (mantenida con EMBL-EBI) con las estructuras predichas por AlphaFold para millones de proteínas.

**Aminoácido / residuo.** Los aminoácidos son las piezas con que se arma una proteína. "Residuo" es cada aminoácido una vez incorporado a la cadena; la longitud de una proteína se cuenta en residuos.

**Bootstrap.** Técnica para estimar cuánta incertidumbre tiene un número: se remuestrean los propios datos con reemplazo miles de veces, se recalcula el número cada vez y se mira cuánto varía.

**Carbono alfa (Cα).** Átomo central de cada residuo, del que cuelga su cadena lateral. Se usa como un único punto representativo del residuo.

**Delta de Cliff (δ).** Tamaño de efecto entre dos grupos: la probabilidad de que un valor tomado al azar del grupo A sea mayor que uno del grupo B, menos la probabilidad contraria. Va de −1 a 1; 0 significa que no hay diferencia.

**Desorden intrínseco (IDR, IDP).** Región (IDR) o proteína entera (IDP) que no adopta una estructura tridimensional fija y aun así cumple funciones biológicas.

**Estructura tridimensional.** Forma en que se pliega una proteína en el espacio. De ella depende en buena medida su función.

**Exponente de escala (b).** En una relación Rg ∝ N^b, indica cómo crece el tamaño al aumentar la longitud. b = 1/3 corresponde a un objeto compacto, 1/2 a un ovillo al azar y 1 a una cadena estirada.

**Fragmento (F1, F2…).** Las proteínas muy largas pueden dividirse en varios modelos. F1 es el primero. Solo el humano tiene fragmentos en estos datos, y el análisis usa solo F1.

**Holm (corrección de).** Ajuste de los p-valores cuando se hacen varias comparaciones a la vez, para que la probabilidad de algún falso positivo no se infle.

**Intervalo de confianza (IC 95%).** Rango de valores compatible con los datos. Si se repitiera el procedimiento muchas veces, el 95% de los intervalos así construidos contendría el valor real.

**Kruskal-Wallis.** Prueba que compara tres o más grupos sin suponer distribución normal; extiende Mann-Whitney.

**Mann-Whitney (U).** Prueba que compara dos grupos sin suponer distribución normal, basada en los rangos de los valores.

**Mediana.** Valor central: la mitad de las proteínas queda por debajo y la otra mitad por encima. Se ve menos afectada por valores extremos que la media.

**Mínimos cuadrados (OLS).** Método de regresión que ajusta la recta minimizando la suma de los errores al cuadrado. Es sensible a valores extremos.

**Modelo log-log.** Gráfico o regresión donde ambos ejes se pasan a logaritmos. Una ley de potencias (y ∝ x^b) se ve como una recta de pendiente b.

**p-valor.** Probabilidad de observar una diferencia al menos tan grande como la encontrada si en realidad no hubiera ninguna. No mide qué tan grande ni qué tan importante es la diferencia.

**PDB (formato / base).** Protein Data Bank: base de estructuras determinadas experimentalmente. Su formato de archivo de texto también se usa para modelos predichos.

**pLDDT.** Confianza que AlphaFold asigna a cada residuo, de 0 a 100. Bandas habituales: < 50 muy baja, 50–70 baja, 70–90 confiable, > 90 muy alta.

**Proteoma.** Conjunto completo de proteínas de un organismo.

**Radio de giro (Rg).** Medida del tamaño de una proteína: raíz de la distancia cuadrática media de sus átomos al centro de la molécula, en ångströms (1 Å = 0,1 nm). Aquí se calcula con los Cα.

**Regresión de Theil-Sen.** Regresión robusta: toma la mediana de las pendientes entre todos los pares de puntos, por lo que casi no la afectan valores extremos.

**R².** Fracción de la variación del eje vertical que explica la recta ajustada (0 a 1).

**Spearman (ρ).** Coeficiente de correlación basado en rangos, de −1 a 1. Mide si dos variables crecen juntas (+) o en sentidos opuestos (−) sin exigir una relación recta.

**Tamaño de efecto.** Cuantifica qué tan grande es una diferencia, independientemente del tamaño de la muestra. Complementa al p-valor.

**UniProt.** Base de datos de referencia de secuencias y funciones de proteínas. Cada proteína tiene un código (por ejemplo P0AA25).

**Wilson (intervalo de).** Intervalo de confianza para una proporción, más fiable que el intervalo normal simple cuando la proporción es pequeña o extrema.

## Referencias y licencia

**Datos y modelo**
- Jumper, J. et al. (2021). Highly accurate protein structure prediction with AlphaFold. *Nature* 596, 583–589.
- Fleming, J. et al. (2025). AlphaFold Protein Structure Database and 3D-Beacons. *Journal of Molecular Biology* (cita indicada por la propia AlphaFold DB).

**Contexto**
- Ward, J. J., Sodhi, J. S., McGuffin, L. J., Buxton, B. F. y Jones, D. T. (2004). Prediction and functional analysis of native disorder in proteins from the three kingdoms of life. *Journal of Molecular Biology* 337(3), 635–645. doi:10.1016/j.jmb.2004.02.002
- Pancsa, R. y Tompa, P. (2012). Structural disorder in eukaryotes. *PLoS ONE* 7(4), e34687. doi:10.1371/journal.pone.0034687
- Pizzi, E. y Frontali, C. (2001). Low-complexity regions in *Plasmodium falciparum* proteins. *Genome Research* 11(2), 218–229. doi:10.1101/gr.152201
- Wheeler, R. J. (2021). A resource for improved predictions of *Trypanosoma* and *Leishmania* protein three-dimensional structure. *PLoS ONE* (cita pedida por AlphaFold DB para los modelos de cinetoplástidos).
- Logan, J. A., Sumner, J., Grigas, A. T., Shattuck, M. D. y O'Hern, C. S. (2025). The effect of stereochemical constraints on the radius of gyration of folded proteins. arXiv:2501.02424.
- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase (CC BY 4.0), y Gene Ontology Consortium (CC BY 4.0), para los términos GO.
- InterPro (Blum, M. et al., *Nucleic Acids Research*) para las familias y dominios; RCSB Protein Data Bank (Berman, H. M. et al., *Nucleic Acids Research* 28, 235–242, 2000) para las estructuras medidas.
- Revisión sobre proteínas intrínsecamente desordenadas de *P. falciparum* (fuente de la cifra de ~32,7%): https://scielo.br/j/jbchs/a/TJpGQk7VBSgCPbHFtSbdfQs/

**Licencia.** Los datos de AlphaFold DB se distribuyen bajo CC-BY-4.0: su uso, incluso comercial, exige citar las fuentes de arriba. La licencia del código de este repositorio queda por definir por la persona autora: hasta que se agregue un archivo `LICENSE`, el código no tiene licencia de reutilización.
