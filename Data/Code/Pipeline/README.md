# Pipeline: bases TIMELINE + deteccion de comunidades + modelo de Boccaletti

Version prolijizada/documentada, en MATLAB y en Python, de tres partes del
pipeline de la tesis (`Sustantivos/Code`):

1. **Armado de la base** ("TIMELINE"): a partir de las listas de sustantivos
   ya descargadas de Google Books Ngrams y ya filtradas a sustantivos
   (`lista_NOUN_*.txt`), arma la serie temporal de frecuencia relativa de
   cada palabra y la descompone en tendencia + oscilacion via SSA. **El lado
   MATLAB genera `.mat`; el lado Python genera un DataFrame (`.parquet`)** --
   ver la seccion "Formatos de salida" mas abajo.
2. **Deteccion de comunidades**: agrupa palabras que evolucionan de forma
   sincronizada/correlacionada en el tiempo, con 4 metodos: clustering
   jerarquico, Louvain simple (por ventana, sin acople temporal), Louvain
   multicapa (con acople entre ventanas consecutivas) y Leiden (metodo
   extra, corrige comunidades desconectadas de Louvain).
3. **Modelo de Boccaletti** (Boccaletti et al. 2007): red de osciladores de
   Kuramoto con acoplamiento ADAPTATIVO, usada en la tesis para poner a
   prueba el propio metodo de deteccion de comunidades sobre una red
   sintetica con estructura de comunidad conocida de antemano -- ver la
   seccion "Modelo de Boccaletti" mas abajo.

No se toco ni se borro nada del codigo original (`Sustantivos/Code/*.m`,
`*.ipynb`) -- esto es una reimplementacion nueva y paralela, mas facil de
correr y de entender. El codigo original documentado que sirvio de
referencia: `ArmarTIMELINE.m`, `LoadFunc.m`, `ColapsoNgram.m`,
`HagoSSA.ipynb`, `lemas.py`, `LouvainCluster.m`, `AuxFuncLouv.m`,
`AnalisisComsTrends.m`, `ExtraigoWord.m`, `AuxFuncBoc.m`, `Bocaletti*.m`,
`BocalettiCluster*.m`, `RK4Bocaletti.m`, `KuramotoCluster.m`.

## Estructura

```
Pipeline/
├── README.md                 (este archivo)
├── matlab/
│   ├── config_paths.m                 <- UNICO lugar a editar por maquina
│   ├── TimelineBuilder.m              armado de la base (pasos 1-7, sin SSA/stemming)
│   ├── build_timeline_database.m      script driver de TimelineBuilder
│   ├── CommunityUtils.m               ventaneo, similitud, metricas, I/O de particiones
│   ├── community_hierarchical.m
│   ├── community_louvain_simple.m
│   ├── community_louvain_multilayer.m
│   ├── community_leiden.m             wrapper -> llama a community_leiden.py
│   ├── BoccalettiModel.m              modelo de Kuramoto adaptativo (Boccaletti et al. 2007)
│   └── boccaletti_simulation.m        driver: simula + corre Louvain sobre los pesos adaptados
└── python/
    ├── requirements.txt
    ├── timeline_io.py                  I/O de TIMELINE_<Base>, comun a todo:
    │                                    .mat (intercambio con MATLAB) Y
    │                                    .parquet (salida final, DataFrame)
    ├── build_timeline_database.py      pipeline STANDALONE completo (+ stemming + SSA)
    │                                    -> siempre termina en .parquet
    ├── convert_real_timelines_to_parquet.py  convierte los TIMELINE_<Base>_3.mat
    │                                    REALES de Data/TIMELINES a .parquet,
    │                                    SIN rehacer el pipeline (ver mas abajo)
    ├── data/                            TIMELINE_<Base>.parquet de las 7 bases
    │                                    reales (American/British/COHA/French/
    │                                    German/Italian/Spanish), generados por
    │                                    convert_real_timelines_to_parquet.py
    ├── community_utils.py              ventaneo, similitud, metricas, I/O de particiones
    ├── community_hierarchical.py
    ├── community_louvain_simple.py
    ├── community_louvain_multilayer.py
    ├── community_leiden.py
    └── boccaletti_model.py             modelo de Kuramoto adaptativo (Boccaletti et al. 2007)
                                         + demo (red con comunidades plantadas) + hook a Louvain
```

Cada script Python tiene un modo `--demo` que corre el pipeline entero con
datos sinteticos (no requiere datos reales ni GenLouvain) -- correr
`python <script>.py --demo` para verificar que el entorno esta bien
instalado. Los scripts MATLAB tienen una seccion `%% demo` equivalente (en
la mayoria de los casos con datos sinteticos hechos en MATLAB; en
`community_leiden.m` el demo delega directamente al `--demo` de Python).

## Formatos de salida: `.mat` en MATLAB, DataFrame/`.parquet` en Python

En el repo original, MATLAB y Python se intercambiaban datos con **un
archivo `.txt` por palabra** (ver el paso "trends y osc" de
`ArmarTIMELINE.m` + `HagoSSA.ipynb`: se exportaban ~5000 archivos
`TIMELINES/Python/<Base>_<indice>.txt`, cada uno con 2 lineas, y se
volvian a leer uno por uno). Aca:

- **MATLAB siempre genera `.mat`** (`TimelineBuilder.SaveTimeline`), en un
  formato "columnar" -- un unico struct con arrays alineados por fila, en
  vez del struct array `TIMELINE(i).campo` del repo original:
  ```
  TIMELINE.base       (str)        nombre de la base, p.ej. 'Spanish'
  TIMELINE.years      (1 x T)      anios de cada columna
  TIMELINE.word       (N x 1 cell) palabra (lema final)
  TIMELINE.wordorig   (N x 1 cell) variantes originales colapsadas, unidas con ','
  TIMELINE.samples    (N x T)      conteo absoluto por anio
  TIMELINE.freqrel    (N x T)      samples / total_palabras_del_anio
  TIMELINE.tot        (N x 1)      conteo total acumulado
  TIMELINE.trend      (N x T)      tendencia SSA
  TIMELINE.smoothed   (N x T)      oscilacion (freqrel - trend) pasabajos
  ```
  Si algun script viejo necesita el struct array `TIMELINE(i).word` de toda
  la vida, `TimelineBuilder.ToLegacyStructArray(TIMELINE)` lo convierte.

- **Python siempre genera un DataFrame (`.parquet`)** como salida final
  (`timeline_io.save_timeline_dataframe`), en formato "largo"/tidy: **una
  fila por palabra x anio**, no una fila por palabra con arrays adentro:

  | base | word | wordorig | year | samples | freqrel | tot | trend | smoothed |
  |---|---|---|---|---|---|---|---|---|
  | Spanish | año | AÑOS,AÑO | 1820 | 84475 | 0.001156 | 206974193 | 0.001118 | 0.000055 |
  | Spanish | año | AÑOS,AÑO | 1821 | 94686 | 0.001234 | 206974193 | 0.001096 | 0.000018 |
  | ... | | | | | | | | |

  `tot`/`wordorig` son por-palabra (no por-anio) y quedan repetidos en cada
  fila -- es la forma habitual de aplanar una tabla 1-a-muchos en un unico
  parquet. `community_utils.load_series_for_clustering` sabe leer **tanto
  `.parquet` como `.mat`** (detecta el formato por la extension), asi que
  los 4 scripts `community_*.py` funcionan igual con la salida de cualquiera
  de los dos lados del pipeline.

  El **puente MATLAB→Python** (`build_timeline_database.py --resume-from`,
  ver "Orden de ejecucion" mas abajo) sigue usando `.mat` para leer lo que
  arma `TimelineBuilder.m` -- el cambio a parquet es solo en la salida
  FINAL del lado Python, no en el intercambio intermedio con MATLAB.

Las particiones de comunidades (`Partition_<Base>_<metodo>.mat`) no
cambiaron: siguen siendo `.mat` en ambos lenguajes (un struct/dict
`PARTITION` con `Particion` -- N palabras x T ventanas --, `base`,
`method`, `years`, `frames`, y los parametros usados: `ancho`, `salto`,
`gamma`, `omega`/`cutoff` segun el metodo).

## Las 7 bases reales, ya convertidas a parquet

`Sustantivos/Data/TIMELINES/TIMELINE_<Base>_3.mat` (American, British, COHA,
French, German, Italian, Spanish) son las bases **reales** de la tesis, ya
armadas por el pipeline original (ver `Sustantivos/Code/Original/`) -- no
hace falta rehacer el armado para tenerlas en Python. `python/data/` tiene
la conversion directa de esos 7 `.mat` a `.parquet`, generada con:

```bash
cd Pipeline/python
python convert_real_timelines_to_parquet.py
```

Este script **no vuelve a correr SSA ni ningun filtro** -- lee cada `.mat`
real tal cual esta y lo reescribe en el mismo formato largo de
`timeline_io.py`. Ojo con dos particularidades de los datos reales
(verificadas leyendo los 7 archivos, documentadas en el docstring del
script): **`American` y `British` no tienen `wordorig`** en el `.mat`
original (queda igual a `word`), y **`COHA` no tiene `samples`** (esa
columna queda en `NaN` para esa base -- si te hace falta, hay que volver a
la fuente en `Sustantivos/Data/TIMELINES/TIMELINE_COHA_3.mat`, que tiene en
cambio `sourceid`/`type`, campos que no encajan en el esquema palabra x
anio y no se migraron). El resto de las columnas (`freqrel`, `trend`,
`smoothed`, `tot`) estan completas en las 7 bases.

## Orden de ejecucion

### 1. Armar la base

**Opcion A -- todo en Python (recomendado si no hace falta MATLAB):**

```bash
cd Pipeline/python
pip install -r requirements.txt
python build_timeline_database.py \
    --datadir  ../../Data/es2020/raw/ \
    --totales  ../../Data/Totales/Totales_es2020.txt \
    --language es2020 --base Spanish \
    --year-from 1820 --year-to 2019 \
    --enable-stemming \
    --out data/TIMELINE_Spanish.parquet
```

**Opcion B -- mixto MATLAB + Python** (si preferis hacer la carga/filtro/
colapso en MATLAB, como el resto del repo, y delegar solo stemming+SSA a
Python). El intercambio intermedio sigue siendo `.mat` (es lo unico que
MATLAB puede leer/escribir); la salida FINAL es igual `.parquet`:

```matlab
% en MATLAB, dentro de Pipeline/matlab:
build_timeline_database   % guarda Data/TIMELINES/TIMELINE_<Base>_raw.mat
```
```bash
# en una terminal, dentro de Pipeline/python:
python build_timeline_database.py --resume-from ../../Data/TIMELINES/TIMELINE_Spanish_raw.mat \
    --enable-stemming --language es2020 --out data/TIMELINE_Spanish.parquet
```

**Opcion C -- ya tenes las bases reales**: si lo que queres es trabajar
sobre las 7 bases de la tesis (American/British/COHA/French/German/Italian/
Spanish), no hace falta ninguna de las dos opciones de arriba -- ya estan
convertidas en `Pipeline/python/data/TIMELINE_<Base>.parquet` (ver seccion
"Las 7 bases reales, ya convertidas a parquet"). Arrancá directo en el paso
2 usando esos archivos.

Flags relevantes de `build_timeline_database.py` (y sus equivalentes en
`TimelineBuilder.BuildRaw`, como parametros nombre-valor):

| Flag | Default | Que hace |
|---|---|---|
| `--enable-freq-filter` | apagado | Filtro de frecuencia/presencia de anios (`CargoListas`). Apagado porque se asume que las listas ya vienen filtradas. |
| `--enable-plural-collapse` | apagado | Colapsa plurales regulares por sufijo (best-effort, ver idiomas soportados en el codigo). |
| `--enable-stemming` | apagado | Lematizacion/stemming con NLTK SnowballStemmer (antes era el script suelto `lemas.py`). |
| `--ssa-window` | 110 | Ventana de la SSA (`pyts.decomposition.SingularSpectrumAnalysis`), igual que `HagoSSA.ipynb`. |

### 2. Detectar comunidades

Cualquiera de los 4 metodos, en cualquiera de los 2 lenguajes, lee
`TIMELINE_<Base>` (del lado Python, `.parquet` o `.mat`, detectando el
formato por la extension del archivo; del lado MATLAB, siempre `.mat`) y
escribe `Partition_<Base>_<metodo>.mat`:

```bash
python community_hierarchical.py      --timeline data/TIMELINE_Spanish.parquet --field trend --cutoff 0.045 --sliding --ancho 199 --salto 15 --out ...Partition_Spanish_hierarchical.mat
python community_louvain_simple.py    --timeline data/TIMELINE_Spanish.parquet --field smoothed --ancho 75 --salto 15 --gamma 1.18 --out ...Partition_Spanish_louvain_simple.mat
python community_louvain_multilayer.py --timeline data/TIMELINE_Spanish.parquet --field smoothed --ancho 75 --salto 15 --gamma 1.18 --omega 30 --out ...Partition_Spanish_louvain_multilayer.mat
python community_leiden.py            --timeline data/TIMELINE_Spanish.parquet --field smoothed --ancho 75 --salto 15 --gamma 1.18 --out ...Partition_Spanish_leiden.mat
```

(`data/TIMELINE_Spanish.parquet` ya existe si corriste
`convert_real_timelines_to_parquet.py` -- ver seccion de arriba.)

o los scripts MATLAB equivalentes (editar los parametros en la seccion
`%% main` de cada uno y correr).

**gamma** (resolucion): mas alto = comunidades mas chicas. **omega**
(solo multicapa): peso del acople entre ventanas consecutivas -- OJO,
compite con el grado intra-capa de cada nodo (que escala con la cantidad
de palabras N), asi que para bases grandes puede hacer falta un omega
bastante mayor que 1 para que el acople sea perceptible (correr
`community_louvain_multilayer.py --demo` para ver el efecto en un caso
chico). **cutoff** (solo jerarquico): distancia de corte del dendrograma,
`~0.045` para `trend`, `~0.5` para `smoothed`/oscilacion (mismos valores
que usaba `ExtraigoWord.m`).

## Requisitos

- **Python 3.10+**: ver `python/requirements.txt` (`pip install -r requirements.txt`).
  Se probo con Python 3.12 + numpy 2.5 / scipy 1.18 / pandas 3.0 / pyarrow 23 /
  networkx 3.6 / pyts 0.13 / python-igraph 1.0 / leidenalg 0.12.
- **MATLAB**: Statistics and Machine Learning Toolbox (`pdist`/`linkage`/`cluster`,
  para `community_hierarchical.m`). El toolbox externo
  [GenLouvain](https://github.com/GenLouvain/GenLouvain) (`iterated_genlouvain`)
  para `community_louvain_simple.m`/`community_louvain_multilayer.m`/
  `boccaletti_simulation.m` (via `BoccalettiModel.DetectCommunities`) -- no
  viene incluido, hay que clonarlo y apuntar `cfg.genlouvain_dir` en
  `config_paths.m` (por defecto busca en `Sustantivos/Multicapa/GenLouvain`,
  igual que el resto del repo). `community_leiden.m` necesita ademas el
  entorno de Python (llama a `community_leiden.py` via `system()`).

## Metodos de deteccion de comunidades: por que estos 4

El repo original (`Sustantivos/Code`) solo tenia implementados clustering
jerarquico y Louvain (tanto la variante multicapa real,
`AuxFuncLouv.ArmaB`, como una variante "simple" ventana-por-ventana sin
acople, `HaceLouvainCorrDist`/`HaceLouvainPar`) -- no se encontro ningun
otro metodo (Infomap, Girvan-Newman, modularidad greedy, etc.) en ningun
script ni notebook del proyecto. Se agrego **Leiden** como cuarto metodo
porque corrige un defecto conocido de Louvain (puede devolver comunidades
internamente desconectadas; Leiden garantiza subgrafos conexos) y hoy es
el estandar mas usado en la literatura de deteccion de comunidades en
redes -- no reemplaza a los otros 3, es una alternativa mas para comparar.

## Modelo de Boccaletti

`BoccalettiModel.m` / `boccaletti_model.py` implementan el modelo de:

> S. Boccaletti, M. Ivanchenko, V. Latora, A. Pluchino, A. Rapisarda,
> *"Detecting complex network modularity by dynamical clustering"*,
> Phys. Rev. E 75, 045102(R) (2007). https://arxiv.org/abs/physics/0607179

Es el modelo al que el repo original llama "Bocaletti" (`AuxFuncBoc.m`,
`Bocaletti*.m`, `BocalettiCluster*.m`, `RK4Bocaletti.m`, `KuramotoCluster.m`).

**OJO -- el repo original en realidad tiene DOS modelos dinamicos distintos
mezclados en esa zona del codigo.** Este pipeline implementa solo el que de
verdad se llama "Boccaletti" (el de arriba). El OTRO modelo (un oscilador
tipo Hopf/Stuart-Landau ajustado individualmente a cada palabra con datos
reales de frecuencia, `fp_nouns*.m`/`PolarFun.m`/`LoadFunc.LotkaVolterra`/
`LoadFunc.IntegroComunidad*`) es un modelo DISTINTO, con otro proposito
(generar series sinteticas por palabra y compararlas contra la
sincronizacion real observada en las comunidades), y no esta implementado
en este pipeline -- si lo necesitas, se puede agregar aparte.

**El modelo**: cada nodo `i` es un oscilador de fase de Kuramoto con
frecuencia natural `w_i`:

```
dθ_i/dt = w_i + λ · Σ_k p_ik(t) · sin(θ_k - θ_i)
```

El peso de acoplamiento `p_ik(t)` no es fijo: se adapta con una regla
Hebbiana de memoria `T` (ventana rectangular) segun cuanto se sincronizaron
las fases `i,k` en el pasado reciente `[t-T, t]` -- con el tiempo, los pesos
quedan altos entre nodos que se sincronizan seguido y bajos entre los que
no. Esa matriz de pesos adaptados es la que se usa para **extraer
comunidades** (Louvain), y por eso el modelo sirve para poner a prueba el
propio metodo de deteccion de comunidades sobre una red sintetica con
estructura de comunidad conocida de antemano (ground truth) -- exactamente
el experimento del paper.

Uso:
```bash
python boccaletti_model.py --demo    # red con 3 comunidades plantadas + Louvain sobre los pesos adaptados
```
```matlab
boccaletti_simulation   % seccion %% demo
```
El demo arma una red con 3 comunidades "plantadas" (20 nodos cada una,
probabilidad de arista 0.5 dentro / 0.02 entre comunidades), simula el
modelo, y corre Louvain sobre los pesos de acoplamiento adaptados al final
de la simulacion -- recupera las 3 comunidades exactas (Rand Index 1.0
contra el ground truth en la corrida de referencia).

Nota de implementacion: el codigo original integra el promedio de memoria
`I_ik(t)` de forma incremental (una ODE auxiliar, `AuxFuncBoc.PesoPunto`/
`IntPrimera`/`IntActualiza`) por eficiencia en simulaciones grandes. Esta
version lo RECALCULA directamente sobre la ventana de historia guardada en
cada paso -- mismo resultado en el limite estacionario, mucho mas simple de
leer y verificar, a costa de ser mas lento para simulaciones muy largas
(parametro `weight_recompute_every`/`WeightRecomputeEvery` para controlar
ese costo).

## Verificacion hecha

Sin MATLAB disponible en el entorno donde se escribio este codigo (el lado
Python si se pudo probar con datos reales), se verifico lo siguiente:

- **Python**: los 9 scripts corren de punta a punta con datos sinteticos
  (`python <script>.py --demo`), incluyendo una prueba de integracion
  completa (armar una base sintetica con `timeline_io.save_timeline_dataframe`
  y correr los 4 metodos de comunidades sobre ella via linea de comandos,
  igual que se harian con datos reales). El clustering jerarquico y Leiden
  recuperan las 3 comunidades sinteticas armadas a proposito; el test de
  Louvain multicapa confirma que un `omega` mayor aumenta la estabilidad
  temporal de las comunidades (evidencia de que el acople entre ventanas
  funciona). `boccaletti_model.py --demo` simula una red con 3 comunidades
  plantadas y corre Louvain sobre los pesos adaptados: en la corrida de
  referencia recupera las 3 comunidades exactas (Rand Index = 1.0); se
  probo tambien con una red sin estructura de comunidad (control nulo,
  `random_k_regular_graph`) para confirmar que el modelo anda igual sin
  ground truth plantado.
- **Con datos REALES**: se corrio `convert_real_timelines_to_parquet.py`
  sobre las 7 bases de `Data/TIMELINES/` (26MB-60MB cada `.mat`) y se
  verifico manualmente el resultado (cantidad de palabras, rango de anios
  1820-2019, orden por `tot` descendente, las palabras mas frecuentes del
  español -- *año, parte, vez, estado, día* -- tienen sentido). Despues se
  corrio `community_hierarchical.py` sobre `data/TIMELINE_Spanish.parquet`
  (3405 palabras) de punta a punta: 2.2 segundos, 1804 comunidades, las 10
  mas grandes entre 29 y 61 palabras -- mismo orden de magnitud que
  `AnalisisComsTrends.m` en el codigo original.
- **MATLAB**: NO se pudo ejecutar (no hay MATLAB instalado en este
  entorno). El codigo se escribio siguiendo de cerca los patrones ya
  probados del repo original (mismas llamadas a `pdist`/`linkage`/`cluster`,
  mismo uso de `iterated_genlouvain` y misma construccion de la matriz de
  modularidad que `AuxFuncLouv.ArmaB`) y se revisaron a mano los problemas
  de sintaxis mas comunes de MATLAB (nombres de variable que tapan
  funciones built-in, `end` de cada bloque, funciones locales al final del
  script). Antes de usarlo con datos reales, correr primero las secciones
  `%% demo` de cada script para confirmar que el entorno (Statistics
  Toolbox, GenLouvain, Python) esta bien configurado.

## Nota sobre el entorno de verificacion

Para poder probar el pipeline Python de punta a punta se instalaron
`pyts`, `python-igraph` y `leidenalg` (que no estaban) con `pip install`
en el Python del sistema usado para esta sesion -- quedan disponibles ahi,
pero si vas a correr esto en otra maquina/entorno acordate de
`pip install -r requirements.txt` primero.
