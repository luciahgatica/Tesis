# Código original (copia emprolijada)

Esta carpeta tiene una copia de los scripts **originales** de la tesis que arman
la base TIMELINE, detectan comunidades, y simulan el modelo de Boccaletti —
los mismos que sirvieron de referencia para la reimplementación limpia de
[`Sustantivos/Code/Pipeline/`](../Pipeline/README.md). No son una reescritura:
es el código tal cual está en `Sustantivos/Code/*.m` y `*.ipynb`, con dos
únicos agregados por archivo:

1. Un bloque de comentarios al principio (qué hace, qué espera de entrada, qué
   produce, de qué depende) — el original casi no tiene documentación.
2. Corrección de caracteres con problemas de codificación en comentarios
   (`despu�s` → `después`, `a�os` → `años`, etc.) para que se lean bien.

La lógica **no se tocó**. Si algo se ve raro (rutas absolutas personales,
código comentado, celdas que dependen de variables de celdas anteriores,
nombres de archivo inconsistentes entre scripts), es así en el original — se
explica en cada cabecera, pero no se "arregló".

`HagoSSA_original.py` es la única excepción de formato: el original es un
notebook de Jupyter (`Sustantivos/Code/HagoSSA.ipynb`), acá está "aplanado" a
un único `.py` con comentarios que marcan dónde empezaba cada celda, para que
se pueda leer y diffear como texto plano. El código de cada celda es idéntico.

**Si buscás código para correr hoy**, usá [`Sustantivos/Code/Pipeline/`](../Pipeline/README.md)
en cambio — es una reimplementación de este mismo pipeline, en MATLAB y
Python, sin rutas hardcodeadas por hostname, con parámetros expuestos y
probada de punta a punta. Esta carpeta (`Original/`) es para entender *cómo
funcionaba* el código real de la tesis y como referencia/cita.

## Estructura

```
Original/
├── README.md                (este archivo)
├── FILTRADO.md               <- TODOS los pasos de filtrado de sustantivos, en detalle
├── ArmadoDeBases/            construcción de la base TIMELINE_<Base>.mat
│   ├── ArmarTIMELINE.m        driver principal (bitácora en celdas %%)
│   ├── LoadFunc.m             funciones que usa ArmarTIMELINE.m
│   ├── Corpus.m               variante alternativa/más vieja (con colapso de plurales)
│   ├── Word.m                 clase auxiliar de Corpus.m
│   ├── lemas.py                lematización/stemming (ruso)
│   └── HagoSSA_original.py    SSA (tendencia/oscilación) -- notebook aplanado
├── DeteccionComunidades/      agrupar palabras que evolucionan juntas
│   ├── LouvainCluster.m        driver de Louvain SIMPLE (ventana por ventana)
│   ├── AuxFuncLouv.m           funciones de Louvain (simple, MULTICAPA, por fase)
│   ├── AnalisisComsTrends.m    clustering JERÁRQUICO (+ mucho análisis extra)
│   ├── ExtraigoWord.m          clustering JERÁRQUICO por ventana deslizante
│   ├── calcularTamanosComunidadesPorTiempo.m   métrica post-análisis
│   └── calcularModularidades.m                  métrica post-análisis (Q)
└── ModeloBoccaletti/          red de Kuramoto con acoplamiento ADAPTATIVO
    ├── AuxFuncBoc.m             clase central del modelo (ecuaciones, RK4, Louvain)
    ├── RK4Bocaletti.m           integrador RK4 mas viejo (probablemente obsoleto)
    ├── KuramotoCluster.m        driver del baseline SIN adaptacion (control)
    ├── BocalettiCluster_Alg_1.m driver end-to-end (simula + detecta comunidades)
    └── BocLouvCluster.m         driver: Louvain sobre una simulacion ya hecha
```

## El pipeline completo, en orden

```
① descarga externa           Google Books Ngrams (POS-tagged) -- ver "Cómo se
                              consiguen los datos" más abajo
        │
② grep externo (terminal)    grep -i -e _NOUN archivo > lista_NOUN_XX.txt
                              (ver celda "script para terminal" de ArmarTIMELINE.m)
        │
③ ArmadoDeBases/             LoadFunc.CargoListas   -> filtra por frecuencia/
   ArmarTIMELINE.m              (o Corpus.CargoListas)  cobertura/longitud
   LoadFunc.m / Corpus.m      LoadFunc.SacoChirimbolos -> saca símbolos raros
                              LoadFunc.ColapsoMinusculas -> junta 'Gato'/'gato'
                              [solo en Corpus.m] ColapsoPlurales -> junta 'gatos'/'gato'
                              [ruso] lemas.py -> stemming
                              -> TIMELINE_<Base>_1.mat / _2.mat
        │                    (ver FILTRADO.md para el detalle de CADA filtro)
        │
④ ArmadoDeBases/             SSA (pyts) separa tendencia de oscilación
   HagoSSA_original.py       -> exporta un .txt por palabra
        │
⑤ ArmadoDeBases/             lee los .txt de HagoSSA, arma la oscilación
   ArmarTIMELINE.m           pasabajos -> TIMELINE_<Base>_3.mat
   (celda "trends y osc")    (esta es la base "lista" que usan los métodos
                              de comunidades)
        │
        ├──────────────────────────────┬──────────────────────────────┐
        ▼                               ▼                               ▼
⑥a DeteccionComunidades/      ⑥b DeteccionComunidades/       ⑥c DeteccionComunidades/
   LouvainCluster.m              AuxFuncLouv.ArmaB               AnalisisComsTrends.m
   AuxFuncLouv.HaceLouvain-      (Louvain MULTICAPA, acopla       ExtraigoWord.m
   CorrDist (Louvain SIMPLE,     ventanas consecutivas con        (clustering JERÁRQUICO:
   cada ventana independiente)   peso omega)                      pdist+linkage+cluster)
        │                               │                               │
        └──────────────────────────────┴──────────────────────────────┘
                                        ▼
                    calcularTamanosComunidadesPorTiempo.m / calcularModularidades.m
                    (post-análisis, mismo formato de Particion para los 3 métodos)
```

## Cómo se consiguen los datos (paso ① y ②)

**No hay ningún script en el repo que descargue los datos crudos** — el punto
de partida real del pipeline (`lista_NOUN_*.txt`) se genera con dos pasos
manuales, por afuera de MATLAB/Python:

1. **Descargar el corpus de Google Books Ngrams, versión con POS-tags.**
   Google publica el dataset completo (1-gramas a 5-gramas, por idioma, con
   una versión "tagged" donde cada palabra viene con su categoría gramatical
   pegada como sufijo, p.ej. `dog_NOUN`, `run_VERB`) en
   `https://storage.googleapis.com/books/ngrams/books/datasetsv3.html` (la
   página lista los idiomas disponibles y links de descarga directa; hay
   versiones `2012`, `2019`/`2020`, etc. — los códigos de idioma usados en
   este repo, `en2020`/`es2020`/`ae2020` (American English)/`be2020` (British
   English)/`al2020` (alemán)/`fr2020`/`it2020`/`ru2020`, corresponden a esas
   versiones). Cada idioma viene partido en varios archivos comprimidos
   (shards), nombrados con un patrón tipo `1-00000-of-00024.gz` (el `1-`
   indica 1-gramas).
2. **Filtrar sólo los sustantivos con `grep`** (esto es lo único que queda
   registrado en el código, en la primera celda de `ArmarTIMELINE.m`):
   ```bash
   grep -i -e _NOUN 1-00000-of-00024 > lista_NOUN_1.txt
   ```
   Se corre uno por cada shard descargado, y el resultado (`lista_NOUN_*.txt`)
   es el archivo que espera `LoadFunc.CargoListas`/`Corpus.CargoListas` — ver
   el formato exacto abajo. Este es el paso que el usuario está asumiendo
   **ya hecho** al pedir el código de "armado de la base" (ver también
   `Sustantivos/Code/Pipeline/README.md`).
3. **Totales anuales** (`Data/Totales/Totales_<lang>.txt`, usados para
   normalizar por frecuencia relativa): Google también publica un archivo de
   "total counts" por año (cantidad total de palabras/páginas/libros
   procesados), p.ej.
   `http://storage.googleapis.com/books/ngrams/books/googlebooks-spa-all-totalcounts-20120701.txt`
   (URL de ejemplo tomada de un comentario en `Corpus.m`) — hay que
   reformatearlo a la única línea plana `year,words,pages,books,year,words,...`
   que espera `LoadFunc.CargoTotales`/`Corpus.CargoTotales`.

No se encontró en el repo el script que hace ese reformateo de totales ni el
que descarga/descomprime los shards — si existió, no quedó en
`Sustantivos/Code`.

## Formato de datos, paso a paso

### Entrada: `lista_NOUN_*.txt`
Una línea por palabra (posiblemente con mayúsculas/minúsculas mezcladas y
duplicadas entre archivos), formato Google Ngrams:
```
word_NOUN<TAB>year,count,books<TAB>year,count,books<TAB>...
```
Ejemplo real (formato, no datos reales): `dog_NOUN\t1820,45,12\t1821,52,14\t...`
Se parsea buscando el primer espacio/tab (separa la palabra del resto) y
después con `textscan(...,'%d,%d,%d')`.

### Entrada: `Data/Totales/Totales_<lang>.txt`
Una única línea de texto plano, sin saltos de línea entre registros:
```
year,words,pages,books,year,words,pages,books,...
```
Se parsea con `sscanf(...,'%f,%f,%f,%f')` y se reordena en una matriz de 4
columnas.

### Intermedio: `TIMELINE_<Base>_1.mat` / `_2.mat`
Struct array de MATLAB, `TIMELINE(i)` por palabra, con campos `word`,
`wordorig`, `samples` (conteo por año), `tot` (total acumulado) — y después
del paso de normalización, `freqrel` (`samples` dividido por el total de
palabras del año, desde `Totales_<lang>.txt`).

### Puente con Python: `TIMELINES/Python/<Base>_<indice>.txt`
Un archivo por palabra (¡miles de archivos!), 2 líneas: la palabra, después
los valores de la tendencia SSA separados por espacio. Generado por
`HagoSSA_original.py`, releído por la celda "trends y osc" de
`ArmarTIMELINE.m`. **Esto es justamente lo que la versión limpia
(`Pipeline/`) reemplaza por un único `.mat` compartido** — ver
`Pipeline/README.md`, sección "por qué MATLAB y Python comparten los mismos
.mat".

### Final: `TIMELINE_<Base>_3.mat`
El mismo struct array, ahora con los campos completos: `word`, `wordorig`,
`samples`, `freqrel`, `tot`, `trend` (tendencia SSA), `smoothed` (oscilación
pasabajos = `freqrel - trend`, filtrada). **Esta es la base "lista" que leen
todos los métodos de detección de comunidades** (`AnalisisComsTrends.m`,
`ExtraigoWord.m`, `LouvainCluster.m`).

### Salida de comunidades: `Particion_<Base>_*.mat` / variable `T`/`Part`
- Louvain (`LouvainCluster.m`/`AuxFuncLouv.m`): `SS`, struct indexado por
  ancho de ventana; `SS(k).todo` indexado por gamma; cada uno con
  `.Particion` = matriz (N palabras × T ventanas) con el índice de comunidad
  de cada palabra en cada ventana.
- Jerárquico (`AnalisisComsTrends.m`/`ExtraigoWord.m`): variable `T` (una
  columna, `cluster(...)` de MATLAB) para la partición global, o `S(k).todo(t).T`
  por ventana en el caso de `ExtraigoWord.m`.

Ver `FILTRADO.md` para el detalle línea por línea de cada filtro/colapso
aplicado entre "entrada" y "final".

## El modelo de Boccaletti (`ModeloBoccaletti/`)

A diferencia de `ArmadoDeBases/` y `DeteccionComunidades/`, esto **no
depende de ningún dato real** — es una red sintética de osciladores de fase
usada para poner a prueba el propio método de detección de comunidades,
del paper:

> S. Boccaletti, M. Ivanchenko, V. Latora, A. Pluchino, A. Rapisarda,
> *"Detecting complex network modularity by dynamical clustering"*,
> Phys. Rev. E 75, 045102(R) (2007). https://arxiv.org/abs/physics/0607179

**Ojo**: el repo original tiene en realidad **dos modelos dinámicos
distintos** mezclados en archivos con nombres parecidos. Esta carpeta
copia solo el que de verdad es "el modelo de Boccaletti" (arriba). El
OTRO modelo del repo (`fp_nouns*.m`/`PolarFun.m`/`LoadFunc.LotkaVolterra`/
`LoadFunc.IntegroComunidad*`, no copiado acá) es un oscilador tipo Hopf/
Stuart-Landau ajustado individualmente a cada palabra con datos reales de
frecuencia — un modelo distinto, con otro propósito (generar series
sintéticas por palabra y compararlas contra la sincronización real
observada), que comparte con `AuxFuncBoc.m` solo un par de utilidades
genéricas copiadas y pegadas (`ParOrdenOsc`), no la arquitectura del
modelo.

**El modelo**: cada nodo `i` es un oscilador de fase de Kuramoto con
frecuencia natural `w_i`, acoplado a sus vecinos con un peso `p_ik(t)` que
se ADAPTA con una regla Hebbiana de memoria `T` según cuánto se
sincronizaron las fases `i,k` en el pasado reciente `[t-T, t]`:

```
dθ_i/dt = w_i + λ · Σ_k p_ik(t) · sin(θ_k - θ_i)        (AuxFuncBoc.FasePunto)
p_ik(t) = |I_ik(t)| / Σ_l |I_il(t)|                       (AuxFuncBoc.PesoPunto)
```

Con el tiempo, los pesos se auto-organizan (altos entre nodos que se
sincronizan seguido, bajos entre los que no); esa matriz es la que se usa
para **extraer comunidades** con Louvain (`AuxFuncBoc.HaceLouvain`) — el
experimento es: ¿el método de detección de comunidades recupera bien la
estructura de sincronización de la red?

Archivos incluidos (de los ~20 archivos con "Bocaletti"/"Kuramoto" en el
nombre en el repo original, se eligió el subconjunto esencial — ver nota
al final de esta sección):

- **`AuxFuncBoc.m`** — la clase central: ecuaciones (`FasePunto`/`PesoPunto`),
  integradores RK4 (`RK4Bocaletti3`/`RK4Bocaletti4`, con memoria
  `'Rectangular'` o `'Exponencial'`), generación de redes/condiciones
  iniciales (`Conex`, `DistFrec`, `Cipeso`, `Cifase`), y el puente a Louvain
  (`HaceLouvain`, `ParOrdenPares`, `ParOrdenOsc`).
- **`KuramotoCluster.m`** — driver del *baseline* SIN adaptación (pesos
  fijos y homogéneos, `AuxFuncBoc.RK4Kuramoto`) — el caso de control con el
  que se compara el modelo adaptativo.
- **`BocalettiCluster_Alg_1.m`** — el driver "de producción" end-to-end:
  simula CON acoplamiento adaptativo y corre Louvain sobre el resultado, en
  el mismo script. Pensado para correrse en cluster/HPC como *array job*
  (cada máquina simula un subconjunto de combinaciones `lambda`/`T`) — hay
  5 copias casi idénticas de este archivo en el repo original
  (`BocalettiCluster_Alg_2.m` .. `_6.m`, no incluidas acá por redundantes).
- **`BocLouvCluster.m`** — corre Louvain sobre una simulación *ya hecha*
  (guardada en disco), sin volver a simular — para reprocesar con otros
  parámetros de ventana/gamma.
- **`RK4Bocaletti.m`** — la versión más vieja del integrador RK4,
  probablemente obsoleta (usa una firma de `PesoPunto` distinta a la de
  `AuxFuncBoc.m` y solo la llama un script exploratorio no incluido acá) —
  se incluye por contexto histórico, no como referencia de implementación.

**Entrada**: nada — todo generado sintéticamente dentro del propio script
(`Cifase`, `Cipeso`, `Conex`, `DistFrec`), salvo cuando el driver carga una
condición inicial pre-generada en una corrida anterior (`CondInic_*.mat`,
no incluida). **Salida**: `.mat` con struct `S`/`M`/`Louv`/`SS` — campos
típicos `fases` (T×N), `pesos` (N×K), `C` (vecinos), `wi`, `lambda`, `T`, y
si se corrió Louvain, `Part_sin_post` (N×T, índice de comunidad).

**No incluidos** (por ser bitácoras enormes con mucho código comentado y
rutas rotas, o variantes redundantes — total ~10.500 líneas entre todos):
`Bocaletti.m/2/3/4.m`, `BocalettiCluster.m/2/3/1000.m`, `TestBoc.m`,
`TestBocCluster.m`, `AnalizoNsBoccaletti.m`, `AnalisisBocComs.m`,
`ConstrutyoComparacionNsBocaletti.m`, `AuxFuncBoc2.m` (reparametrización
menor de `AuxFuncBoc.m`), `SincroAdaptAlg.m` (mismo patrón que
`KuramotoCluster.m`), `BocalettiCluster_Alg_2.m`..`_6.m`.

Ver [`Sustantivos/Code/Pipeline/README.md`](../Pipeline/README.md) (sección
"Modelo de Boccaletti") y `Pipeline/matlab/BoccalettiModel.m` /
`Pipeline/python/boccaletti_model.py` para una reimplementación limpia,
documentada y auto-contenida (sin condiciones iniciales precalculadas en
disco), con un demo reproducible: red con 3 comunidades "plantadas" +
Louvain sobre los pesos adaptados, que las recupera exactamente.

## Cómo correr esto (con las limitaciones del código original)

1. Editar las rutas hardcodeadas de cada script (buscar `switch strtrim(hostname)`
   o rutas que empiecen con `/home/alejandro/` o `C:\Users\...`) para que
   apunten a tu propia carpeta de datos.
2. Instalar el toolbox externo [GenLouvain](https://github.com/GenLouvain/GenLouvain)
   (`iterated_genlouvain`) para todo lo de `AuxFuncLouv.m`/`LouvainCluster.m`
   y para `AuxFuncBoc.HaceLouvain` (`ModeloBoccaletti/`).
3. Instalar `pyts` (`pip install pyts`) para `HagoSSA_original.py`.
4. Correr las celdas (`%%`) de cada script **a mano, en orden**, revisando que
   las variables que arma una celda existan antes de correr la siguiente —
   no son scripts de una sola pasada.

## Notas / limitaciones que se preservaron a propósito

- **Rutas absolutas por hostname**: casi todos los scripts arrancan con
  `[~,hostname]=system('hostname'); switch strtrim(hostname) ... end` para
  elegir carpetas según en qué computadora se estén corriendo (con nombres
  de compus específicas: `alejandro`, `coimbra`, `usuario-B460MDS3H`, etc.).
  No hay archivo de configuración centralizado.
- **Dos implementaciones distintas y algo inconsistentes entre sí** para
  cargar/filtrar la base: `LoadFunc.CargoListas` (la que usa el pipeline
  "actual", `ArmarTIMELINE.m`) y `Corpus.CargoListas`/`ColapsoNgram.CargoListas`
  (variantes más viejas, con umbrales ligeramente distintos). Ver `FILTRADO.md`.
- **Bitácoras, no scripts limpios**: `AnalisisComsTrends.m`, `ExtraigoWord.m`
  y buena parte de `ArmarTIMELINE.m` son secuencias largas de celdas `%%`
  con prueba y error, gráficos exploratorios y código comentado — no todo lo
  que hay en esos archivos es parte del pipeline final.
- **Nombres de archivo/carpeta inconsistentes entre scripts** (p.ej.
  `TIMELINE_ALL` vs `TIMELINE_<Base>_3` vs `TIMELINE.words`), reflejo de que
  el proyecto fue cambiando de convención con el tiempo.

Para una versión sin estas limitaciones (rutas centralizadas, un solo
formato de datos, parámetros expuestos, con auto-tests), ver
[`Sustantivos/Code/Pipeline/`](../Pipeline/README.md).
