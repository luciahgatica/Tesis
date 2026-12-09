# Filtrado de sustantivos: todos los pasos, en detalle

Este documento junta, en un solo lugar, **cada filtro/colapso** que el código
original (carpeta [`ArmadoDeBases/`](ArmadoDeBases/)) le aplica a los datos
crudos de Google Books Ngrams antes de que una palabra llegue a la base final
`TIMELINE_<Base>_3.mat`. Se armó leyendo el código fuente directamente (no es
un resumen de memoria) — cada sección dice en qué archivo/función está y cita
la condición exacta.

**Dato importante**: no hay una única implementación. El pipeline "actual"
(el que usa `ArmarTIMELINE.m`) llama a `LoadFunc.m`. Existen además dos
variantes más viejas — `Corpus.m` y `ColapsoNgram.m` (esta última no se
copió a esta carpeta por ser casi idéntica a `LoadFunc.m`, ver nota al
final) — con umbrales ligeramente distintos y, en el caso de `Corpus.m`, un
paso extra (colapso de plurales) que `LoadFunc.m` no tiene. Se documentan
las tres para que quede claro qué usa cada una.

## Orden de los pasos

```
0. Selección de sustantivos (POS-tag _NOUN)     -- externo, grep, antes de MATLAB
1. Filtro de frecuencia/cobertura/forma          -- CargoListas
2. Colapso de mayúsculas                         -- ColapsoMinusculas
3. Filtro de símbolos raros                      -- SacoChirimbolos
4. Colapso de plurales/singulares  [solo Corpus.m] -- ColapsoPlurales
5. Lematización/stemming  [solo ruso]            -- lemas.py
6. Normalización por totales anuales             -- freqrel = samples / total del año
```

Los pasos 1-4 **reducen la cantidad de palabras** (sacan entradas o las
funden entre sí). El paso 5 también funde palabras (agrupa por raíz). El
paso 6 no filtra nada, sólo normaliza — se incluye igual porque es parte del
mismo tramo del pipeline y varios de los pasos anteriores dependen del rango
de años que define el paso 6.

---

## Paso 0 — Selección de sustantivos (externo, antes de MATLAB)

**Dónde**: no está en ningún script MATLAB; es un comando de `grep` que se
corre a mano en una terminal, documentado en la primera celda de
`ArmadoDeBases/ArmarTIMELINE.m`:
```bash
grep -i -e _NOUN 1-0000X-of-0000Y > lista_NOUN_X.txt
```
**Qué hace**: el corpus crudo de Google Ngrams (versión POS-tagged) marca
cada palabra con su categoría gramatical como sufijo (`dog_NOUN`, `run_VERB`,
`red_ADJ`, ...). Este grep se queda sólo con las líneas marcadas `_NOUN`
(case-insensitive, `-i`), shard por shard.

**Este es el filtro que el usuario está asumiendo ya hecho** al pedir el
código de "armado de la base" — todo lo que sigue abajo parte de
`lista_NOUN_*.txt` ya generados.

---

## Paso 1 — Filtro de frecuencia, cobertura y forma (`CargoListas`)

Hay **dos versiones con umbrales distintos**. Ambas leen cada línea de
`lista_NOUN_*.txt`, separan `word_NOUN` del resto, y para cada palabra suman
sus conteos (`samples`) en el rango de años de interés — y sólo la
conservan si cumple TODAS estas condiciones:

### 1a. `LoadFunc.CargoListas` (la que usa el pipeline actual, `ArmarTIMELINE.m`)
Archivo: [`ArmadoDeBases/LoadFunc.m`](ArmadoDeBases/LoadFunc.m)

| Condición | Umbral |
|---|---|
| Frecuencia total en el rango `[desde,hasta]` | `total >= cota` (`cota` es un parámetro, ej. `1E6` en `ArmarTIMELINE.m`) |
| Cobertura de años con datos | `>= 95%` de los años del rango (`length(years(index)) >= length(desde:hasta)*.95`) |
| Longitud mínima de la palabra | `> 1` carácter (o sea, ≥ 2) |
| Primer carácter | no puede ser un dígito (`~ismember(word(1),'0123456789')`) — **no exige que sea letra, sólo que no sea número** |
| Símbolo punto | la palabra no puede contener `.` |

### 1b. `Corpus.CargoListas` / `ColapsoNgram.CargoListas` (variantes más viejas)
Archivo: [`ArmadoDeBases/Corpus.m`](ArmadoDeBases/Corpus.m)

| Condición | Umbral |
|---|---|
| Frecuencia total en el rango | `total >= cota` (ej. `cota = 90000` en el constructor de `Corpus.m`; en `ColapsoNgram.m` es un **vector** `cota` con un umbral por año, no un único número) |
| Cobertura de años con datos | `> 30 años` con dato (no un %, un conteo absoluto) |
| Longitud mínima de la palabra | `> 2` caracteres (o sea, ≥ 3 — más estricto que `LoadFunc`) |
| Primer carácter | tiene que estar en la lista explícita `'abcdefghijklmnñopqrstuvwxyz'` (**exige letra minúscula, incluye la ñ**, distinto del criterio "no es dígito" de `LoadFunc`) |
| Símbolo punto | igual que 1a, no puede contener `.` |

**Por qué importa la diferencia**: con `LoadFunc` una palabra que empiece
con una letra rara (acentuada, símbolo Unicode) puede colarse y se limpia
recién en el paso 3 (`SacoChirimbolos`); con `Corpus`/`ColapsoNgram` se
descarta ya en este primer filtro. Los umbrales de cobertura tampoco son
comparables directamente (95% relativo vs. 30 años absolutos) — con rangos
de 200 años (1820-2019) el criterio de `LoadFunc` es más estricto (190 años
mínimo) que el de `Corpus`/`ColapsoNgram` (30 años mínimo).

---

## Paso 2 — Colapso de mayúsculas (`ColapsoMinusculas`)

Archivos: `LoadFunc.m`, `Corpus.m`, `ColapsoNgram.m` (las tres tienen una
copia casi idéntica de este método).

**Qué hace**: agrupa las entradas que sólo difieren en mayúsculas/minúsculas
(p.ej. `Gato`, `gato`, `GATO` aparecen como 3 palabras distintas en el
Ngrams crudo porque Google no las normaliza) y las funde en una sola,
**sumando** sus series de `samples` año a año y concatenando la lista de
formas originales (`wordorig`). No descarta ninguna palabra, sólo reduce la
cantidad de entradas fundiendo duplicados por case.

---

## Paso 3 — Símbolos raros por idioma (`SacoChirimbolos`)

Archivos: `LoadFunc.m`, `Corpus.m`, `ColapsoNgram.m`. Descarta cualquier
palabra que matchee el patrón de su idioma (`regexp`, se elimina si hay
**al menos una** coincidencia):

| Idioma(s) (código del repo) | Patrón (regex) | Saca |
|---|---|---|
| `en2020` `ae2020` `be2020` `en2012` `ae2012` `be2012` `fe2020` | `[0-9.'æé]` | dígitos, punto, apóstrofo, æ, é |
| `es2020` `es2012` | `[.]` (`LoadFunc`/`ColapsoNgram`) — `[.*]` en la versión más nueva de `LoadFunc.m` | punto (y asterisco en la versión nueva) |
| `al2020` (alemán) | `[.]` / `[.*]` | punto (y asterisco en la versión nueva) |
| `it2020` (italiano) | `['.-]` / `['.-*]` | apóstrofo, punto, guion (y asterisco en la versión nueva) |
| `fr2020` (francés) | `[0-9.œ]` | dígitos, punto, œ |

(La "versión nueva" es la que quedó en `LoadFunc.m` al momento de este
review — agrega `*` a la lista de símbolos a sacar en varios idiomas
respecto de la versión que tienen `Corpus.m`/`ColapsoNgram.m`.)

**Nota**: no hay patrón definido para `ru2020` (ruso) en ninguna de las tres
clases — para ese idioma el único filtro/normalización adicional es el
stemming (paso 5).

---

## Paso 4 — Colapso de plurales/singulares (`ColapsoPlurales`, SOLO en `Corpus.m`)

Archivo: [`ArmadoDeBases/Corpus.m`](ArmadoDeBases/Corpus.m), método
`ColapsoPlurales`. **`LoadFunc.m` NO tiene este paso** — el pipeline actual
(`ArmarTIMELINE.m`) no colapsa plurales; cada forma singular/plural queda
como palabra separada en `TIMELINE_<Base>_3.mat`.

Aplica reglas de sufijo EN ORDEN, cada una funde la forma que matchea el
sufijo con la palabra resultante de aplicarle el reemplazo (si esa palabra
ya existe en la base, suma las series; si no, la deja como está):

| Orden | Idiomas | Sufijo → reemplazo | Ejemplo |
|---|---|---|---|
| 1 | `es2020` `es2012` | `ces` → `z` | *veces → vez* |
| 1 | `en2012` `en2020` `ae2020` `be2020` `fe2020` | `ies` → `y` | *properties → property* |
| 2 (sólo inglés) | ídem | lista de excepciones irregulares desde `Data/EN_PluralesIrregulares.xlsx` (tabla `singular`/`plural`) | *men → man* |
| 3 | todos los de arriba | `s` → `''` | *cats → cat*, *casas → casa* |
| 4 | todos los de arriba | `es` → `''` | *taxes → tax*, *virtudes → virtud* |

Para las reglas 3 y 4 (las más agresivas, sufijos de una sola letra) se
excluyen explícitamente los pares marcados como colapso incorrecto en
`Data/EN_PluralesMalColapsados.xlsx` (para no fundir, por ejemplo, una
palabra que termina en "s" pero no es plural de otra existente).

**Orden de aplicación real dentro del método**: primero se ordenan las
palabras alfabéticamente (`sort`), después se corren las reglas 1 y 2 (si
aplican al idioma), y por último las reglas 3 y 4 en una segunda pasada
(usando la tabla de excepciones `EN_PluralesMalColapsados.xlsx` para las
dos).

**Impacto observado** (comentarios literales dejados en `Corpus.m`, valores
de ejemplo de una corrida real del autor, no recalculados acá):
- Español: **10518 → 8064** palabras (colapsando minúsculas + plurales)
- Inglés: **23524 → 18322** palabras

---

## Paso 5 — Lematización/stemming (`lemas.py`, sólo ruso)

Archivo: [`ArmadoDeBases/lemas.py`](ArmadoDeBases/lemas.py). El ruso tiene
muchas más formas flexivas por sustantivo de las que una lista de reglas de
sufijo puede cubrir a mano, así que en vez de `ColapsoPlurales` se usa un
stemmer (`nltk.stem.SnowballStemmer("russian")`) sobre la lista completa de
palabras, y después se agrupan (fuera de este script, en MATLAB) las que
terminan con la misma raíz — mismo efecto que el paso 4 pero automático y
sin reglas explícitas.

---

## Paso 6 — Normalización por totales anuales (no es un filtro)

Se calcula `freqrel = samples / total_de_palabras_del_año`, usando
`Data/Totales/Totales_<lang>.txt` (`CargoTotales` en `LoadFunc.m`/`Corpus.m`).
No descarta ni funde palabras, pero es el paso que hace comparables las
series entre sí (una palabra con 1000 apariciones en un año con pocos libros
digitalizados puede ser más "frecuente" relativamente que una con 5000 en un
año con muchísimos libros). Es el dato (`freqrel`) sobre el que después se
corre la SSA (`trend`/`smoothed`) y, más adelante, la detección de
comunidades.

---

## Resumen: qué usa el pipeline "actual" vs. las variantes

| Paso | `LoadFunc.m` (pipeline actual, `ArmarTIMELINE.m`) | `Corpus.m` (variante alternativa) |
|---|---|---|
| 1. Frecuencia/cobertura/forma | ✅ (cota global, cobertura 95%, ≥2 letras, no-dígito) | ✅ (cota global o por año, ≥30 años, ≥3 letras, alfabético estricto) |
| 2. Colapso mayúsculas | ✅ | ✅ |
| 3. Símbolos raros | ✅ | ✅ (versión ligeramente distinta, sin `*`) |
| 4. Colapso de plurales | ❌ **no está** | ✅ |
| 5. Stemming (ruso) | ✅ (vía `lemas.py`, paso separado) | — (no visto en `Corpus.m`) |
| 6. Normalización | ✅ | ✅ |

Si necesitás que la base final tenga plurales colapsados y estás partiendo
del pipeline actual, hay que agregar el paso 4 a mano (portando
`Corpus.ColapsoPlurales`) — no se ejecuta solo por correr `ArmarTIMELINE.m`.
La versión limpia en [`Pipeline/`](../Pipeline/README.md) sí lo incluye,
como paso opcional (`--enable-plural-collapse` / `EnablePluralCollapse`).

## Nota sobre `ColapsoNgram.m`

Existe una tercera clase, `Sustantivos/Code/ColapsoNgram.m`, con
`CargoListas`/`ColapsoMinusculas`/`SacoChirimbolos` prácticamente idénticos a
los de `Corpus.m` (mismos umbrales de la tabla 1b, misma versión de
`SacoChirimbolos` sin `*`) pero sin el paso de colapso de plurales ni el
resto de la lógica de carga de totales/ordenamiento que tiene `Corpus.m`. No
se copió a esta carpeta por no aportar nada que `Corpus.m` no tenga ya
documentado acá; se menciona por transparencia, en caso de que aparezca
referenciado en otro script del repo.
