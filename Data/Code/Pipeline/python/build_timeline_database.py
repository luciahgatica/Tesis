#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_timeline_database.py
============================

Arma la base "TIMELINE_<Base>.parquet" (serie temporal de frecuencia relativa
+ tendencia/oscilacion SSA por palabra, en formato DataFrame "largo" -- una
fila por palabra x anio, ver timeline_io.py) a partir de las listas de
sustantivos YA DESCARGADAS de Google Books Ngrams y YA FILTRADAS a
sustantivos (archivos "lista_NOUN_*.txt", producidos externamente con
`grep -i -e _NOUN archivo_ngrams > lista_NOUN_XX.txt`).

La salida de este script SIEMPRE es un DataFrame/.parquet -- es la
convencion del lado Python del pipeline (el lado MATLAB sigue generando
.mat, ver matlab/TimelineBuilder.m). El unico lugar donde este script todavia
lee/escribe .mat es el modo `--resume-from`, que es justamente el punto de
intercambio con MATLAB (ver mas abajo).

Equivalente prolijo/documentado de la bitacora `ArmarTIMELINE.m` +
`LoadFunc.CargoListas/ColapsoMinusculas/SacoChirimbolos` +
`HagoSSA.ipynb` (que hoy hacen lo mismo a mano, en varios pasos manuales con
cientos de archivos .txt intermedios de intercambio).

Pipeline (cada paso es una funcion independiente, todas opcionales salvo
carga/normalizacion/SSA):

    1. load_noun_lists       -> parsea lista_NOUN_*.txt
    2. filter_by_frequency   -> [opcional] igual criterio que CargoListas
                                 (apagado por default: se asume que las
                                 listas ya vienen filtradas, como pidio el
                                 usuario)
    3. collapse_case         -> junta 'Gato'/'gato'/'GATO' (ColapsoMinusculas)
    4. remove_symbols        -> saca simbolos raros por idioma (SacoChirimbolos)
    5. collapse_plurals      -> [opcional] singular/plural por sufijo (best-effort)
    6. stem_words            -> [opcional, NUEVO] lematizacion/stemming con
                                 NLTK SnowballStemmer (antes era el script
                                 suelto lemas.py que habia que correr a mano)
    7. compute_relative_frequency -> freqrel = samples / total_palabras_del_anio
    8. run_ssa                -> pyts.decomposition.SingularSpectrumAnalysis
                                  -> trend; low-pass de (freqrel-trend) -> smoothed
    9. timeline_io.save_timeline_dataframe -> TIMELINE_<Base>.parquet (formato largo)

Uso tipico:

    python build_timeline_database.py \
        --datadir /ruta/es2020/raw/ --totales ../../Data/Totales/Totales_es2020.txt \
        --language es2020 --base Spanish --year-from 1820 --year-to 2019 \
        --enable-stemming --out data/TIMELINE_Spanish.parquet

Autotest con datos sinteticos (no requiere datos reales ni conexion a
internet, salvo la primera vez que se usa NLTK -- SnowballStemmer no
necesita descargar nada):

    python build_timeline_database.py --demo

Para los 7 TIMELINE_<Base>_3.mat reales que ya existen en Data/TIMELINES/
(American/British/COHA/French/German/Italian/Spanish), NO hace falta
correr este script -- ya estan armados. Para convertirlos a parquet sin
rehacer el pipeline, ver convert_real_timelines_to_parquet.py (mismo folder).
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys
import warnings
from collections import defaultdict

import numpy as np

from timeline_io import save_timeline_dataframe

# ---------------------------------------------------------------------------
# 1. Carga de listas crudas (ya filtradas a sustantivos, formato Google Ngrams)
# ---------------------------------------------------------------------------

def load_noun_lists(datadir, pattern="lista_NOUN_*.txt"):
    """Parsea los archivos `lista_NOUN_*.txt` de `datadir`.

    Formato de cada linea (estandar de Google Ngrams POS-tagged):
        word_NOUN<TAB>year,count,books<TAB>year,count,books...

    Devuelve una lista de dicts: {'wordorig', 'word', 'years', 'samples', 'books'}.
    `word` = wordorig en minusculas y sin el sufijo '_NOUN'.
    """
    entries = []
    files = sorted(glob.glob(os.path.join(datadir, pattern)))
    if not files:
        raise FileNotFoundError(f"No se encontraron archivos '{pattern}' en {datadir}")
    for fname in files:
        with open(fname, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                first_space = line.find(" ")
                if first_space == -1:
                    first_space = line.find("\t")
                if first_space == -1:
                    continue
                wordorig = line[:first_space]
                rest = line[first_space + 1:]
                years, samples, books = [], [], []
                # Los triples "year,count,books" pueden venir separados por
                # TAB (formato original de Google) o por coma corrida.
                tokens = re.split(r"[\t]", rest)
                nums = []
                for tok in tokens:
                    nums.extend(tok.split(","))
                nums = [n for n in nums if n != ""]
                for i in range(0, len(nums) - 2, 3):
                    try:
                        years.append(int(nums[i]))
                        samples.append(int(nums[i + 1]))
                        books.append(int(nums[i + 2]))
                    except ValueError:
                        continue
                word = wordorig.lower().replace("_noun", "")
                entries.append({
                    "wordorig": wordorig.replace("_NOUN", ""),
                    "word": word,
                    "years": np.array(years, dtype=int),
                    "samples": np.array(samples, dtype=int),
                    "books": np.array(books, dtype=int),
                })
        print(f"[load_noun_lists] {os.path.basename(fname)}: {len(entries)} palabras acumuladas")
    return entries


def load_totales(path):
    """Lee `Data/Totales/Totales_<lang>.txt`: una linea con
    'year,words,pages,books,year,words,pages,books,...' repetido.
    Devuelve dict con arrays 'year','words','pages','books'."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read().strip()
    nums = [float(x) for x in re.split(r"[,\s]+", text) if x != ""]
    nums = np.array(nums).reshape(-1, 4)
    return {
        "year": nums[:, 0].astype(int),
        "words": nums[:, 1],
        "pages": nums[:, 2],
        "books": nums[:, 3],
    }


# ---------------------------------------------------------------------------
# grilla comun de anios: todo entry pasa a un vector denso (year_from..year_to)
# ---------------------------------------------------------------------------

def align_to_year_grid(entries, year_from, year_to):
    """Convierte los (years, samples) dispersos de cada entrada en una unica
    matriz densa (N palabras x T anios), rellenando con 0 los anios sin dato
    -- mismo criterio que el `aux` de LoadFunc.CargoListas."""
    years = np.arange(year_from, year_to + 1)
    t = len(years)
    n = len(entries)
    matrix = np.zeros((n, t))
    coverage = np.zeros(n)
    for i, e in enumerate(entries):
        mask = (e["years"] >= year_from) & (e["years"] <= year_to)
        idx = e["years"][mask] - year_from
        matrix[i, idx] = e["samples"][mask]
        coverage[i] = mask.sum() / t
    words = [e["word"] for e in entries]
    wordorig = [e["wordorig"] for e in entries]
    return years, words, wordorig, matrix, coverage


# ---------------------------------------------------------------------------
# 2. Filtro de frecuencia/presencia (OPCIONAL -- apagado por defecto porque
#    se asume que las listas ya vienen filtradas a sustantivos validos)
# ---------------------------------------------------------------------------

def filter_by_frequency(words, wordorig, matrix, coverage, min_total=1e6,
                         min_year_frac=0.95, min_len=2):
    """Reimplementa el criterio de `CargoListas`/`ColapsoNgram`: frecuencia
    total minima, cobertura minima de anios, longitud minima, primer
    caracter alfabetico, sin puntos en la palabra."""
    totals = matrix.sum(axis=1)
    keep = []
    for i, w in enumerate(words):
        if totals[i] < min_total:
            continue
        if coverage[i] < min_year_frac:
            continue
        if len(w) < min_len:
            continue
        if not w[:1].isalpha():
            continue
        if "." in w:
            continue
        keep.append(i)
    print(f"[filter_by_frequency] {len(keep)}/{len(words)} palabras pasan el filtro")
    keep = np.array(keep, dtype=int)
    return [words[i] for i in keep], [wordorig[i] for i in keep], matrix[keep], coverage[keep]


# ---------------------------------------------------------------------------
# 3. Colapso de mayusculas/minusculas duplicadas
# ---------------------------------------------------------------------------

def collapse_case(words, wordorig, matrix, extra=None):
    """Une entradas que solo difieren en mayusculas (p.ej. 'Gato'/'gato'),
    sumando sus series -- equivalente a LoadFunc.ColapsoMinusculas.

    `extra`, si se pasa (p.ej. la matriz `freqrel` ademas de `samples`), se
    colapsa con el mismo agrupamiento y se devuelve como cuarto elemento
    -- asi cualquier paso que junte filas (colapso de mayusculas, plurales o
    stemming) mantiene sincronizadas todas las matrices derivadas."""
    groups = defaultdict(list)
    for i, w in enumerate(words):
        groups[w.lower()].append(i)
    new_words, new_wordorig, rows, extra_rows = [], [], [], []
    for w, idxs in groups.items():
        new_words.append(w)
        variants = []
        for i in idxs:
            wo = wordorig[i]
            variants.extend(wo.split(",") if isinstance(wo, str) else [wo])
        new_wordorig.append(",".join(sorted(set(variants))))
        rows.append(matrix[idxs].sum(axis=0))
        if extra is not None:
            extra_rows.append(extra[idxs].sum(axis=0))
    print(f"[collapse_case] {len(words)} -> {len(new_words)} palabras")
    if extra is not None:
        return new_words, new_wordorig, np.vstack(rows), np.vstack(extra_rows)
    return new_words, new_wordorig, np.vstack(rows)


# ---------------------------------------------------------------------------
# 4. Simbolos raros por idioma (equivalente a SacoChirimbolos)
# ---------------------------------------------------------------------------

# Mismo criterio que LoadFunc.SacoChirimbolos, expresado como diccionario en
# vez de switch/case (mas facil de extender a idiomas nuevos).
SYMBOL_PATTERNS = {
    "en2020": r"[0-9.'æé]", "ae2020": r"[0-9.'æé]",
    "be2020": r"[0-9.'æé]", "en2012": r"[0-9.'æé]",
    "ae2012": r"[0-9.'æé]", "be2012": r"[0-9.'æé]",
    "fe2020": r"[0-9.'æé]",
    "es2020": r"[.*]", "es2012": r"[.*]",
    "al2020": r"[.*]",
    "it2020": r"[''.\-*]",
    "fr2020": r"[0-9.œ]",
}


def remove_symbols(words, wordorig, matrix, language):
    """Descarta palabras con simbolos no deseados para el idioma dado."""
    pattern = SYMBOL_PATTERNS.get(language)
    if pattern is None:
        warnings.warn(f"No hay patron de simbolos definido para '{language}', no se filtra nada")
        return words, wordorig, matrix
    regex = re.compile(pattern)
    keep = [i for i, w in enumerate(words) if not regex.search(w)]
    print(f"[remove_symbols] {len(keep)}/{len(words)} palabras quedan tras sacar simbolos ({language})")
    keep = np.array(keep, dtype=int)
    return [words[i] for i in keep], [wordorig[i] for i in keep], matrix[keep]


# ---------------------------------------------------------------------------
# 5. Colapso de plurales/singulares (OPCIONAL, best-effort)
# ---------------------------------------------------------------------------

# Reglas de sufijo (orden = prioridad, primera que matchea gana).
# Aproximacion best-effort de lo que hacia ColapsoPlurales por idioma; para
# idiomas sin reglas conocidas (alemán/italiano/ruso) esta funcion es no-op
# salvo que se pase un diccionario de excepciones `exceptions` (palabra ->
# singular), cargado por ejemplo desde Data/<LANG>_PluralesIrregulares.xlsx.
PLURAL_SUFFIX_RULES = {
    "es2020": [("ces", "z"), ("es", ""), ("s", "")],
    "es2012": [("ces", "z"), ("es", ""), ("s", "")],
    "en2020": [("ies", "y"), ("es", ""), ("s", "")],
    "ae2020": [("ies", "y"), ("es", ""), ("s", "")],
    "be2020": [("ies", "y"), ("es", ""), ("s", "")],
}
# sufijos que NO hay que tocar aunque terminen en 's' (para no romper
# palabras que no son plurales: 'gas', 'bus', 'analysis', etc.)
PLURAL_SUFFIX_GUARD = ("ss", "us", "is", "ous")


def collapse_plurals(words, wordorig, matrix, language, exceptions=None):
    """Colapsa plurales regulares a su singular y suma las series. Si se
    pasa `exceptions` (dict palabra->singular), tiene prioridad sobre la
    regla de sufijo (para los plurales irregulares)."""
    rules = PLURAL_SUFFIX_RULES.get(language, [])
    exceptions = exceptions or {}
    if not rules and not exceptions:
        warnings.warn(f"No hay reglas de plural para '{language}', no se colapsa nada")
        return words, wordorig, matrix

    def singularize(w):
        if w in exceptions:
            return exceptions[w]
        if w.endswith(PLURAL_SUFFIX_GUARD):
            return w
        for suf, rep in rules:
            if w.endswith(suf) and len(w) - len(suf) + len(rep) >= 2:
                return w[: -len(suf)] + rep
        return w

    singulars = [singularize(w) for w in words]
    return collapse_case(singulars, wordorig, matrix)


# ---------------------------------------------------------------------------
# 6. Lematizacion / stemming (NUEVO -- antes era el script suelto lemas.py)
# ---------------------------------------------------------------------------

# Mapeo codigo de idioma del proyecto (prefijo antes del anio, p.ej. 'es2020')
# -> nombre de idioma que espera NLTK SnowballStemmer.
STEMMER_LANGUAGE = {
    "en": "english", "ae": "english", "be": "english", "fe": "english",
    "es": "spanish", "fr": "french", "al": "german", "it": "italian", "ru": "russian",
}


def stem_words(words, wordorig, matrix, language, extra=None):
    """Aplica NLTK SnowballStemmer (mismo criterio que lemas.py) y colapsa
    las palabras que terminan compartiendo raiz, sumando sus series. Ver
    `collapse_case` para el uso de `extra`."""
    try:
        from nltk.stem import SnowballStemmer
    except ImportError as exc:
        raise ImportError("Falta nltk (pip install nltk) para --enable-stemming") from exc

    lang_name = STEMMER_LANGUAGE.get(language[:2])
    if lang_name is None:
        warnings.warn(f"No hay stemmer definido para el idioma '{language}', no se lematiza nada")
        return (words, wordorig, matrix, extra) if extra is not None else (words, wordorig, matrix)

    stemmer = SnowballStemmer(lang_name)
    stems = [stemmer.stem(w) for w in words]
    print(f"[stem_words] idioma={lang_name}")
    return collapse_case(stems, wordorig, matrix, extra=extra)


# ---------------------------------------------------------------------------
# 7. Frecuencia relativa
# ---------------------------------------------------------------------------

def compute_relative_frequency(matrix, years, totales):
    """freqrel[i, t] = samples[i, t] / total_palabras_del_anio_t."""
    idx = np.searchsorted(totales["year"], years)
    if not np.array_equal(totales["year"][idx], years):
        raise ValueError("El archivo de totales no cubre todos los anios pedidos")
    denom = totales["words"][idx]
    return matrix / denom[np.newaxis, :]


# ---------------------------------------------------------------------------
# 8. SSA (tendencia) + pasabajos (oscilacion suavizada)
# ---------------------------------------------------------------------------

def default_oscillation_cutoff():
    """Reproduce el umbral de pasabajos usado en el bloque 'trends y osc' de
    ArmarTIMELINE.m:  fcosc = sort(linspace(2*pi/(2*pi*1.001), 2*pi/350, 40))(13)
    Devuelve la frecuencia de corte en ciclos/anio (fs = 1 muestra/anio)."""
    angular = np.sort(np.linspace(2 * np.pi / (2 * np.pi * 1.001), 2 * np.pi / 350, 40))
    fcosc = angular[12]  # indice 13 (1-based, MATLAB) == 12 (0-based, Python)
    return fcosc / (2 * np.pi)


def run_ssa(freqrel, window_size=110):
    """Descompone cada fila de `freqrel` (N x T) en tendencia via Singular
    Spectrum Analysis (pyts), igual que HagoSSA.ipynb. Devuelve `trend`
    (N x T), el primer grupo de la SSA (groups='auto')."""
    from pyts.decomposition import SingularSpectrumAnalysis

    n, t = freqrel.shape
    if window_size >= t:
        raise ValueError(f"ssa_window ({window_size}) debe ser menor que la cantidad de anios ({t})")
    trend = np.zeros_like(freqrel)
    ssa = SingularSpectrumAnalysis(window_size=window_size, groups="auto")
    for i in range(n):
        x_ssa = ssa.fit_transform(freqrel[i].reshape(1, -1))
        trend[i] = x_ssa[0, 0]
        if (i + 1) % 500 == 0 or i + 1 == n:
            print(f"[run_ssa] {i + 1}/{n}")
    return trend


def lowpass_filter(x, cutoff, fs=1.0, order=4):
    """Filtro pasabajos Butterworth de fase cero (equivalente aproximado al
    `lowpass(x, fcosc)` de MATLAB usado sobre la oscilacion cruda)."""
    from scipy.signal import butter, filtfilt

    nyq = fs / 2.0
    wn = min(cutoff / nyq, 0.99)
    b, a = butter(order, wn, btype="low")
    return np.vstack([filtfilt(b, a, row) for row in x])


# ---------------------------------------------------------------------------
# Orquestador
# ---------------------------------------------------------------------------

def _finalize(base_name, years, words, wordorig, matrix, freqrel, ssa_window, lowpass_cutoff):
    """Paso final comun a `build_timeline` y `finish_from_raw`: corre SSA,
    filtra la oscilacion, ordena de mas a menos frecuente (como
    ArmarTIMELINE.m) y arma el dict listo para `timeline_io.save_timeline`."""
    tot = matrix.sum(axis=1)
    trend = run_ssa(freqrel, window_size=ssa_window)
    cutoff = lowpass_cutoff if lowpass_cutoff is not None else default_oscillation_cutoff()
    smoothed = lowpass_filter(freqrel - trend, cutoff)

    order = np.argsort(-tot)
    return {
        "base": base_name, "years": years,
        "word": [words[i] for i in order], "wordorig": [wordorig[i] for i in order],
        "samples": matrix[order], "freqrel": freqrel[order], "tot": tot[order],
        "trend": trend[order], "smoothed": smoothed[order],
    }


def build_timeline(datadir, totales_path, language, base_name, year_from, year_to,
                    enable_freq_filter=False, min_total=1e6, min_year_frac=0.95,
                    enable_plural_collapse=False, plural_exceptions=None,
                    enable_stemming=False,
                    ssa_window=110, lowpass_cutoff=None):
    """Pipeline completo, standalone: parsea las listas crudas y arma la
    base entera (pasos 1-8). Devuelve un dict listo para
    `timeline_io.save_timeline` (ver ese modulo para el esquema de campos)."""
    entries = load_noun_lists(datadir)
    years, words, wordorig, matrix, coverage = align_to_year_grid(entries, year_from, year_to)

    if enable_freq_filter:
        words, wordorig, matrix, coverage = filter_by_frequency(
            words, wordorig, matrix, coverage, min_total=min_total, min_year_frac=min_year_frac)

    words, wordorig, matrix = collapse_case(words, wordorig, matrix)
    words, wordorig, matrix = remove_symbols(words, wordorig, matrix, language)

    if enable_plural_collapse:
        words, wordorig, matrix = collapse_plurals(words, wordorig, matrix, language, plural_exceptions)

    if enable_stemming:
        words, wordorig, matrix = stem_words(words, wordorig, matrix, language)

    totales = load_totales(totales_path)
    freqrel = compute_relative_frequency(matrix, years, totales)

    return _finalize(base_name, years, words, wordorig, matrix, freqrel, ssa_window, lowpass_cutoff)


def finish_from_raw(raw_path, language=None, enable_stemming=False, ssa_window=110, lowpass_cutoff=None):
    """Modo de INTERCAMBIO con MATLAB: retoma una base "cruda" ya armada por
    `TimelineBuilder.m` (pasos 1-7: carga, filtro, colapso de mayusculas/
    simbolos/plurales, normalizacion -- todo en MATLAB, guardado en el mismo
    formato .mat que `timeline_io.save_timeline`, con `trend`/`smoothed`
    todavia en cero) y termina el pipeline en Python: stemming opcional
    (paso 6, NLTK) + SSA (paso 8, pyts). Devuelve el dict final listo para
    guardar."""
    from timeline_io import load_timeline

    tl = load_timeline(raw_path)
    words, wordorig = tl["word"], tl["wordorig"]
    matrix, freqrel = tl["samples"], tl["freqrel"]

    if enable_stemming:
        if not language:
            raise ValueError("--language es requerido junto con --enable-stemming")
        words, wordorig, matrix, freqrel = stem_words(words, wordorig, matrix, language, extra=freqrel)

    return _finalize(tl["base"], tl["years"], words, wordorig, matrix, freqrel, ssa_window, lowpass_cutoff)


# ---------------------------------------------------------------------------
# Demo / autotest con datos sinteticos (no requiere datos reales)
# ---------------------------------------------------------------------------

def _write_synthetic_raw(datadir, language, year_from, year_to):
    os.makedirs(datadir, exist_ok=True)
    rng = np.random.default_rng(42)
    years = np.arange(year_from, year_to + 1)
    words = ["Gato", "gato", "Perros", "perro", "casa1", "ideas", "luz"]
    with open(os.path.join(datadir, "lista_NOUN_00.txt"), "w", encoding="utf-8") as fh:
        for w in words:
            base_level = rng.uniform(50, 500)
            trend = base_level * (1 + 0.3 * np.sin(np.linspace(0, 3, len(years))))
            samples = np.maximum(0, (trend + rng.normal(0, 10, len(years)))).astype(int)
            triples = "\t".join(f"{y},{s},{max(1, s // 5)}" for y, s in zip(years, samples))
            fh.write(f"{w}_NOUN {triples}\n")


def _write_synthetic_totales(path, year_from, year_to):
    years = np.arange(year_from, year_to + 1)
    parts = []
    for y in years:
        parts.append(f"{y},1000000,50000,2000")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(parts))


def demo():
    import tempfile

    year_from, year_to = 1900, 1960  # rango chico para que el SSA (window=20) sea rapido
    with tempfile.TemporaryDirectory() as d:
        datadir = os.path.join(d, "raw")
        totales_path = os.path.join(d, "Totales_demo.txt")
        _write_synthetic_raw(datadir, "es2020", year_from, year_to)
        _write_synthetic_totales(totales_path, year_from, year_to)

        tl = build_timeline(
            datadir=datadir, totales_path=totales_path, language="es2020", base_name="Demo",
            year_from=year_from, year_to=year_to,
            enable_freq_filter=False, enable_plural_collapse=True, enable_stemming=True,
            ssa_window=20,
        )
        out_path = os.path.join(d, "TIMELINE_Demo.parquet")
        save_timeline_dataframe(out_path, tl)

        from timeline_io import load_timeline_dataframe
        back = load_timeline_dataframe(out_path)
        assert back["samples"].shape[1] == (year_to - year_from + 1)
        assert len(back["word"]) == back["samples"].shape[0]
        assert np.isfinite(back["trend"]).all()
        print(f"[demo] palabras finales: {back['word']}")
        print("[demo] build_timeline_database: OK (pipeline completo corrido con datos sinteticos)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--demo", action="store_true", help="corre un autotest con datos sinteticos y sale")
    parser.add_argument("--datadir", help="carpeta con lista_NOUN_*.txt")
    parser.add_argument("--totales", help="ruta a Totales_<lang>.txt")
    parser.add_argument("--language", help="codigo de idioma del proyecto, p.ej. es2020")
    parser.add_argument("--base", help="nombre de la base de salida, p.ej. Spanish")
    parser.add_argument("--year-from", type=int, default=1820)
    parser.add_argument("--year-to", type=int, default=2019)
    parser.add_argument("--out", help="ruta de salida TIMELINE_<Base>.parquet (formato largo, ver timeline_io.py)")
    parser.add_argument("--enable-freq-filter", action="store_true")
    parser.add_argument("--min-total", type=float, default=1e6)
    parser.add_argument("--min-year-frac", type=float, default=0.95)
    parser.add_argument("--enable-plural-collapse", action="store_true")
    parser.add_argument("--enable-stemming", action="store_true")
    parser.add_argument("--ssa-window", type=int, default=110)
    parser.add_argument("--lowpass-cutoff", type=float, default=None)
    parser.add_argument("--resume-from",
                         help="en vez de partir de lista_NOUN_*.txt, retoma una base 'cruda' ya armada "
                              "por matlab/TimelineBuilder.m (mismo .mat, con trend/smoothed en cero) y "
                              "solo corre stemming (opcional) + SSA. Con esta opcion no hacen falta "
                              "--datadir/--totales/--year-from/--year-to (ya vienen del .mat crudo)")
    args = parser.parse_args()

    if args.demo:
        demo()
        return

    if args.resume_from:
        if not args.out:
            parser.error("--out es requerido junto con --resume-from")
        tl = finish_from_raw(args.resume_from, language=args.language, enable_stemming=args.enable_stemming,
                              ssa_window=args.ssa_window, lowpass_cutoff=args.lowpass_cutoff)
        save_timeline_dataframe(args.out, tl)
        print(f"[main] (resume-from) Guardado {args.out} ({len(tl['word'])} palabras x {len(tl['years'])} anios)")
        return

    missing = [a for a in ("datadir", "totales", "language", "base", "out") if getattr(args, a) is None]
    if missing:
        parser.error(f"Faltan argumentos requeridos: {', '.join('--' + m for m in missing)} (o usa --demo)")

    tl = build_timeline(
        datadir=args.datadir, totales_path=args.totales, language=args.language, base_name=args.base,
        year_from=args.year_from, year_to=args.year_to,
        enable_freq_filter=args.enable_freq_filter, min_total=args.min_total, min_year_frac=args.min_year_frac,
        enable_plural_collapse=args.enable_plural_collapse, enable_stemming=args.enable_stemming,
        ssa_window=args.ssa_window, lowpass_cutoff=args.lowpass_cutoff,
    )
    save_timeline_dataframe(args.out, tl)
    print(f"[main] Guardado {args.out} ({len(tl['word'])} palabras x {len(tl['years'])} anios)")


if __name__ == "__main__":
    main()
