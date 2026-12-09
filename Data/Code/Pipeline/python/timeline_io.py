#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
timeline_io.py
================

Lectura/escritura de la base "TIMELINE" (serie temporal de frecuencia por
palabra + descomposicion en tendencia/oscilacion), en DOS formatos:

  - .mat (funciones save_timeline/load_timeline): formato de INTERCAMBIO con
    MATLAB (ver matlab/TimelineBuilder.m). Los scripts MATLAB del pipeline
    siempre leen/escriben .mat.
  - .parquet (funciones save_timeline_dataframe/load_timeline_dataframe):
    formato FINAL del lado Python -- build_timeline_database.py guarda el
    resultado como parquet (DataFrame "largo", una fila por palabra x anio),
    no como .mat. Los scripts community_*.py saben leer cualquiera de los
    dos (detectan el formato por la extension del archivo, ver
    community_utils.load_series_for_clustering).

Formato "ancho" interno (dict, el que devuelven build_timeline()/
finish_from_raw() en build_timeline_database.py y load_timeline/
load_timeline_dataframe de este modulo) -- en vez de un struct array de
MATLAB (TIMELINE(i).word, TIMELINE(i).trend, ...), un solo dict con campos
vectoriales alineados por fila `i`:

    base       : str                      nombre de la base/idioma (p.ej. 'Spanish')
    years      : (T,) int                 anios de cada columna (p.ej. 1820..2019)
    word       : (N,) str                 palabra (lema final, colapsada/normalizada)
    wordorig   : (N,) str                 variantes originales que se colapsaron
                                           en `word`, unidas con ','
    samples    : (N, T) float             conteo absoluto por anio (Google Ngrams)
    freqrel    : (N, T) float             samples / total_palabras_del_anio
    tot        : (N,) float               conteo total acumulado de la palabra
    trend      : (N, T) float             tendencia extraida por SSA
    smoothed   : (N, T) float             oscilacion (freqrel - trend) pasabajos

Formato "largo"/tidy del parquet (lo que ve quien abre el .parquet con
pandas/duckdb/lo que sea): una fila por (palabra, anio), columnas
`LONG_COLUMNS` de mas abajo. `tot`/`wordorig` quedan repetidos por fila
(denormalizado) para que sea un unico archivo autocontenido.

En MATLAB, TIMELINE.mat se sigue accediendo naturalmente: TIMELINE.word{i},
TIMELINE.trend(i,:), [TIMELINE.tot] equivalente a TIMELINE.tot(:), etc.
Si hace falta el struct array "viejo" (TIMELINE(i).campo) para reusar algun
script legacy, hay un conversor en matlab/TimelineBuilder.m
(TimelineBuilder.ToLegacyStructArray).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.io import loadmat, savemat

# Campos esperados en toda base TIMELINE (ver docstring del modulo).
TIMELINE_FIELDS = (
    "base", "years", "word", "wordorig",
    "samples", "freqrel", "tot", "trend", "smoothed",
)


def save_timeline(path, base, years, word, samples, freqrel, tot,
                   trend=None, smoothed=None, wordorig=None):
    """Guarda una base TIMELINE en `path` (.mat), legible desde MATLAB.

    `trend`/`smoothed` pueden omitirse (se guardan como matrices vacias) para
    los pasos intermedios del pipeline en que todavia no se corrio la SSA.
    """
    n = len(word)
    t = len(years)
    samples = np.asarray(samples, dtype=float).reshape(n, t)
    freqrel = np.asarray(freqrel, dtype=float).reshape(n, t)
    tot = np.asarray(tot, dtype=float).reshape(n)
    trend = np.zeros((n, t)) if trend is None else np.asarray(trend, dtype=float).reshape(n, t)
    smoothed = np.zeros((n, t)) if smoothed is None else np.asarray(smoothed, dtype=float).reshape(n, t)
    if wordorig is None:
        wordorig = list(word)

    mdict = {
        "TIMELINE": {
            "base": base,
            "years": np.asarray(years, dtype=float).reshape(1, t),
            "word": np.array(word, dtype=object).reshape(n, 1),
            "wordorig": np.array([",".join(w) if isinstance(w, (list, tuple)) else str(w)
                                   for w in wordorig], dtype=object).reshape(n, 1),
            "samples": samples,
            "freqrel": freqrel,
            "tot": tot.reshape(n, 1),
            "trend": trend,
            "smoothed": smoothed,
        }
    }
    savemat(path, mdict, do_compression=True, oned_as="row")


def load_timeline(path):
    """Carga una base TIMELINE guardada con `save_timeline` (o con el
    TimelineBuilder.m de MATLAB, que usa el mismo layout).

    Devuelve un dict con las mismas claves que TIMELINE_FIELDS, con arrays de
    numpy (word/wordorig como listas de str).
    """
    raw = loadmat(path, simplify_cells=True)
    tl = raw["TIMELINE"]

    def _as_str_list(x):
        x = np.atleast_1d(x)
        return [str(v).strip() for v in x]

    out = {
        "base": str(tl["base"]),
        "years": np.asarray(tl["years"], dtype=int).ravel(),
        "word": _as_str_list(tl["word"]),
        "wordorig": _as_str_list(tl["wordorig"]),
        "samples": np.atleast_2d(tl["samples"]).astype(float),
        "freqrel": np.atleast_2d(tl["freqrel"]).astype(float),
        "tot": np.atleast_1d(tl["tot"]).astype(float),
        "trend": np.atleast_2d(tl["trend"]).astype(float),
        "smoothed": np.atleast_2d(tl["smoothed"]).astype(float),
    }
    return out


# ---------------------------------------------------------------------------
# Formato "largo" / parquet -- salida final del lado Python
# ---------------------------------------------------------------------------

# Columnas del DataFrame "largo" (una fila por palabra x anio). `tot` y
# `wordorig` son por-palabra (no por-anio) pero se repiten en cada fila:
# es la forma habitual de aplanar una tabla 1-a-muchos en un unico parquet.
LONG_COLUMNS = ("base", "word", "wordorig", "year", "samples", "freqrel", "tot", "trend", "smoothed")


def timeline_dict_to_dataframe(tl):
    """Convierte el dict 'ancho' interno (matrices palabra x anio, ver
    docstring del modulo) a un DataFrame 'largo'/tidy: una fila por
    (palabra, anio). Si falta algun campo (p.ej. `samples` en algunas bases
    viejas, ver convert_real_timelines_to_parquet.py) esa columna queda en NaN."""
    words = list(tl["word"])
    years = np.asarray(tl["years"]).astype(int)
    n, t = len(words), len(years)

    def _matrix(key):
        val = tl.get(key)
        if val is None:
            return np.full((n, t), np.nan)
        return np.asarray(val, dtype=float).reshape(n, t)

    tot = tl.get("tot")
    tot = np.full(n, np.nan) if tot is None else np.asarray(tot, dtype=float).reshape(n)
    wordorig = tl.get("wordorig") or list(words)

    df = pd.DataFrame({
        "base": np.repeat(str(tl.get("base", "")), n * t),
        "word": np.repeat(np.asarray(words, dtype=object), t),
        "wordorig": np.repeat(np.asarray(wordorig, dtype=object), t),
        "year": np.tile(years, n),
        "samples": _matrix("samples").reshape(-1),
        "freqrel": _matrix("freqrel").reshape(-1),
        "tot": np.repeat(tot, t),
        "trend": _matrix("trend").reshape(-1),
        "smoothed": _matrix("smoothed").reshape(-1),
    })
    return df[list(LONG_COLUMNS)]


def save_timeline_dataframe(path, tl=None, **kwargs):
    """Guarda una base TIMELINE como .parquet, en formato 'largo' (una fila
    por palabra x anio, ver timeline_dict_to_dataframe). Este es el formato
    de salida FINAL de build_timeline_database.py.

    Acepta el dict que devuelven build_timeline()/finish_from_raw() (`tl=`),
    o los mismos campos sueltos que save_timeline (base, years, word,
    samples, freqrel, tot, trend, smoothed, wordorig) como kwargs.
    """
    if tl is None:
        tl = kwargs
    df = timeline_dict_to_dataframe(tl)
    df.to_parquet(path, index=False)
    return df


def load_timeline_dataframe(path):
    """Carga un TIMELINE_<Base>.parquet (formato largo) y lo vuelve a armar
    en el mismo dict 'ancho' (matrices palabra x anio) que devuelve
    load_timeline, para que el resto del pipeline (community_*.py) pueda
    usar indistintamente un .mat o un .parquet como entrada."""
    df = pd.read_parquet(path)
    base = str(df["base"].iloc[0]) if "base" in df.columns and len(df) else ""
    years = np.sort(df["year"].unique()).astype(int)

    # El parquet no garantiza el orden de las filas -- reconstruyo el orden
    # original de las palabras (de mayor a menor `tot`, como quedan armadas
    # en build_timeline_database.py) para que `word`/las matrices salgan
    # alineadas igual que si se hubiera cargado el .mat correspondiente.
    meta = df[["word", "tot", "wordorig"]].drop_duplicates("word").sort_values("tot", ascending=False)
    words = meta["word"].tolist()

    def _pivot(col):
        wide = df.pivot(index="word", columns="year", values=col)
        wide = wide.reindex(index=words, columns=years)
        return wide.to_numpy(dtype=float)

    return {
        "base": base,
        "years": years,
        "word": words,
        "wordorig": meta.set_index("word").reindex(words)["wordorig"].tolist(),
        "samples": _pivot("samples"),
        "freqrel": _pivot("freqrel"),
        "tot": meta.set_index("word").reindex(words)["tot"].to_numpy(dtype=float),
        "trend": _pivot("trend"),
        "smoothed": _pivot("smoothed"),
    }


if __name__ == "__main__":
    # Auto-test minimo: guardo y releo una base sintetica chica, chequeo
    # que los campos y formas sobrevivan el round-trip por .mat.
    import tempfile
    import os

    rng = np.random.default_rng(0)
    years = np.arange(1900, 1910)
    words = ["gato", "perro", "casa"]
    n, t = len(words), len(years)
    samples = rng.integers(0, 1000, size=(n, t)).astype(float)
    freqrel = samples / 1e6
    tot = samples.sum(axis=1)
    # load_timeline_dataframe reconstruye el orden de las palabras por `tot`
    # descendente (mismo criterio que build_timeline_database.py) -- ordeno
    # los datos sinteticos igual para poder comparar el round-trip por orden.
    order = np.argsort(-tot)
    words = [words[i] for i in order]
    samples = samples[order]
    freqrel = freqrel[order]
    tot = tot[order]

    with tempfile.TemporaryDirectory() as d:
        # round-trip .mat (formato de intercambio con MATLAB)
        path = os.path.join(d, "TIMELINE_Test.mat")
        save_timeline(path, base="Test", years=years, word=words,
                      samples=samples, freqrel=freqrel, tot=tot)
        back = load_timeline(path)
        assert back["word"] == words, back["word"]
        assert back["samples"].shape == (n, t)
        assert np.allclose(back["freqrel"], freqrel)
        assert list(back["years"]) == list(years)

        # round-trip .parquet (formato final del lado Python)
        parquet_path = os.path.join(d, "TIMELINE_Test.parquet")
        tl = {"base": "Test", "years": years, "word": words,
              "samples": samples, "freqrel": freqrel, "tot": tot,
              "trend": samples * 0.9, "smoothed": samples * 0.1}
        df = save_timeline_dataframe(parquet_path, tl)
        assert len(df) == n * t, len(df)
        assert list(df.columns) == list(LONG_COLUMNS)
        back_pq = load_timeline_dataframe(parquet_path)
        assert back_pq["word"] == words, back_pq["word"]
        assert back_pq["samples"].shape == (n, t)
        assert np.allclose(back_pq["freqrel"], freqrel)
        assert list(back_pq["years"]) == list(years)
        assert np.allclose(back_pq["trend"], samples * 0.9)
    print("timeline_io: round-trip OK (.mat y .parquet)")
