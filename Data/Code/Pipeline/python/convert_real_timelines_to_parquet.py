#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
convert_real_timelines_to_parquet.py
=======================================

Convierte los TIMELINE_<Base>_3.mat REALES que ya existen en
`Sustantivos/Data/TIMELINES/` (los que arma de verdad
`Sustantivos/Code/Original/ArmadoDeBases/ArmarTIMELINE.m`, no una base
sintetica) a `.parquet`, sin volver a correr el pipeline de armado.

Este script es un CONVERSOR, no un generador: lee los `.mat` que ya estan
en disco y los reescribe en el mismo formato "largo" que usa
`build_timeline_database.py` (ver `timeline_io.py`), para que
`Pipeline/python/data/TIMELINE_<Base>.parquet` sea utilizable por
`community_hierarchical.py`/`community_louvain_simple.py`/
`community_louvain_multilayer.py`/`community_leiden.py` exactamente igual
que cualquier `.parquet` armado desde cero.

Bases convertidas por defecto (las que existen hoy en Data/TIMELINES/):
American, British, COHA, French, German, Italian, Spanish.

IMPORTANTE -- el `.mat` real no tiene el mismo esquema de campos en las 7
bases (se verifico leyendo los 7 archivos, no es una suposicion):

    American, British         -> word, trend, freqrel, smoothed, samples, tot
                                  (SIN wordorig)
    COHA                       -> word, trend, freqrel, smoothed, tot,
                                  wordorig, sourceid, type
                                  (SIN samples; `sourceid`/`type` no son
                                  series por anio, se ignoran)
    French, German, Italian,
    Spanish                    -> word, wordorig, samples, freqrel, tot,
                                  trend, smoothed  (el esquema completo)

Este script es defensivo respecto de eso: usa los campos que esten
presentes en cada `.mat` y deja NaN/la palabra misma donde falte
`samples`/`wordorig` respectivamente, en vez de asumir un esquema fijo
para las 7 bases.

Los anios de cada serie (`trend`/`freqrel`/`smoothed`, y `samples` donde
existe) se verificaron con longitud 200 en las 7 bases, consistente con el
rango 1820-2019 que usa el resto del pipeline original (ver
`ArmarTIMELINE.m`, celda "trends y osc", y `LouvainCluster.m`) -- se usa
ese rango por defecto (`--year-from`/`--year-to`), pero si para alguna base
no correspondiera, se puede pisar por linea de comandos.

Uso:
    python convert_real_timelines_to_parquet.py
    python convert_real_timelines_to_parquet.py --bases Spanish Italian
    python convert_real_timelines_to_parquet.py --source-dir /otra/ruta --out-dir /otra/salida
"""

from __future__ import annotations

import argparse
import os
import warnings

import numpy as np
from scipy.io import loadmat

from timeline_io import save_timeline_dataframe

BASES = ("American", "British", "COHA", "French", "German", "Italian", "Spanish")


def _unwrap_str(x):
    """Desenvuelve un valor de MATLAB anidado (array de array de ... de
    char) hasta llegar a un string plano. Hace falta porque scipy.io.loadmat
    representa los char arrays de MATLAB como arrays de numpy anidados, y la
    cantidad de niveles de anidamiento varia segun como se guardo cada campo."""
    while isinstance(x, np.ndarray):
        if x.size == 0:
            return ""
        x = x.reshape(-1)[0]
    return str(x)


def _unwrap_str_list(x):
    """Como _unwrap_str, pero para un campo tipo `wordorig` que puede traer
    varias variantes (cell array de N elementos, en cualquier orientacion)."""
    if x is None:
        return []
    arr = np.asarray(x, dtype=object).reshape(-1)
    return [_unwrap_str(v) for v in arr]


def _as_scalar(x):
    arr = np.asarray(x).reshape(-1)
    return float(arr[0]) if arr.size else float("nan")


def _as_vector(x, expected_len, context=""):
    """Aplana un campo de serie temporal (`samples`/`freqrel`/`trend`/
    `smoothed`, tipicamente shape (T,1) en el .mat real) a un vector 1D de
    longitud `expected_len`. Si la longitud no coincide (no deberia pasar en
    las 7 bases verificadas, pero por las dudas), rellena/trunca desde el
    final y avisa con un warning en vez de romper toda la conversion."""
    arr = np.asarray(x, dtype=float).reshape(-1)
    if arr.size == expected_len:
        return arr
    warnings.warn(f"{context}: largo de serie inesperado ({arr.size} != {expected_len})")
    out = np.full(expected_len, np.nan)
    take = min(arr.size, expected_len)
    out[-take:] = arr[-take:]
    return out


def load_real_timeline_mat(path, base_name, year_from=1820, year_to=2019):
    """Carga un TIMELINE_<Base>_3.mat REAL y lo convierte al dict 'ancho'
    interno del pipeline (mismo formato que build_timeline()/
    finish_from_raw() en build_timeline_database.py), listo para pasarle a
    timeline_io.save_timeline_dataframe. Ver docstring del modulo para el
    detalle de por que esto tiene que ser defensivo campo por campo."""
    raw = loadmat(path)
    tl_arr = raw["TIMELINE"].ravel()
    names = set(tl_arr.dtype.names)
    n = len(tl_arr)
    years = np.arange(year_from, year_to + 1)
    t = len(years)

    words, wordorigs, tots = [], [], []
    samples = np.full((n, t), np.nan)
    freqrel = np.full((n, t), np.nan)
    trend = np.full((n, t), np.nan)
    smoothed = np.full((n, t), np.nan)

    for i, rec in enumerate(tl_arr):
        word = _unwrap_str(rec["word"])
        words.append(word)
        wordorigs.append(",".join(_unwrap_str_list(rec["wordorig"])) if "wordorig" in names else word)
        tots.append(_as_scalar(rec["tot"]) if "tot" in names else float("nan"))
        if "samples" in names:
            samples[i] = _as_vector(rec["samples"], t, f"{base_name}/{word}/samples")
        if "freqrel" in names:
            freqrel[i] = _as_vector(rec["freqrel"], t, f"{base_name}/{word}/freqrel")
        if "trend" in names:
            trend[i] = _as_vector(rec["trend"], t, f"{base_name}/{word}/trend")
        if "smoothed" in names:
            smoothed[i] = _as_vector(rec["smoothed"], t, f"{base_name}/{word}/smoothed")

    return {
        "base": base_name, "years": years, "word": words, "wordorig": wordorigs,
        "samples": samples, "freqrel": freqrel, "tot": np.array(tots, dtype=float),
        "trend": trend, "smoothed": smoothed,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--source-dir", default=os.path.join("..", "..", "..", "Data", "TIMELINES"),
                         help="carpeta con los TIMELINE_<Base>_3.mat reales (default: Sustantivos/Data/TIMELINES)")
    parser.add_argument("--out-dir", default="data",
                         help="carpeta de salida para los .parquet (default: Pipeline/python/data)")
    parser.add_argument("--bases", nargs="+", default=list(BASES), help=f"bases a convertir (default: {BASES})")
    parser.add_argument("--year-from", type=int, default=1820)
    parser.add_argument("--year-to", type=int, default=2019)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    convertidas = 0
    for base in args.bases:
        src = os.path.join(args.source_dir, f"TIMELINE_{base}_3.mat")
        if not os.path.isfile(src):
            print(f"[convert] {base}: no se encontro {src}, salteo")
            continue

        print(f"[convert] {base}: leyendo {src}")
        tl = load_real_timeline_mat(src, base_name=base, year_from=args.year_from, year_to=args.year_to)

        out_path = os.path.join(args.out_dir, f"TIMELINE_{base}.parquet")
        df = save_timeline_dataframe(out_path, tl)

        n_words = len(tl["word"])
        sin_samples = bool(df["samples"].isna().all())
        sin_wordorig = all(w == tl["word"][i] for i, w in enumerate(tl["wordorig"]))
        print(f"[convert] {base}: {n_words} palabras x {t_len(tl)} anios -> {out_path}"
              f"{' (sin samples en el .mat original)' if sin_samples else ''}"
              f"{' (sin wordorig en el .mat original)' if sin_wordorig else ''}")
        convertidas += 1

    print(f"[convert] listo: {convertidas}/{len(args.bases)} bases convertidas en {args.out_dir}/")


def t_len(tl):
    return len(tl["years"])


if __name__ == "__main__":
    main()
