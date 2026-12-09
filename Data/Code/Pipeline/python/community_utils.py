#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
community_utils.py
====================

Utilidades comunes a los 4 metodos de deteccion de comunidades
(community_hierarchical.py, community_louvain_simple.py,
community_louvain_multilayer.py, community_leiden.py):

- ventaneo temporal (sliding window) sobre la matriz de series (palabras x anios)
- matriz de similitud por ventana (correlacion, igual que AuxFuncLouv.ArmaB)
- metricas de post-analisis: tamanos de comunidad por tiempo y modularidad
  (equivalentes a calcularTamanosComunidadesPorTiempo.m / calcularModularidades.m)
- guardado/lectura de particiones en el mismo formato .mat para MATLAB y Python

Convencion de "Particion": matriz entera (N palabras x T ventanas), donde
Particion[i, t] es el indice de comunidad (1..k) de la palabra i en la
ventana temporal t. Es exactamente el mismo layout que usa `SS(...).todo(...).Particion`
en el LouvainCluster.m original.
"""

from __future__ import annotations

import numpy as np
from scipy.io import loadmat, savemat


# ---------------------------------------------------------------------------
# Ventaneo temporal
# ---------------------------------------------------------------------------

def sliding_frames(n_years, ancho, salto):
    """Indices (0-based) de inicio de cada ventana temporal de ancho `ancho`
    anios, separadas por `salto` anios -- mismo criterio que
    `frames = 1:salto:(size(OSC,2)-ancho)` en LouvainCluster.m."""
    if ancho >= n_years:
        return np.array([0])
    return np.arange(0, n_years - ancho, salto)


def similarity_window(window):
    """Matriz de similitud (correlacion desplazada a [0,2], diagonal en 0)
    de una ventana de datos (T_ventana x N palabras) -- igual a la matriz de
    correlacion usada en AuxFuncLouv.ArmaB/HaceLouvainCorrDist antes de
    restar el termino de modularidad."""
    corr = np.corrcoef(window, rowvar=False)
    corr = np.nan_to_num(corr, nan=0.0)
    corr = (corr + corr.T) / 2.0  # fuerza simetria exacta (corrcoef puede tener ruido de punto flotante)
    corr = corr + 1.0
    np.fill_diagonal(corr, 0.0)
    return corr


# ---------------------------------------------------------------------------
# Metricas de post-analisis
# ---------------------------------------------------------------------------

def community_sizes_over_time(partition):
    """Partition: (N, T) -> (n_comunidades, T) con el tamano de cada
    comunidad en cada ventana. Igual a calcularTamanosComunidadesPorTiempo.m."""
    partition = np.asarray(partition)
    n_com = int(partition.max())
    t = partition.shape[1]
    sizes = np.zeros((n_com, t), dtype=int)
    for c in range(1, n_com + 1):
        sizes[c - 1] = (partition == c).sum(axis=0)
    return sizes


def modularity_series(partition, series, frames, ancho):
    """Modularidad Q(t) de la particion en cada ventana, con la misma
    definicion (correlacion desplazada) que calcularModularidades.m."""
    n, t = partition.shape
    q = np.zeros(t)
    for ti, f in enumerate(frames[:t]):
        window = series[:, f:f + ancho].T
        corr = similarity_window(window)
        k = corr.sum(axis=0)
        m = k.sum()
        if m == 0:
            continue
        labels = partition[:, ti]
        acc = 0.0
        for i in range(n):
            same = labels == labels[i]
            acc += (corr[i, same] - k[i] * k[same] / m).sum()
        q[ti] = acc / m
    return q


def rank_size(partition, t_index=-1):
    """Tamanos de comunidad en la ventana `t_index`, ordenados de mayor a
    menor (para los graficos rank-vs-size log-log del repo original)."""
    sizes = community_sizes_over_time(partition)[:, t_index]
    return np.sort(sizes)[::-1]


# ---------------------------------------------------------------------------
# I/O de particiones (mismo esquema .mat para MATLAB y Python)
# ---------------------------------------------------------------------------

def save_partition(path, base, method, partition, years=None, frames=None, **params):
    """Guarda una particion de comunidades. `params` tipicamente incluye
    ancho, salto, gamma, omega (si aplica), cutoff (si aplica)."""
    mdict = {
        "PARTITION": {
            "base": base,
            "method": method,
            "Particion": np.asarray(partition, dtype=float),
            "years": np.asarray(years if years is not None else [], dtype=float),
            "frames": np.asarray(frames if frames is not None else [], dtype=float),
            **{k: (v if not isinstance(v, (list, np.ndarray)) else np.asarray(v, dtype=float))
               for k, v in params.items()},
        }
    }
    savemat(path, mdict, do_compression=True, oned_as="row")


def load_partition(path):
    raw = loadmat(path, simplify_cells=True)
    p = raw["PARTITION"]
    out = {
        "base": str(p["base"]), "method": str(p["method"]),
        "Particion": np.atleast_2d(p["Particion"]).astype(int),
    }
    for k, v in p.items():
        if k not in ("base", "method", "Particion"):
            out[k] = v
    return out


# ---------------------------------------------------------------------------
# CLI compartida por los 4 scripts community_*.py
# ---------------------------------------------------------------------------

def add_common_args(parser):
    parser.add_argument("--timeline", help="ruta a TIMELINE_<Base>.parquet o .mat (ver timeline_io.py; "
                                            "el formato se detecta por la extension del archivo)")
    parser.add_argument("--field", choices=["trend", "smoothed", "freqrel"], default="smoothed",
                         help="que serie de TIMELINE usar como base de similitud")
    parser.add_argument("--ancho", type=int, default=75, help="ancho de ventana temporal (anios)")
    parser.add_argument("--salto", type=int, default=15, help="paso entre ventanas (anios)")
    parser.add_argument("--gamma", type=float, default=1.0, help="resolucion (parametro gamma)")
    parser.add_argument("--out", help="ruta de salida Partition_<Base>_<metodo>.mat")
    parser.add_argument("--demo", action="store_true", help="corre un autotest con datos sinteticos y sale")
    return parser


def load_series_for_clustering(timeline_path, field):
    """Carga una base TIMELINE (.parquet o .mat, el formato se detecta por
    la extension) y devuelve (tl, series) con `series` normalizada por
    palabra, lista para armar matrices de similitud."""
    from timeline_io import load_timeline, load_timeline_dataframe

    ext = str(timeline_path).rsplit(".", 1)[-1].lower()
    if ext == "parquet":
        tl = load_timeline_dataframe(timeline_path)
    elif ext == "mat":
        tl = load_timeline(timeline_path)
    else:
        raise ValueError(f"Extension de archivo no reconocida para TIMELINE: '{timeline_path}' "
                          "(se esperaba .parquet o .mat)")
    series = tl[field]
    # normalizo cada palabra a su maximo absoluto, mismo criterio que
    # LouvainCluster.m / ArmarTIMELINE.m ("hago Louvain") antes de correlacionar
    denom = np.max(np.abs(series), axis=1, keepdims=True)
    denom[denom == 0] = 1.0
    series = series / denom
    return tl, series


def make_synthetic_series(n_words=30, n_years=120, n_true_communities=3, seed=0):
    """Genera series correladas en grupos, para probar los 4 metodos de
    deteccion de comunidades sin depender de datos reales."""
    rng = np.random.default_rng(seed)
    t = np.linspace(0, 4 * np.pi, n_years)
    labels_true = rng.integers(0, n_true_communities, size=n_words)
    series = np.zeros((n_words, n_years))
    for c in range(n_true_communities):
        phase = rng.uniform(0, np.pi)
        freq = 0.5 + 0.3 * c
        base_signal = np.sin(freq * t + phase)
        idx = np.where(labels_true == c)[0]
        for i in idx:
            series[i] = base_signal + rng.normal(0, 0.2, n_years)
    words = [f"word{i}_{'ABC'[labels_true[i]]}" for i in range(n_words)]
    years = np.arange(1900, 1900 + n_years)
    return words, years, series, labels_true


if __name__ == "__main__":
    # autotest minimo de las utilidades de metricas
    partition = np.array([[1, 1, 2], [1, 2, 2], [2, 2, 2]])
    sizes = community_sizes_over_time(partition)
    assert sizes.shape == (2, 3)
    assert (sizes.sum(axis=0) == 3).all()
    rs = rank_size(partition, t_index=0)
    assert list(rs) == [2, 1]
    print("community_utils: OK")
