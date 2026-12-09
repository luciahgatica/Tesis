#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
community_louvain_simple.py
==============================

Louvain "simple": cada ventana temporal se resuelve de forma INDEPENDIENTE
(sin acoplar comunidades entre ventanas consecutivas). Es la variante a la
que menciona haber pasado el usuario en algun momento (`HaceLouvainCorrDist`
en AuxFuncLouv.m / `HaceLouvainPar` en LoadFunc.m), en contraste con el
Louvain multicapa de community_louvain_multilayer.py.

MATLAB usa el toolbox externo GenLouvain (`iterated_genlouvain`); en Python
no hace falta ninguna dependencia rara: `networkx.algorithms.community.louvain_communities`
ya implementa el mismo algoritmo (Blondel et al. 2008) con el mismo
parametro de resolucion `gamma`.

La matriz de similitud por ventana es la misma que arma
AuxFuncLouv.ArmaB_corr / HaceLouvainCorrDist: correlacion desplazada a
[0,2] con diagonal en 0 (ver community_utils.similarity_window).

Uso:
    python community_louvain_simple.py --timeline ../../Data/TIMELINES/TIMELINE_Spanish.mat \
        --field smoothed --ancho 75 --salto 15 --gamma 1.18 \
        --out ../../Data/PARTITIONS/Partition_Spanish_louvain_simple.mat

    python community_louvain_simple.py --demo
"""

from __future__ import annotations

import argparse

import networkx as nx
import numpy as np

from community_utils import (add_common_args, load_series_for_clustering, make_synthetic_series,
                              save_partition, similarity_window, sliding_frames,
                              community_sizes_over_time)


def louvain_window(corr, gamma, seed=0):
    """Corre Louvain (networkx) sobre la matriz de similitud `corr` (N x N)
    de una ventana temporal. Devuelve un vector (N,) de etiquetas 1..k."""
    g = nx.from_numpy_array(corr)
    communities = nx.algorithms.community.louvain_communities(g, weight="weight", resolution=gamma, seed=seed)
    labels = np.zeros(corr.shape[0], dtype=int)
    for c_idx, nodes in enumerate(communities, start=1):
        for node in nodes:
            labels[node] = c_idx
    return labels


def louvain_sliding_window(series, frames, ancho, gamma, seed=0):
    """Louvain independiente en cada ventana temporal. Devuelve Particion
    (N palabras x T ventanas)."""
    n = series.shape[0]
    partition = np.zeros((n, len(frames)), dtype=int)
    for ti, f in enumerate(frames):
        window = series[:, f:f + ancho].T
        corr = similarity_window(window)
        partition[:, ti] = louvain_window(corr, gamma, seed=seed)
    return partition


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common_args(parser)
    parser.add_argument("--seed", type=int, default=0, help="semilla del optimizador de Louvain (reproducibilidad)")
    args = parser.parse_args()

    if args.demo:
        words, years, series, labels_true = make_synthetic_series()
        frames = sliding_frames(len(years), ancho=60, salto=20)
        partition = louvain_sliding_window(series, frames, ancho=60, gamma=1.0, seed=args.seed)
        sizes = community_sizes_over_time(partition)
        print(f"[demo] ventanas: {len(frames)}, comunidades max: {partition.max()} (esperado ~3)")
        print(f"[demo] tamanos por ventana:\n{sizes}")
        assert partition.shape == (series.shape[0], len(frames))
        print("community_louvain_simple: demo OK")
        return

    if not args.timeline or not args.out:
        parser.error("--timeline y --out son requeridos (o usa --demo)")

    tl, series = load_series_for_clustering(args.timeline, args.field)
    frames = sliding_frames(series.shape[1], args.ancho, args.salto)
    partition = louvain_sliding_window(series, frames, args.ancho, args.gamma, seed=args.seed)
    save_partition(args.out, tl["base"], "louvain_simple", partition, years=tl["years"], frames=frames,
                    ancho=args.ancho, salto=args.salto, gamma=args.gamma)
    print(f"[main] Guardado {args.out} ({partition.shape[0]} palabras x {partition.shape[1]} ventanas)")


if __name__ == "__main__":
    main()
