#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
community_leiden.py
======================

Metodo EXTRA (no estaba en el repo original, se agrega a pedido): deteccion
de comunidades con el algoritmo de **Leiden** (Traag, Waltman & van Eck,
2019), por ventana temporal (mismo esquema que community_louvain_simple.py,
sin acople entre capas). Leiden corrige un defecto conocido de Louvain:
puede producir comunidades internamente desconectadas; Leiden garantiza que
toda comunidad devuelta es un subgrafo conexo.

Usa `python-igraph` + `leidenalg` (no hay implementacion nativa de Leiden en
MATLAB ni en GenLouvain -- por eso `community_leiden.m`, del lado MATLAB, es
un wrapper que arma los datos y llama a este script).

Uso:
    python community_leiden.py --timeline ../../Data/TIMELINES/TIMELINE_Spanish.mat \
        --field smoothed --ancho 75 --salto 15 --gamma 1.18 \
        --out ../../Data/PARTITIONS/Partition_Spanish_leiden.mat

    python community_leiden.py --demo

Contrato de linea de comandos (para que community_leiden.m pueda invocarlo
con `system(...)`): mismos argumentos --timeline/--field/--ancho/--salto/
--gamma/--out que el resto de los scripts community_*.py, ver
community_utils.add_common_args.
"""

from __future__ import annotations

import argparse

import igraph as ig
import leidenalg
import numpy as np

from community_utils import (add_common_args, load_series_for_clustering, make_synthetic_series,
                              save_partition, similarity_window, sliding_frames,
                              community_sizes_over_time)


def leiden_window(corr, gamma, seed=0):
    """Corre Leiden sobre la matriz de similitud `corr` (N x N) de una
    ventana temporal. Devuelve un vector (N,) de etiquetas 1..k."""
    g = ig.Graph.Weighted_Adjacency(corr.tolist(), mode="undirected")
    partition = leidenalg.find_partition(
        g, leidenalg.RBConfigurationVertexPartition,
        weights="weight", resolution_parameter=gamma, seed=seed,
    )
    labels = np.zeros(corr.shape[0], dtype=int)
    for c_idx, nodes in enumerate(partition, start=1):
        for node in nodes:
            labels[node] = c_idx
    return labels


def leiden_sliding_window(series, frames, ancho, gamma, seed=0):
    """Leiden independiente en cada ventana temporal. Devuelve Particion
    (N palabras x T ventanas)."""
    n = series.shape[0]
    partition = np.zeros((n, len(frames)), dtype=int)
    for ti, f in enumerate(frames):
        window = series[:, f:f + ancho].T
        corr = similarity_window(window)
        partition[:, ti] = leiden_window(corr, gamma, seed=seed)
    return partition


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common_args(parser)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    if args.demo:
        words, years, series, labels_true = make_synthetic_series()
        frames = sliding_frames(len(years), ancho=60, salto=20)
        partition = leiden_sliding_window(series, frames, ancho=60, gamma=1.0, seed=args.seed)
        sizes = community_sizes_over_time(partition)
        print(f"[demo] ventanas: {len(frames)}, comunidades max: {partition.max()} (esperado ~3)")
        print(f"[demo] tamanos por ventana:\n{sizes}")
        assert partition.shape == (series.shape[0], len(frames))
        print("community_leiden: demo OK")
        return

    if not args.timeline or not args.out:
        parser.error("--timeline y --out son requeridos (o usa --demo)")

    tl, series = load_series_for_clustering(args.timeline, args.field)
    frames = sliding_frames(series.shape[1], args.ancho, args.salto)
    partition = leiden_sliding_window(series, frames, args.ancho, args.gamma, seed=args.seed)
    save_partition(args.out, tl["base"], "leiden", partition, years=tl["years"], frames=frames,
                    ancho=args.ancho, salto=args.salto, gamma=args.gamma)
    print(f"[main] Guardado {args.out} ({partition.shape[0]} palabras x {partition.shape[1]} ventanas)")


if __name__ == "__main__":
    main()
