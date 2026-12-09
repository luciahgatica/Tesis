#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
community_hierarchical.py
============================

Deteccion de comunidades por clustering jerarquico aglomerativo, sobre las
series de palabras de una base TIMELINE_<Base>.mat.

Equivalente prolijo de lo que hace `AnalisisComsTrends.m` (particion global,
una sola serie completa) y `ExtraigoWord.m` (particion por ventana
deslizante), con exactamente la misma metrica/linkage:

    distancia = 1 - correlacion    (scipy.spatial.distance.pdist metric='correlation')
    linkage   = 'average'
    corte     = por distancia, con un `cutoff` fijo (Criterion='distance' en MATLAB)

Uso:
    python community_hierarchical.py --timeline ../../Data/TIMELINES/TIMELINE_Spanish.mat \
        --field trend --cutoff 0.045 --out ../../Data/PARTITIONS/Partition_Spanish_hierarchical.mat

    # particion por ventana deslizante en vez de una unica particion global:
    python community_hierarchical.py --timeline ... --sliding --ancho 199 --salto 15 --cutoff 0.045 ...

    python community_hierarchical.py --demo   # autotest con datos sinteticos
"""

from __future__ import annotations

import argparse

import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist

from community_utils import (add_common_args, load_series_for_clustering, make_synthetic_series,
                              save_partition, sliding_frames, community_sizes_over_time)


def hierarchical_communities(series, cutoff, metric="correlation", method="average"):
    """Particion jerarquica de un conjunto de series (N palabras x T anios).
    Devuelve un vector (N,) con el indice de comunidad (1..k) de cada palabra."""
    if series.shape[0] < 2:
        return np.ones(series.shape[0], dtype=int)
    dist = pdist(series, metric=metric)
    dist = np.nan_to_num(dist, nan=1.0)
    z = linkage(dist, method=method)
    return fcluster(z, t=cutoff, criterion="distance")


def hierarchical_sliding_window(series, frames, ancho, cutoff, metric="correlation", method="average"):
    """Corre `hierarchical_communities` en cada ventana temporal. Devuelve
    Particion (N x T_ventanas)."""
    n = series.shape[0]
    partition = np.zeros((n, len(frames)), dtype=int)
    for ti, f in enumerate(frames):
        window = series[:, f:f + ancho]
        partition[:, ti] = hierarchical_communities(window, cutoff, metric, method)
    return partition


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common_args(parser)
    parser.add_argument("--cutoff", type=float, default=0.045,
                         help="distancia de corte del dendrograma (0.045 para trend, ~0.5 para oscilacion, "
                              "ver ExtraigoWord.m)")
    parser.add_argument("--metric", default="correlation")
    parser.add_argument("--linkage-method", default="average")
    parser.add_argument("--sliding", action="store_true", help="particion por ventana en vez de global")
    args = parser.parse_args()

    if args.demo:
        words, years, series, labels_true = make_synthetic_series()
        part_global = hierarchical_communities(series, cutoff=0.6)
        frames = sliding_frames(len(years), ancho=60, salto=20)
        part_sliding = hierarchical_sliding_window(series, frames, ancho=60, cutoff=0.6)
        sizes = community_sizes_over_time(part_sliding)
        print(f"[demo] comunidades globales encontradas: {part_global.max()} (esperado ~3)")
        print(f"[demo] tamanos por ventana:\n{sizes}")
        assert 1 <= part_global.max() <= series.shape[0]
        assert part_sliding.shape == (series.shape[0], len(frames))
        print("community_hierarchical: demo OK")
        return

    if not args.timeline or not args.out:
        parser.error("--timeline y --out son requeridos (o usa --demo)")

    tl, series = load_series_for_clustering(args.timeline, args.field)
    if args.sliding:
        frames = sliding_frames(series.shape[1], args.ancho, args.salto)
        partition = hierarchical_sliding_window(series, frames, args.ancho, args.cutoff,
                                                 args.metric, args.linkage_method)
        save_partition(args.out, tl["base"], "hierarchical", partition, years=tl["years"], frames=frames,
                        ancho=args.ancho, salto=args.salto, cutoff=args.cutoff)
    else:
        labels = hierarchical_communities(series, args.cutoff, args.metric, args.linkage_method)
        partition = labels.reshape(-1, 1)
        save_partition(args.out, tl["base"], "hierarchical", partition, years=tl["years"],
                        cutoff=args.cutoff)
    print(f"[main] Guardado {args.out} ({partition.shape[0]} palabras, {partition.max()} comunidades max)")


if __name__ == "__main__":
    main()
