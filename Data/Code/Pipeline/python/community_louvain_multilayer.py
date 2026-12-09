#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
community_louvain_multilayer.py
==================================

Louvain MULTICAPA (multilayer/multislice, Mucha et al. 2010): las ventanas
temporales consecutivas se acoplan entre si con un peso `omega`, de forma
que una misma palabra "prefiere" quedarse en la misma comunidad de una
ventana a la siguiente (acople "ordinal": ventana t solo se acopla con
t-1 y t+1). Es la version limpia de `AuxFuncLouv.ArmaB` + GenLouvain
(`iterated_genlouvain`) usada en MATLAB.

No existe un equivalente directo a GenLouvain en Python, asi que se
reimplementa el mismo esquema "a mano":

  1. armar la matriz supra-adjacency (N*T x N*T): bloques diagonales con la
     matriz de similitud de cada ventana (ver community_utils.similarity_window)
     + una diagonal desplazada +-N con el acople `omega` entre capas
     consecutivas (exactamente el `AA = AA + omega*spdiags(...,[-N,N],...)`
     de AuxFuncLouv.ArmaB).
  2. correr Louvain UNA sola vez sobre ese supergrafo de N*T nodos
     (networkx.algorithms.community.louvain_communities), en vez de
     ventana por ventana.
  3. Reacomodar la particion resultante (vector de N*T) en una matriz
     (N palabras x T ventanas).

Uso:
    python community_louvain_multilayer.py --timeline ../../Data/TIMELINES/TIMELINE_Spanish.mat \
        --field smoothed --ancho 75 --salto 15 --gamma 1.18 --omega 1.0 \
        --out ../../Data/PARTITIONS/Partition_Spanish_louvain_multilayer.mat

    python community_louvain_multilayer.py --demo
"""

from __future__ import annotations

import argparse

import networkx as nx
import numpy as np
from scipy import sparse

from community_utils import (add_common_args, load_series_for_clustering, make_synthetic_series,
                              save_partition, similarity_window, sliding_frames,
                              community_sizes_over_time)


def build_supra_adjacency(series, frames, ancho, omega):
    """Arma la matriz supra-adjacency (N*T x N*T, sparse) de la red
    multicapa ordinal: bloques diagonales = similitud intra-capa, mas
    acople `omega` entre la misma palabra en capas consecutivas."""
    n = series.shape[0]
    t = len(frames)
    blocks = []
    for f in frames:
        window = series[:, f:f + ancho].T
        blocks.append(sparse.csr_matrix(similarity_window(window)))
    supra = sparse.block_diag(blocks, format="lil")

    # acople ordinal: nodo (i, s) <-> nodo (i, s+1), peso omega
    if omega != 0 and t > 1:
        for s in range(t - 1):
            idx_a = np.arange(n) + s * n
            idx_b = np.arange(n) + (s + 1) * n
            supra[idx_a, idx_b] = supra[idx_a, idx_b].toarray() + omega
            supra[idx_b, idx_a] = supra[idx_b, idx_a].toarray() + omega

    return supra.tocsr()


def multilayer_louvain(series, frames, ancho, gamma, omega, seed=0):
    """Louvain multicapa completo. Devuelve Particion (N palabras x T ventanas)."""
    n = series.shape[0]
    t = len(frames)
    supra = build_supra_adjacency(series, frames, ancho, omega)
    g = nx.from_scipy_sparse_array(supra)
    communities = nx.algorithms.community.louvain_communities(g, weight="weight", resolution=gamma, seed=seed)

    labels = np.zeros(n * t, dtype=int)
    for c_idx, nodes in enumerate(communities, start=1):
        for node in nodes:
            labels[node] = c_idx
    return labels.reshape(t, n).T  # (N, T): nodo (i,s) esta en la posicion i + s*n


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common_args(parser)
    parser.add_argument("--omega", type=float, default=1.0,
                         help="peso de acople entre ventanas consecutivas. OJO: compite con el grado "
                              "intra-capa de cada nodo, que escala con la cantidad de palabras N -- "
                              "para redes grandes puede hacer falta un omega bastante mayor que 1 para "
                              "que el acople temporal sea perceptible (ver --demo)")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    if args.demo:
        words, years, series, labels_true = make_synthetic_series()
        frames = sliding_frames(len(years), ancho=60, salto=20)

        def stability(omega):
            partition = multilayer_louvain(series, frames, ancho=60, gamma=1.0, omega=omega, seed=args.seed)
            return partition, (partition[:, :-1] == partition[:, 1:]).mean()

        # El acople omega compite con el grado intra-capa de cada nodo (que
        # escala con N palabras), asi que un omega chico frente a N es
        # practicamente invisible. La propiedad que importa verificar es que
        # subir omega aumenta la estabilidad temporal de las comunidades
        # (evidencia de que el acople multicapa esta funcionando), no un
        # umbral absoluto -- el omega "correcto" depende del tamano de la red
        # y se elige empiricamente, igual que gamma.
        partition0, stab0 = stability(0.0)
        partition_hi, stab_hi = stability(omega=series.shape[0])  # omega ~ escala del grado intra-capa
        print(f"[demo] ventanas: {len(frames)}, comunidades max: {partition_hi.max()}")
        print(f"[demo] estabilidad temporal sin acople (omega=0):   {stab0:.2f}")
        print(f"[demo] estabilidad temporal con acople (omega grande): {stab_hi:.2f}")
        assert partition_hi.shape == (series.shape[0], len(frames))
        assert stab_hi > stab0, "se esperaba que un omega grande aumente la estabilidad temporal"
        print("community_louvain_multilayer: demo OK")
        return

    if not args.timeline or not args.out:
        parser.error("--timeline y --out son requeridos (o usa --demo)")

    tl, series = load_series_for_clustering(args.timeline, args.field)
    frames = sliding_frames(series.shape[1], args.ancho, args.salto)
    partition = multilayer_louvain(series, frames, args.ancho, args.gamma, args.omega, seed=args.seed)
    save_partition(args.out, tl["base"], "louvain_multilayer", partition, years=tl["years"], frames=frames,
                    ancho=args.ancho, salto=args.salto, gamma=args.gamma, omega=args.omega)
    print(f"[main] Guardado {args.out} ({partition.shape[0]} palabras x {partition.shape[1]} ventanas)")


if __name__ == "__main__":
    main()
