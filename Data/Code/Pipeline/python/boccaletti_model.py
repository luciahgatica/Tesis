#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
boccaletti_model.py
======================

Red de osciladores de Kuramoto con ACOPLAMIENTO ADAPTATIVO, del paper:

    S. Boccaletti, M. Ivanchenko, V. Latora, A. Pluchino, A. Rapisarda,
    "Detecting complex network modularity by dynamical clustering",
    Phys. Rev. E 75, 045102(R) (2007). https://arxiv.org/abs/physics/0607179

Es el modelo al que el repo original de la tesis llama "Bocaletti"
(`Sustantivos/Code/AuxFuncBoc.m`, `Bocaletti*.m`, `BocalettiCluster*.m`,
`RK4Bocaletti.m`, `KuramotoCluster.m`) -- NO confundir con el otro modelo
dinamico del repo (oscilador de Hopf/Stuart-Landau ajustado por palabra,
`fp_nouns*.m`/`PolarFun.m`/`LoadFunc.LotkaVolterra`), que es un modelo
DISTINTO y no esta cubierto por este archivo.

EL MODELO
---------
Cada nodo `i` es un oscilador de fase con frecuencia natural `w_i`:

    dθ_i/dt = w_i + λ · Σ_{k∈vecinos(i)} p_ik(t) · sin(θ_k - θ_i)

El peso de acoplamiento `p_ik(t)` NO es fijo: se adapta con una regla
Hebbiana de memoria `T` (ventana rectangular) segun cuanto se sincronizaron
las fases `i,k` en el pasado reciente [t-T, t]:

    I_ik(t) = promedio en [t-T, t] de exp(i·(θ_k(t') - θ_i(t')))
    p_ik(t) = |I_ik(t)| / Σ_l |I_il(t)|          (normalizado por fila)

Con el tiempo, los pesos se auto-organizan: quedan altos entre nodos que se
sincronizan seguido y bajos entre los que no. Esa matriz de pesos adaptados
es justamente la que se usa para EXTRAER comunidades (con Louvain, ver
`community_louvain_simple.py`), y por eso el modelo sirve para poner a
prueba el propio metodo de deteccion de comunidades sobre una red
sintetica con estructura de comunidad conocida de antemano (ground truth) --
exactamente el experimento del paper de Boccaletti et al.

NOTA DE IMPLEMENTACION: el codigo original (`AuxFuncBoc.PesoPunto`/
`IntPrimera`/`IntActualiza`) integra `I_ik(t)` de forma INCREMENTAL (una
ODE auxiliar) por eficiencia en simulaciones grandes. Aca se RECALCULA
directamente el promedio sobre la ventana de historia guardada en cada
paso -- mismo resultado en el limite estacionario, mucho mas simple de
leer y verificar, a costa de ser mas lento para simulaciones muy largas
(ver parametro `weight_recompute_every` para controlar ese costo).

USO
---
Simulacion "a mano":

    from boccaletti_model import planted_partition_graph, simulate, critical_coupling
    adjacency, labels_true = planted_partition_graph(sizes=[20, 20, 20], p_in=0.5, p_out=0.02, seed=0)
    lam = 1.5 * critical_coupling(width=1.0)
    result = simulate(adjacency, lam=lam, mem_window=5.0, t0=0, tfinal=60, h=0.05, seed=0)
    # result['t'] (n_steps,), result['theta'] (n_steps x N), result['order_parameter'] (n_steps,),
    # result['weights'] (N x N, pesos adaptados al final de la simulacion)

Demo (arma una red con 3 comunidades plantadas, simula, y corre Louvain
sobre los pesos adaptados para ver si las recupera):

    python boccaletti_model.py --demo
"""

from __future__ import annotations

import argparse

import numpy as np

# ---------------------------------------------------------------------------
# Redes de prueba (con o sin estructura de comunidad conocida)
# ---------------------------------------------------------------------------

def planted_partition_graph(sizes, p_in, p_out, seed=None):
    """Red sintetica de prueba con comunidades "plantadas" (stochastic block
    model): `len(sizes)` comunidades, la c-esima de tamano `sizes[c]`, con
    probabilidad `p_in` de arista DENTRO de una comunidad y `p_out` de
    arista ENTRE comunidades distintas -- el tipo de red que Boccaletti et
    al. 2007 usan para poner a prueba el metodo de deteccion de comunidades
    dinamicas (ground truth conocido = `labels`).

    Devuelve (adjacency: (N,N) bool simetrica sin diagonal, labels: (N,) int
    con el indice de comunidad real 0-based de cada nodo).
    """
    rng = np.random.default_rng(seed)
    n = sum(sizes)
    labels = np.repeat(np.arange(len(sizes)), sizes)
    same_community = labels[:, None] == labels[None, :]
    probs = np.where(same_community, p_in, p_out)
    rand = rng.random((n, n))
    adjacency = np.triu(rand < probs, k=1)
    adjacency = adjacency | adjacency.T
    return adjacency, labels


def random_k_regular_graph(n, k, seed=None):
    """Red aleatoria sin estructura de comunidad, cada nodo con (aprox.) `k`
    vecinos -- equivalente a `AuxFuncBoc.Conex` con la red completa como un
    unico grupo (sin comunidades plantadas), usada como caso "nulo"/control."""
    import networkx as nx
    g = nx.random_regular_graph(k, n, seed=seed)
    return nx.to_numpy_array(g).astype(bool), np.zeros(n, dtype=int)


# ---------------------------------------------------------------------------
# Frecuencias naturales y acoplamiento critico
# ---------------------------------------------------------------------------

def sample_natural_frequencies(n, width=1.0, center=0.0, seed=None):
    """Frecuencias naturales w_i, uniformes en [center-width/2, center+width/2]
    -- equivalente a `AuxFuncBoc.DistFrec(..., 'Constante')`."""
    rng = np.random.default_rng(seed)
    return center + width * (rng.random(n) - 0.5)


def critical_coupling(width):
    """Acoplamiento critico de campo medio λ_c = 2·ancho/π (formula de
    Kuramoto para una distribucion uniforme de frecuencias naturales de
    ancho `width`) -- referencia para elegir `lam` en `simulate()` como una
    fraccion/multiplo de este valor (mismo criterio que usan los drivers
    originales, `lambda` siempre se expresa relativo a `LC`)."""
    return 2.0 * width / np.pi


# ---------------------------------------------------------------------------
# El modelo: ecuacion de fase + pesos adaptativos + integrador RK4
# ---------------------------------------------------------------------------

def _phase_rhs(theta, adjacency, weights, wi, lam):
    """dθ/dt de la ecuacion de Kuramoto con acoplamiento pesado --
    equivalente a `AuxFuncBoc.FasePunto`."""
    diff = theta[np.newaxis, :] - theta[:, np.newaxis]  # diff[i,k] = theta_k - theta_i
    coupling = np.sum(adjacency * weights * np.sin(diff), axis=1)
    return wi + lam * coupling


def _adaptive_weights(theta_history, t_history, t_now, mem_window, adjacency):
    """Recalcula los pesos adaptativos p_ik en base al promedio de
    exp(i·(θ_k-θ_i)) en la ventana de memoria [t_now-mem_window, t_now] --
    ver nota de implementacion en el docstring del modulo."""
    mask = t_history >= (t_now - mem_window)
    window = theta_history[mask]  # (Tw, N)
    if window.shape[0] < 2:
        # todavia no hay suficiente historia -- pesos uniformes por fila (1/grado)
        deg = adjacency.sum(axis=1, keepdims=True).astype(float)
        deg[deg == 0] = 1.0
        return adjacency / deg
    diff = window[:, np.newaxis, :] - window[:, :, np.newaxis]  # diff[t,i,k] = theta_k(t)-theta_i(t)
    i_ik = np.mean(np.exp(1j * diff), axis=0)  # (N, N)
    p_target = np.abs(i_ik) * adjacency
    row_sum = p_target.sum(axis=1, keepdims=True)
    row_sum[row_sum == 0] = 1.0
    return p_target / row_sum


def simulate(adjacency, lam, mem_window, t0, tfinal, h, wi=None, width=1.0,
             center=0.0, theta0=None, weight_recompute_every=1, seed=None):
    """Corre la simulacion completa: integra la fase de los `N` osciladores
    con RK4 de paso fijo `h`, recalculando los pesos adaptativos cada
    `weight_recompute_every` pasos (subir este numero acelera la
    simulacion a costa de una adaptacion mas "escalonada").

    Parametros
    ----------
    adjacency : (N,N) bool -- topologia de la red (ver planted_partition_graph/
        random_k_regular_graph)
    lam       : acoplamiento global λ (tipicamente un multiplo de
        critical_coupling(width))
    mem_window: ventana de memoria T de la adaptacion de pesos (mismas
        unidades que t0/tfinal/h)
    wi        : (N,) frecuencias naturales; si es None se muestrean con
        sample_natural_frequencies(N, width, center, seed)
    theta0    : (N,) fase inicial; si es None, uniforme en [0, 2π)

    Devuelve un dict: t (n_steps,), theta (n_steps x N), order_parameter
    (n_steps,), weights (N x N, los pesos adaptados al final de la
    simulacion), wi (N,).
    """
    rng = np.random.default_rng(seed)
    n = adjacency.shape[0]
    if wi is None:
        wi = sample_natural_frequencies(n, width=width, center=center, seed=seed)
    if theta0 is None:
        theta0 = rng.uniform(0, 2 * np.pi, n)

    deg = adjacency.sum(axis=1, keepdims=True).astype(float)
    deg[deg == 0] = 1.0
    weights = adjacency / deg  # inicializacion uniforme (1/grado por fila)

    n_steps = int(round((tfinal - t0) / h)) + 1
    t = t0 + h * np.arange(n_steps)
    theta_hist = np.zeros((n_steps, n))
    theta_hist[0] = theta0
    theta = theta0.copy()

    for i in range(1, n_steps):
        if (i - 1) % weight_recompute_every == 0:
            weights = _adaptive_weights(theta_hist[:i], t[:i], t[i - 1], mem_window, adjacency)
        s1 = _phase_rhs(theta, adjacency, weights, wi, lam)
        s2 = _phase_rhs(theta + h / 2 * s1, adjacency, weights, wi, lam)
        s3 = _phase_rhs(theta + h / 2 * s2, adjacency, weights, wi, lam)
        s4 = _phase_rhs(theta + h * s3, adjacency, weights, wi, lam)
        theta = theta + h / 6 * (s1 + 2 * s2 + 2 * s3 + s4)
        theta_hist[i] = theta

    order = order_parameter(theta_hist)
    return {"t": t, "theta": theta_hist, "order_parameter": order, "weights": weights, "wi": wi}


# ---------------------------------------------------------------------------
# Metricas
# ---------------------------------------------------------------------------

def order_parameter(theta, node_mask=None):
    """Parametro de orden de Kuramoto r(t) = |mean_i(exp(i*theta_i(t)))| --
    0 = desincronizado, 1 = totalmente sincronizado. Si se pasa `node_mask`
    (booleano, tamano N), lo calcula solo sobre ese subconjunto de nodos
    (sincronizacion DENTRO de una comunidad) -- equivalente a
    `AuxFuncBoc.ParOrdenOsc`/`LoadFunc.ParOrdenOsc`."""
    th = theta if node_mask is None else theta[:, node_mask]
    return np.abs(np.mean(np.exp(1j * th), axis=1))


def rand_index(labels_true, labels_pred):
    """Rand Index simple (no ajustado por azar): fraccion de pares de nodos
    en que ambas particiones coinciden en "mismo cluster" o "distinto
    cluster". Sirve para comparar la particion recuperada por
    detect_communities() contra el ground truth de planted_partition_graph()
    -- mismo rol que RandIndex.m del repo original."""
    labels_true = np.asarray(labels_true)
    labels_pred = np.asarray(labels_pred)
    n = len(labels_true)
    same_true = labels_true[:, None] == labels_true[None, :]
    same_pred = labels_pred[:, None] == labels_pred[None, :]
    agree = same_true == same_pred
    iu = np.triu_indices(n, k=1)
    return agree[iu].mean()


# ---------------------------------------------------------------------------
# Puente con la deteccion de comunidades (Louvain sobre los pesos adaptados)
# ---------------------------------------------------------------------------

def detect_communities(weights, gamma=1.0, seed=0):
    """Corre Louvain sobre la matriz de pesos adaptados final (simetrizada)
    para extraer comunidades -- mismo mecanismo que `AuxFuncBoc.HaceLouvain`
    en el repo original, reusando `community_louvain_simple.louvain_window`
    de este mismo pipeline (ver ese archivo para la implementacion)."""
    from community_louvain_simple import louvain_window

    sym = (weights + weights.T) / 2.0
    return louvain_window(sym, gamma, seed=seed)


# ---------------------------------------------------------------------------
# Demo / autotest
# ---------------------------------------------------------------------------

def demo():
    print("[demo] armando red con 3 comunidades plantadas (20 nodos c/u, p_in=0.5, p_out=0.02)...")
    adjacency, labels_true = planted_partition_graph(sizes=[20, 20, 20], p_in=0.5, p_out=0.02, seed=0)

    width = 1.0
    lc = critical_coupling(width)
    lam = 1.5 * lc
    print(f"[demo] acoplamiento critico lambda_c={lc:.3f} (ancho={width}), uso lambda={lam:.3f}")

    result = simulate(adjacency, lam=lam, mem_window=5.0, t0=0, tfinal=60, h=0.05,
                       width=width, weight_recompute_every=5, seed=0)
    print(f"[demo] parametro de orden global final: {result['order_parameter'][-1]:.3f}")

    labels_pred = detect_communities(result["weights"], gamma=1.0, seed=0)
    ri = rand_index(labels_true, labels_pred)
    n_coms = len(set(labels_pred))
    print(f"[demo] comunidades detectadas por Louvain sobre los pesos adaptados: {n_coms}")
    print(f"[demo] Rand Index vs. las 3 comunidades plantadas (ground truth): {ri:.3f}")

    assert result["theta"].shape == (result["t"].shape[0], adjacency.shape[0])
    assert 0.0 <= result["order_parameter"][-1] <= 1.0
    assert ri > 0.7, "se esperaba que Louvain recupere bien la estructura plantada (Rand Index > 0.7)"
    print("boccaletti_model: demo OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--demo", action="store_true", help="corre el demo (red con comunidades plantadas) y sale")
    parser.add_argument("--sizes", type=int, nargs="+", default=[20, 20, 20],
                         help="tamano de cada comunidad plantada")
    parser.add_argument("--p-in", type=float, default=0.5)
    parser.add_argument("--p-out", type=float, default=0.02)
    parser.add_argument("--lam-factor", type=float, default=1.5, help="lambda como multiplo de lambda_c")
    parser.add_argument("--mem-window", type=float, default=5.0)
    parser.add_argument("--t0", type=float, default=0.0)
    parser.add_argument("--tfinal", type=float, default=60.0)
    parser.add_argument("--h", type=float, default=0.05)
    parser.add_argument("--gamma", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--out", help="ruta .npz de salida (t, theta, order_parameter, weights, wi, labels_pred)")
    args = parser.parse_args()

    if args.demo:
        demo()
        return

    adjacency, labels_true = planted_partition_graph(args.sizes, args.p_in, args.p_out, seed=args.seed)
    lam = args.lam_factor * critical_coupling(width=1.0)
    result = simulate(adjacency, lam=lam, mem_window=args.mem_window, t0=args.t0, tfinal=args.tfinal,
                       h=args.h, seed=args.seed)
    labels_pred = detect_communities(result["weights"], gamma=args.gamma, seed=args.seed)
    ri = rand_index(labels_true, labels_pred)
    print(f"[main] N={adjacency.shape[0]}, lambda={lam:.3f}, orden final={result['order_parameter'][-1]:.3f}, "
          f"comunidades={len(set(labels_pred))}, Rand Index={ri:.3f}")

    if args.out:
        np.savez(args.out, t=result["t"], theta=result["theta"], order_parameter=result["order_parameter"],
                  weights=result["weights"], wi=result["wi"], labels_true=labels_true, labels_pred=labels_pred)
        print(f"[main] Guardado {args.out}")


if __name__ == "__main__":
    main()
