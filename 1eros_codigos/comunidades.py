import numpy as np
import time
import pickle 
from scipy.signal import hilbert
import random
import matplotlib.pyplot as plt
import networkx as nx
import igraph as ig

from scipy import sparse

def ParOrdenPares(OSC, frames, ancho): 
    '''
    Hace la matriz de correlaciones de fase entre sustantivos 

    es una matriz simétrica y de diagonal nula, sólo interesan las entradas de una triangular en el calculo
    
    ParPar : tensor de NxNxL dónde N es la cantidad de sust y L el frame 'temporal' a considerar
            En un dado frame, la matriz de NxN marca la correlación de fase entre sust, ParPar_ij es correlación de fase entre la serie osc de sust i con la serie osc de sust j

    ParPar va permitir construir el grafo de similaridad
    '''
    N = OSC.shape[0]
    fase = np.unwrap(np.angle(hilbert(OSC, axis=1)), axis=1)
    L = len(frames)
    ParPar = np.zeros((N, N, L))

    # Recorrer pares de osciladores
    for i in range(N-1):
        for j in range(i+1, N):
            # Parametro de orden para el par (i,j)
            par = np.abs(np.mean(np.exp(1j * fase[[i, j], :]), axis=0))

            # Evaluar cada intervalo temporal
            for t, frame in enumerate(frames):
                partime = par[frame:frame+ancho+1]
                ParPar[i, j, t] = np.mean(partime)
                ParPar[j, i, t] = ParPar[i, j, t]
    return ParPar 

def HaceLouvainPar(ParPar, gamma, frames):

    # Dimensiones de la red
    N = ParPar.shape[0]
    T = len(frames)
    Part = np.zeros((N, T), dtype=int)
    ncoms = 0
    for t in range(T): # Analiza por ventana temporal
        ventana = ParPar[:, :, t]

        # Construir matriz de modularidad
        # B = ArmaB_par(ventana, gamma)
        g = ig.Graph.Weighted_Adjacency(ventana.tolist(), mode="undirected", loops=False)
        comunidades = g.community_multilevel(weights="weight", resolution=gamma)
        S = np.array(comunidades.membership)

        # Guardar partición
        Part[:, t] = S
        ncoms += len(np.unique(S))

    M = {"Particion": Part, "gamma": gamma, "ncoms": ncoms}
    return M


output_root = f'1-gramas/output/'
base = 'Italian'
with open(output_root + f'TIMELINE_{base}_3.pkl', "rb") as entry:
    TIMELINE = pickle.load(entry)

TEST = dict(random.sample(list(TIMELINE.items()), 100))
anchos = [75] # 199;% 50 30];
saltos = [15, 36] #;% 10 5];
gammas = [1.18] #[1.4 1.45 1.5];

OSC = []
for noun, data in TEST.items():
    OSCi = data[-1]
    OSC.append(OSCi)

OSC = np.array(OSC)
OSC -= np.tile(np.mean(OSC, axis=1)[:, np.newaxis], (1, 200))
OSC /= np.tile(np.max(OSC, axis=1)[:, np.newaxis], (1, 200))

SS = {}
i = 0

for inda, ancho in enumerate(anchos):
    ancho = anchos[inda]
    salto = saltos[inda]
    frames = np.arange(1, len(OSC[0])-ancho, salto)
    t0 = time.time()

    ParPar = ParOrdenPares(OSC, frames, ancho)
    print(f'Oscilación {inda} - {int(abs(t0 - time.time())/60)} minutos')

    for ind in range(len(gammas)):
        gamma = gammas[ind]
        t1 = time.time()

        M = HaceLouvainPar(ParPar, gamma, frames)
        with open(output_root + f'comunidades/Partial_{i}.pkl', 'wb') as f:
            pickle.dump(M, f, protocol=pickle.HIGHEST_PROTOCOL) # Analogo parsavePartial
        i += 1

        print(f'Se encontraron {M['ncoms']} comunidades en {base}')
        print('Iteración de Louvain guardada')
        print(f'Pasaron {int(abs(t1 - time.time())/60)} minutos en gamma : {gamma}')
        print(f'Pasaron {int(abs(t0 - time.time())/60)} minutos en la ventana')

    N = []
    for ind in range(len(gammas)): # Analogo a unetodo, sólo tiene sentido separar los loops si se usan varios gammas
        with open(output_root + f'comunidades/Partial_{ind}.pkl', 'rb') as f:
            M = pickle.load(f)
        N.append(M.copy())

        SS['todo'] = N
        SS['ancho'] = ancho
        SS['salto'] = salto

        # SS = {'partitions', 'gamma', 'ncoms', 'ancho', 'salto'}

with open(output_root + f'comunidades/PARTITION_{base}.pkl', 'wb') as f:
    pickle.dump(SS, f, protocol=pickle.HIGHEST_PROTOCOL) 


def calcularTamanosComunidadesPorTiempo(S):
    N, T = S.shape
    # Máxima cantidad de comunidades encontrada en una ventana
    ncoms = max(len(np.unique(S[:, t])) for t in range(T))
    tamanosComunidades = np.zeros((ncoms, T), dtype=int)

    for t in range(T):
        # Etiquetas y tamaños de las comunidades en la ventana t
        labels, counts = np.unique(S[:, t], return_counts=True)
        tamanosComunidades[:len(counts), t] = counts
    return tamanosComunidades

S = SS["todo"][0]["Particion"]
tamanos = calcularTamanosComunidadesPorTiempo(S)

print(tamanos.shape)

plt.hist(tamanos)
plt.show()


t = 0 

A = ParPar[:, :, t]
S = M["Particion"][:, t]
nombres = list(TEST.keys())
G = nx.Graph()

# Agregar nodos con sus comunidades y nombres
for i in range(len(S)):
    G.add_node(i, nombre=nombres[i], comunidad=S[i])

# Agregar enlaces ponderados
for i in range(len(S)):
    for j in range(i+1, len(S)):
        peso = A[i, j]

        if peso > 0:
            G.add_edge(i, j, weight=peso)

# Pesos de los enlaces
pesos = np.array([d["weight"] for _, _, d in G.edges(data=True)])
umbral = np.percentile(pesos, 95)

# Grafo para visualización
G_vis = nx.Graph()

# Conservar todos los nodos
G_vis.add_nodes_from(G.nodes(data=True))

# Conservar solamente los enlaces fuertes
for u, v, data in G.edges(data=True):
    if data["weight"] >= umbral:
        G_vis.add_edge(u, v, weight=data["weight"])

print(f"Umbral de peso: {umbral:.3f}")
print(f"Nodos: {G_vis.number_of_nodes()}")
print(f"Enlaces mostrados: {G_vis.number_of_edges()}")

# Posiciones de los nodos
pos = nx.spring_layout(G_vis, seed=42, weight="weight", iterations=100)

# Comunidades presentes
comunidades = np.unique(S)

# Asignar colores
cmap = plt.cm.get_cmap("tab20", len(comunidades))
color_comunidad = {comunidad: cmap(i) for i, comunidad in enumerate(comunidades)}
node_colors = [color_comunidad[G_vis.nodes[n]["comunidad"]] for n in G_vis.nodes]

# Grosor de los enlaces proporcional a su peso
edge_weights = np.array([data["weight"] for _, _, data in G_vis.edges(data=True)])
if len(edge_weights) > 0:
    widths = 0.2 + 2.5 * ((edge_weights - edge_weights.min()) / (edge_weights.max() - edge_weights.min() + 1e-12))
else:
    widths = []

# Figura
fig, ax = plt.subplots(figsize=(12, 10)) 
nx.draw_networkx_edges(G_vis, pos, ax=ax, width=widths, alpha=0.25, edge_color="gray")
nx.draw_networkx_nodes(G_vis, pos, ax=ax, node_color=node_colors, 
                        node_size=100, edgecolors="black", linewidths=0.4)
ax.set_title(f"Comunidades — ventana {t} — gamma={M['gamma']}", fontsize=15)
ax.axis("off")

plt.tight_layout()
plt.show()