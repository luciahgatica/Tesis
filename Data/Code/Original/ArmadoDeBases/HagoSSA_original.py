
# =====================================================================
# ARCHIVO ORIGINAL (copia emprolijada -- el original era un notebook de
# Jupyter, Sustantivos/Code/HagoSSA.ipynb; esta version es el mismo
# codigo "aplanado" en un .py con comentarios que marcan donde empezaba
# cada celda, para que sea mas facil de leer/diffear. La LOGICA de cada
# celda es identica al notebook original, no se cambio nada mas que el
# formato.)
# =====================================================================
#
# QUE ES: el paso de la SSA (Singular Spectrum Analysis) que separa la
# tendencia de largo plazo de la oscilacion en cada serie de frecuencia
# relativa. Es el UNICO paso del pipeline de armado de la base que se
# hace en Python en vez de MATLAB (se usa la libreria `pyts`, que no
# tiene equivalente directo en MATLAB). Se corre a mano, celda por celda,
# entre el paso "lematizar" y el paso "trends y osc" de ArmarTIMELINE.m
# (ver ese archivo en este mismo folder).
#
# Tiene DOS usos separados en el notebook original (dos partes bien
# distintas, ver las celdas mas abajo):
#   A. SSA sobre los TOTALES globales de palabras/libros de una base
#      (celdas 2-6) -- un chequeo/analisis aparte, no es necesario para
#      armar TIMELINE.
#   B. SSA palabra por palabra sobre toda la base (celdas 7-8) -- ESTE es
#      el que efectivamente alimenta el paso "trends y osc" de
#      ArmarTIMELINE.m.
#
# ENTRADA ESPERADA (parte B, la relevante para armar la base):
#   TIMELINE_<Base>_4.mat -- un .mat de MATLAB con la variable TIMELINE
#   (struct array con al menos los campos `word` y `freqrel`), cargado con
#   scipy.io.loadmat. OJO: el indexado de scipy.io.loadmat para leer
#   `word`/`freqrel` cambia segun la base (el struct array de MATLAB se
#   carga distinto para 'Google' vs 'COHA' vs 'Spanish'/'French' -- ver el
#   if/elif de la celda de abajo, es una particularidad del formato .mat
#   que exporta cada version del pipeline, no un capricho).
#
# SALIDA: un archivo .txt POR PALABRA (!) en `<folder>Python/<Base>_<indice>.txt`,
# 2 lineas: la palabra, despues los valores de la tendencia separados por
# espacio (`np.savetxt`). Con ~5000 palabras por base esto son ~5000
# archivos chiquitos -- es el "puente" MATLAB<->Python que la version
# limpia de Sustantivos/Code/Pipeline reemplaza por un unico .mat
# compartido (ver Pipeline/README.md, seccion "por que MATLAB y Python
# comparten los mismos .mat").
#
# DEPENDENCIAS: numpy, matplotlib, pyts (`pip install pyts`), scipy.
# =====================================================================

import numpy as np
import matplotlib.pyplot as plt
from pyts.decomposition import SingularSpectrumAnalysis
import pickle
from scipy.io import loadmat

# # --- celda: cargo los totales (words/books) de todas las bases ---
# folder = '/home/alejandro/Dropbox/Sustantivos/Data/Totales/'
# data = loadmat(folder + 'Totales.mat')
# data = data['M']

# # --- celda: elijo una base (indb = indice dentro de Totales.mat) ---
# indb = 7
# base = data[0][indb][0][0]
# years = data[0][indb][1][0]
# Words = data[0][indb][2][0]
# Books = data[0][indb][3][0]
# base  # 'COHA' en el notebook original

# # --- celda: SSA sobre la serie total de palabras (Words) de la base ---
# ssa = SingularSpectrumAnalysis(window_size=110, groups="auto")
# X_ssa = ssa.fit_transform(Words.reshape(1, -1))
# trend_words = X_ssa[0, 0]
# osc = X_ssa[0, 1]
# plt.plot(years, Words)
# plt.plot(years, trend_words)
# plt.xlim((1820, 2020))
# plt.yscale('log')

# # --- celda: SSA sobre la serie total de libros (Books) de la base ---
# ssa = SingularSpectrumAnalysis(window_size=110, groups="auto")
# X_ssa = ssa.fit_transform(Books.reshape(1, -1))
# trend_books = X_ssa[0, 0]
# osc = X_ssa[0, 1]
# plt.plot(years, Books)
# plt.plot(years, trend_books)
# plt.xlim((1820, 2020))
# plt.yscale('log')

# # --- celda: guardo la tendencia de los totales (parte A, analisis aparte) ---
# filename = f'{folder}TrendTotales_{base}.txt'
# with open(filename, 'w') as f:
#     # Escribir la primera linea con el texto
#     f.write(base + '\n')
#     # Escribir el primer array en la segunda linea
#     np.savetxt(f, [trend_words], fmt='%.12f')
#     # Escribir el segundo array en la tercera linea
#     np.savetxt(f, [trend_books], fmt='%.12f')

# =====================================================================
# --- celda: PARTE B -- esta es la que alimenta TIMELINE_<Base>_3.mat ---
# =====================================================================

base = 'Google'
idioma = 'Italian'
folder_1 = f'/home/alepardo/CodigosLu/1-gramas/outputMatlab/'
folder_2 = f'/home/alepardo/CodigosLu/1-gramas/outputMatlab/{idioma}/SSA/'
data = loadmat(folder_1 + 'TIMELINE_' + idioma + '_2.mat')
TIMELINE = data['TIMELINE']
if base == 'COHA':
    N = len(TIMELINE)
elif base == 'Google' or base == 'Spanish' or base == 'French':
    N = len(TIMELINE[0]) 

# --- celda: SSA palabra por palabra + exporto un .txt por palabra ---
for indp in range(0,N,1):
    # el indexado del struct cargado por loadmat difiere segun la base
    # (particularidad de como quedo armado cada TIMELINE_<Base>_4.mat,
    # no una eleccion de diseño -- ver nota en la cabecera de este archivo)
    if base == 'Google':
        freqrel = TIMELINE[0, indp][4] 
        word = TIMELINE[0, :][indp][0]
    elif base == 'COHA':
        freqrel = TIMELINE[indp][0][6]
        word = TIMELINE[indp][0][0][0]
    elif base == 'Spanish' or base == 'French' or base == 'Italian':
        word = TIMELINE[0][indp][0][0]
        freqrel = TIMELINE[0, indp][3]

    # freqrel = np.array([freqrel])
    ssa = SingularSpectrumAnalysis(window_size=110, groups="auto")
    X_ssa = ssa.fit_transform(freqrel.transpose()) 
    trend = X_ssa[0, 0]
    osc = X_ssa[0, 1]
    filename = f'{folder_2}/{idioma}_{indp}.txt'

    with open(filename, 'w') as f:
        # Escribir la primera linea con el texto
        f.write(word + '\n')
        # Escribir el primer array en la segunda linea
        np.savetxt(f, [trend], fmt='%.12f')
        # Escribir el segundo array en la tercera linea
        np.savetxt(f, [osc], fmt='%.12f')

# --- celda suelta de chequeo manual (queda tal cual en el notebook original) ---
TIMELINE[0][5][0][0]  # 'ley'
