#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =====================================================================
# ARCHIVO ORIGINAL (copia sin cambios de codigo, solo se agrego esta
# cabecera).
# =====================================================================
#
# QUE ES: script suelto para lematizar/stemmizar la lista de sustantivos
# rusos (unico idioma para el que el pipeline usa un stemmer en vez de las
# reglas de plural/mayusculas de LoadFunc.m/Corpus.m -- el ruso tiene
# muchas mas formas flexivas por sustantivo que hacen inviable una lista
# de reglas de sufijo a mano). Se corre A MANO, por afuera del resto del
# pipeline de MATLAB, entre el paso de carga y el de armado final de
# TIMELINE (ver la celda "lematizar" de ArmarTIMELINE.m).
#
# ENTRADA ESPERADA: Data/ru2020/WordsIn_ru2020.txt -- una palabra por
# linea (lista de sustantivos ya cargados/filtrados por el paso anterior).
#
# SALIDA: Data/ru2020/WordsOut_ru2020.txt -- mismo orden, una raiz
# (stem) por linea, que despues se vuelve a leer desde MATLAB para agrupar
# palabras que comparten raiz.
#
# DEPENDENCIAS: nltk (`pip install nltk`) -- SnowballStemmer no necesita
# descargar ningun corpus adicional, es un stemmer basado en reglas.
#
# NOTAS: ruta de entrada/salida hardcodeada y absoluta
# (/home/alejandro/Dropbox/...) -- hay que editarla para correr esto en
# otra maquina. Ver Sustantivos/Code/Original/README.md.
# =====================================================================
"""
Created on Tue Nov  2 20:13:14 2021

@author: alejandro
"""

import numpy as np
from nltk.stem import SnowballStemmer
stemmer = SnowballStemmer("italian")

with open('/home/alepardo/CodigosLu/1-gramas/outputMatlab/Words_it.txt') as f:
    sustantivos = f.readlines()


lemas=[]

for j in range(len(sustantivos)):
    print(len(sustantivos)-j)
    #lemas.append(stemmer.stem(sustantivos[j][:-1]))
    lemas.append(stemmer.stem(sustantivos[j][:-1]))
    
f=open('/home/alepardo/CodigosLu/1-gramas/outputMatlab/WordsOut_it.txt','w')
for ele in lemas:
    f.write(ele+'\n')

f.close()
