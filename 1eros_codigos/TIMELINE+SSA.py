# from tqdm import tqdm
# import psutil
import os, re
import gzip, csv, pickle, json

import numpy as np
import auxiliar
from collections import defaultdict, Counter
from nltk.stem import SnowballStemmer
import random

from scipy.signal import butter, filtfilt
from pyts.decomposition import SingularSpectrumAnalysis
ssa = SingularSpectrumAnalysis(window_size=110, groups="auto")

base = 'Italian' # Idioma para el analisis
version = 2020 # Version descargada de la base
first_year, last_year = (1820, 2019) # Rango de años a considerar en el análisis
years = np.arange(first_year, last_year + 1)
cota = 1e6
random.seed(60)

gz_files_root = f'../1-gramas/{base}/'
gz_files_out_folder = gz_files_root + 'raw/lista_NOUN_'
output_root = f'../1-gramas/output/'
test_path = '../1-gramas/test/'
i=0

##################################################################
#####  GENERAR lista_NOUN_*.txt #######
##################################################################

for f in os.listdir(gz_files_root):
    if f.endswith('.gz'): 
        out_name = gz_files_out_folder + f'{i + 1}' + '.txt'
        with gzip.open(gz_files_root + f, 'rt', encoding='utf-8') as entry, \
            open(out_name, 'w', encoding='utf-8') as out:
    
                for line in entry:
                    if re.search(r"^([^\t]+)_NOUN\t", line):
                        orig, _, data = line.partition("_NOUN\t")
                        out.write(orig.lower() + '  ' + orig + '    ' + data)

        print(f'{i+1} archivos procesados')
        i+=1    

noun_files_root = gz_files_root + 'raw/'
for f in os.listdir(noun_files_root):    
    with open(noun_files_root + f, 'r', encoding='utf-8') as lista, \
        open(gz_files_root + 'sorted/sort_' + f, 'w', encoding='utf-8') as out:
                for line in sorted(lista.readlines()):
                    out.write(line)
    os.remove(noun_files_root + f)

##################################################################
#####  GENERAR TIMELINE_{base}_1.pkl.gz #######
##################################################################

noun_files_root = gz_files_root + 'sorted'
i = 1
j = 0
TIMELINE = {}    

for noun_file in os.listdir(noun_files_root):
    print(f'archivo {i}')
    i += 1
    noun_old = False
    with open(noun_files_root + '/' + noun_file, 'r', encoding='utf-8') as lista:
        for line in lista:
            parts = line.split()
            if not parts:
                continue

            noun = parts[0]
            orig = [parts[1]]
            if auxiliar.check_noun_content(noun, base):
                continue

            data = {years[i] : 0 for i in range(len(years))}
            for d in parts[2:]:  # Guardo y colapso repetidos
                y, s, _ = d.split(',') # years, samples, books
                y = int(y)
                if y in years:
                    data[y] = int(s)
                
            # Filtros sobre los datos
            if (sum(list(data.values())) < cota or len(list(data.keys())) < 0.95 * (last_year - first_year + 1)):
                continue

            if noun_old and noun == noun_old:
                orig = orig + orig_old
                j -= 1
                
                # Fusionar los datos de los años
                for y_old, s_old in data_old.items():
                    data[y_old] = data.get(y_old, 0) + s_old

            noun_old, orig_old, data_old = noun, orig, data

            # Convertir las claves a enteros ordenados para el array final
            # years = [int(k) for k in data.keys()]
            # samples = list(data.values())
            TIMELINE[noun] = [orig, data]
            j += 1

# Guardo la información en un .pkl
pickle_path = os.path.join(output_root, f'TIMELINE_{base}_1.pkl')
with open(pickle_path, 'wb') as f:
    pickle.dump(TIMELINE, f, protocol=pickle.HIGHEST_PROTOCOL)
print(f'{i} sustantivos al aplicar los primeros filtros en {base}')

print(f'Palabras guardadas: {len(TIMELINE)}')
print(f'Pickle guardado en: {pickle_path}')

TEST = dict(random.sample(list(TIMELINE.items()), 100))
test_nouns = TEST.keys()
with open(test_path + f'TIMELINE_{base}_TEST_1.pkl', 'wb') as f:
    pickle.dump(TEST, f, protocol=pickle.HIGHEST_PROTOCOL)
with open(test_path + f'noun_list_{base}.txt', 'wt') as f:
    for i in TEST.keys():
        f.write(i + '\n')

##################################################################
#####  LEMATIZAR #######
##################################################################

TIMELINE_2 = {} # Nuevo, post lematizar
if base == 'American' or base == 'British': 
    stemmer = SnowballStemmer('english')
else:
    stemmer = SnowballStemmer(base.lower())
with open(output_root +  f'TIMELINE_{base}_1.pkl', 'rb') as archivo:
    TIMELINE_1 = pickle.load(archivo) # Original. Actualmente: noun: (years, samples)

i = 0
for noun, (orig, data) in TIMELINE_1.items():
    lem_noun = stemmer.stem(noun)

    if lem_noun in TIMELINE_2:
        orig_old, data_old = TIMELINE_2[lem_noun]

        # Sumar las frecuencias año por año
        combined_data = {year: data_old.get(year, 0) + data.get(year, 0) for year in years}
        new_orig = orig_old + orig
    else:
        combined_data = data.copy()
        new_orig = orig.copy()
        i += 1

    TIMELINE_2[lem_noun] = [new_orig, combined_data]

print(f'{i} sustantivos tras lematizar en {base}')
with open(output_root + f'TIMELINE_{base}_2.pkl', 'wb') as out:
    pickle.dump(TIMELINE_2, out, protocol=pickle.HIGHEST_PROTOCOL)

TEST = {}
for n in test_nouns:
    if n in TIMELINE_2.keys():
        TEST[n] = TIMELINE_2[n]
    else:
        TEST[n] = 0
with open(test_path + f'TIMELINE_{base}_TEST_2.pkl', 'wb') as f:
    pickle.dump(TEST, f, protocol=pickle.HIGHEST_PROTOCOL)

##################################################################
#####  SSA   +    EXTRAER TRENDS Y OSCILACIONES #######
##################################################################

entry = gz_files_root + 'totalcounts-1.txt'
total_years, total_words, _, _ = auxiliar.leer_totales(entry, first_year, last_year)
year_to_words = {int(year): float(words) for year, words in zip(total_years, total_words)}

with open(f'../1-gramas/output/' + f"TIMELINE_{base}_2.pkl", "rb") as archivo:
    TIMELINE_old = pickle.load(archivo) # Data sin normalizar

TIMELINE = {}
fcosc = np.linspace(2 * np.pi / 350, 2 * np.pi / (2 * np.pi * 1.001), 40)[12]
b, a = butter(6, fcosc, btype='low')  # Diseñar el filtro una sola vez fuera del bucle

# Aplico el SSA por sustantivo
for noun, (orig, data) in TIMELINE_old.items():
    y = np.array(list(data.keys())).astype(np.int32)
    s = np.array(list(data.values())).astype(np.int32)

    freqrel = np.array([s[idx] / year_to_words[year] for idx, year in enumerate(y) if year in year_to_words], dtype=np.float32)

    X_ssa = ssa.fit_transform(freqrel.reshape(1, -1))
    Trends = X_ssa[0, 0].astype(np.float32)
    OscCruda = freqrel - Trends
    OscFilt = filtfilt(b, a, OscCruda).astype(np.float32)

    TIMELINE[noun] = [orig, y, s, freqrel, Trends, OscFilt]

pickle_path = os.path.join('../1-gramas/output/' + f"TIMELINE_{base}_3.pkl")
os.makedirs(os.path.dirname(pickle_path), exist_ok=True)
with open(pickle_path, 'wb') as f:
    pickle.dump(TIMELINE, f, protocol=pickle.HIGHEST_PROTOCOL)

print(f'Palabras guardadas: {len(TIMELINE)}')
print(f'Pickle guardado en: {pickle_path}')

TEST = {}
for n in test_nouns:
    if n in TIMELINE.keys():
        TEST[n] = TIMELINE[n]
    else:
        TEST[n] = 0
with open(test_path + f'TIMELINE_{base}_TEST_3.pkl', 'wb') as f:
    pickle.dump(TEST, f, protocol=pickle.HIGHEST_PROTOCOL)

