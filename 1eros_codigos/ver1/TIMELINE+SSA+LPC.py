import os, re
import gzip, csv, pickle

import numpy as np
import auxiliar
from collections import defaultdict, Counter
from nltk.stem import SnowballStemmer

from scipy.signal import freqz, find_peaks
from scipy.signal import butter, filtfilt
from pyts.decomposition import SingularSpectrumAnalysis
ssa = SingularSpectrumAnalysis(window_size=110, groups="auto")

base = 'American' # Idioma para el analisis
palabra = 'money' # money dinero argent soldi geld деньги 钱
lematizar = False
version = 2020 # Version descargada de la base
first_year, last_year = (1820, 2019) # Rango de años a considerar en el análisis
years = np.arange(first_year, last_year + 1)
cota = 1e6

gz_files_root = f'../1-gramas/{base}/'
gz_files_out_folder = gz_files_root + 'raw/lista_NOUN_'
output_root = f'../1-gramas/output/'
i=0

##################################################################
#####  GENERAR lista_NOUN_*.txt #######
##################################################################

out_name = gz_files_out_folder + f'{i + 1}' + '.txt'
with open(out_name, 'w', encoding='utf-8') as out:
    i = 0
    for f in os.listdir(gz_files_root):
        if f.endswith('.gz'): 
            
            with gzip.open(gz_files_root + f, 'rt', encoding='utf-8') as entry:
        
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
            # sums = [0, 0, 0]
            # if noun != palabra:
            #     continue

            years_present = 0
            data = {years[_] : 0 for _ in range(len(years))}
            for d in parts[2:]:  # Guardo y colapso repetidos
                y, s, _ = d.split(',') # years, samples, books
                if int(y) in years:
                    data[int(y)] = int(s)
                    # sums[0] += int(s)
                    if int(s) > 0:
                        years_present += 1
                
            # Filtros sobre los datos
            if (sum(data.values()) < cota or years_present < 0.95 * len(years)):
                continue

            if noun_old and noun == noun_old:
                orig = orig + orig_old
                j -= 1
                
                # Fusionar los datos de los años
                for y_old, s_old in data_old.items():
                    # sums[1] += s_old
                    data[y_old] = data.get(y_old, 0) + s_old

            noun_old, orig_old, data_old = noun, orig, data
            if auxiliar.check_noun_content(noun, base):
                continue
            # sums[2] = np.sum(np.array(list(data.values())))
            # print(f'palabra :  {sums}')
            
            # Convertir las claves a enteros ordenados para el array final
            TIMELINE[noun] = [orig, data]
            j += 1

# Guardo la información en un .pkl
pickle_path = os.path.join(output_root, f'TIMELINE_{base}_1.pkl')
with open(pickle_path, 'wb') as f:
    pickle.dump(TIMELINE, f, protocol=pickle.HIGHEST_PROTOCOL)

print(f'{j} sustantivos al aplicar los primeros filtros en {base}')
print(f"{palabra} en TIMELINE_1:", palabra in TIMELINE)
print(f'Palabras guardadas: {len(TIMELINE)}')
print(f'Pickle guardado en: {pickle_path}')

##################################################################
#####  LEMATIZAR #######
##################################################################

if lematizar:
    TIMELINE = {} # Nuevo, post lematizar
    if base == 'American' or base == 'British': 
        stemmer = SnowballStemmer('english')
    else:
        stemmer = SnowballStemmer(base.lower())
    with open(output_root +  f'TIMELINE_{base}_1.pkl', 'rb') as archivo:
        TIMELINE_old = pickle.load(archivo) # Original. Actualmente: noun: (years, samples)
    print(f"{palabra} en TIMELINE_1:", "money" in TIMELINE_old)

    i = 0
    for noun, (orig, data) in TIMELINE_old.items():
        lem_noun = stemmer.stem(noun)

        if lem_noun in TIMELINE_old:
            orig_old, data_old = TIMELINE_old[lem_noun]

            # Sumar las frecuencias año por año
            combined_data = {year: data_old.get(year, 0) + data.get(year, 0) for year in years}
            new_orig = orig_old + orig
        else:
            combined_data = data.copy()
            new_orig = orig.copy()

        TIMELINE[lem_noun] = [new_orig, combined_data]
        i += 1

    print(f"{palabra} en TIMELINE_2:", palabra in TIMELINE)
    print(f'{i} sustantivos tras lematizar en {base}')
    with open(output_root + f'TIMELINE_{base}_2.pkl', 'wb') as out:
        pickle.dump(TIMELINE, out, protocol=pickle.HIGHEST_PROTOCOL)

##################################################################
#####  SSA   +    EXTRAER TRENDS Y OSCILACIONES #######
##################################################################

entry = 'totalcounts-1.txt'
total_years, total_words, _, _ = auxiliar.leer_totales(gz_files_root + entry, first_year, last_year)
year_to_words = {int(year): float(words) for year, words in zip(total_years, total_words)}

if lematizar:
    TIMELINE_file = f"TIMELINE_{base}_2.pkl"
else:
    TIMELINE_file = f"TIMELINE_{base}_1.pkl"
with open(output_root + TIMELINE_file, "rb") as archivo:
    TIMELINE_old = pickle.load(archivo) # Data sin normalizar

TIMELINE = {}
fcosc = np.linspace(2 * np.pi / 350, 2 * np.pi / (2 * np.pi * 1.001), 40)[12]
b, a = butter(6, fcosc, btype='low')  # Diseñar el filtro una sola vez fuera del bucle
print("Sustantivos en TIMELINE:", len(TIMELINE_old))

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

pickle_path = os.path.join(output_root + f"TIMELINE_{base}_3.pkl")
os.makedirs(os.path.dirname(pickle_path), exist_ok=True)
with open(pickle_path, 'wb') as f:
    pickle.dump(TIMELINE, f, protocol=pickle.HIGHEST_PROTOCOL)

print(f'Palabras guardadas: {len(TIMELINE)}')
print(f'Pickle guardado en: {pickle_path}')


##################################################################
#####  LPC  #######
##################################################################

bases = ['American', 'British', 'Italian', 'French', 'German', 'Spanish',  'Russian']
for base in bases:
    import time
    ordenLPC = 50
    nfft = 512
    fs = 1.0
    nrepes = 75 

    with open(output_root + f'TIMELINE_{base}_3.pkl', "rb") as entry:
        TIMELINE = pickle.load(entry) # Data sin normalizar

    columnas = []
    i = 0
    for word, items in TIMELINE.items():
        freqrel = np.asarray(items[3], dtype=float)
        trend = np.asarray(items[4], dtype=float)

        t_iter = time.perf_counter()
        osc = freqrel - trend
        columnas.append(osc)

    print('Columnas construidas')

    # Filas = years; columnas = noun
    OSC = np.column_stack(columnas)

    # std y mean se calculan por columna.
    stds = np.std(OSC, axis=0, ddof=1)
    medias = np.mean(OSC, axis=0)

    valid = np.isfinite(stds) & (stds > 0) & np.isfinite(medias)
    OSC = OSC[:, valid]
    stds = stds[valid]
    medias = medias[valid]
    OSC = OSC / stds
    OSC = OSC - np.mean(OSC, axis=0)
    x = OSC.flatten(order="F")

    Amps = np.zeros((nrepes, nfft))
    for n in range(nrepes):
        coefLPC = auxiliar.lpc(x, ordenLPC)
        w, h = freqz([1.0], coefLPC, worN=nfft, fs=fs)
        Amps[n, :] = 20 * np.log10(np.maximum(np.abs(h), 1e-15))
        print(f'Repetición {n}')

    # Promedio y desviación estándar entre repeticiones
    y = np.mean(Amps, axis=0)
    ystd = np.std(Amps, axis=0, ddof=1)

    # Encontrar picos como findpeaks(y, w)
    peaks, _ = find_peaks(y)
    peak_freq = w[peaks]
    peak_power = y[peaks]
    ind = peak_freq <= 0.2

    MM = {"base": base, "xLPC": w, "yLPC": y, "aLPC": coefLPC, "xFour": np.array([]),
        "yFour": np.array([]), "yLPCstd": ystd, "pks": peak_power[ind],
        "loks": peak_freq[ind], "n_words": int(OSC.shape[1]), "n_samples": int(len(x))}
    with open(output_root + f'LPC_{base}.pkl', "wb") as f:
        pickle.dump(MM, f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Guardado en: {output_root}")
