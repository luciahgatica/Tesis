import os, re
import gzip, csv, pickle

import numpy as np
import auxiliar
from collections import defaultdict, Counter
from nltk.stem import SnowballStemmer
import random
import time

from scipy.signal import freqz, find_peaks, detrend, butter, filtfilt
from scipy.ndimage import uniform_filter1d
from pyts.decomposition import SingularSpectrumAnalysis
ssa = SingularSpectrumAnalysis(window_size=110, groups="auto")

bases = ['Spanish',  'Russian', 'American', 'British', 'Italian', 'French', 'German']
palabras = {'American':'money', 'British':'money', 'Italian':'soldi', 'French':'argent', 'German':'geld',  
            'Russian':'деньги', 'Chinese':'钱', 'Spanish' : 'dinero'}
t0 = time.time()

for base in bases:
    palabra = palabras[base] 
    t0_base = time.time()

    # Configuración sobre la construcción de la base + el resto en auxiliar
    version = 2020 # Version descargada de la base
    first_year, last_year = (1820, 2019) # Rango de años a considerar en el análisis
    years = np.arange(first_year, last_year + 1)
    cota = 1e6
    lematizar = False
    if base in ['Spanish', 'Italian', 'German', 'French']:
        lematizar = True

    # Configuración para obtener los espectros
    ordenLPC = 50
    nfft = 512
    fs = 1.0
    nrepes = 75 
    smooth_four = 500
    Fs_four = 1.0

    random.seed(60)
    gz_files_root = f'1-gramas/{base}/'
    gz_files_out_folder = gz_files_root + 'raw/lista_NOUN_'
    output_root = f'1-gramas/output/'
    test_root = '1-gramas/test/'
    raw_root = gz_files_root + 'raw/'
    sorted_root = gz_files_root + 'sorted'
    i=0

    print(f'Procesando : {base} - lematización : {lematizar} - siguiendo el sustantivo : {palabra}')

##################################################################
#####  GENERAR lista_NOUN_*.txt #######
##################################################################

    if not bool(os.listdir(sorted_root)):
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

        for f in os.listdir(raw_root):    
            with open(raw_root + f, 'r', encoding='utf-8') as lista, \
                open(sorted_root + '/sort_' + f, 'w', encoding='utf-8') as out:
                        for line in sorted(lista.readlines()):
                            out.write(line)
            # os.remove(raw_root + f)
        print('Generados los archivos lista_NOUN')
        print(f'Tiempo total : {round((time.time() - t0) / 60, 2)} - Tiempo en {base} : {round((time.time() - t0_base) / 60, 2)}')

##################################################################
#####  GENERAR TIMELINE_{base}_1.pkl.gz #######
##################################################################

    i = 1
    TIMELINE = {}    

    for sorted_noun in os.listdir(sorted_root):
        print(f'archivo {i}')
        i += 1
        noun_old = False
        with open(sorted_root + '/' + sorted_noun, 'r', encoding='utf-8') as lista:
            for line in lista:
                parts = line.split()
                if not parts:
                    continue

                noun = parts[0]
                orig = [parts[1]]

                years_present = 0
                data = {years[_] : 0 for _ in range(len(years))}
                for d in parts[2:]:  # Guardo y colapso repetidos
                    y, s, _ = d.split(',') # years, samples, books
                    if int(y) in years:
                        data[int(y)] = int(s)
                        if int(s) > 0:
                            years_present += 1
                    
                # Filtros sobre los datos
                if (sum(data.values()) < cota or years_present < 0.95 * len(years)):
                    continue

                if noun_old and noun == noun_old:
                    orig = orig + orig_old
                    
                    # Fusionar los datos de los años
                    for y_old, s_old in data_old.items():
                        data[y_old] = data.get(y_old, 0) + s_old

                noun_old, orig_old, data_old = noun, orig, data
                if auxiliar.check_noun_content(noun, base):
                    continue
                
                # Convertir las claves a enteros ordenados para el array final
                TIMELINE[noun] = [orig, data]

    # Guardo la información en un .pkl
    with open(output_root + f'TIMELINE_{base}_1.pkl', 'wb') as f:
        pickle.dump(TIMELINE, f, protocol=pickle.HIGHEST_PROTOCOL)

    print(f"{palabra} en TIMELINE_1:", palabra in TIMELINE)
    print(f'Palabras guardadas: {len(TIMELINE)}')
    print(f'Pickle guardado en: {output_root}')
    print(f'Tiempo total : {round((time.time() - t0) / 60, 2)} - Tiempo en {base} : {round((time.time() - t0_base) / 60, 2)}')
    
    TEST = dict(random.sample(list(TIMELINE.items()), 100))
    test_nouns = TEST.keys()
    with open(test_root + f'TIMELINE_{base}_TEST_1.pkl', 'wb') as f:
        pickle.dump(TEST, f, protocol=pickle.HIGHEST_PROTOCOL)
    with open(test_root + f'noun_list_{base}.txt', 'wt') as f:
        for i in TEST.keys():
            f.write(i + '\n')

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

        TEST = {}
        for n in test_nouns:
            if n in TIMELINE.keys():
                TEST[n] = TIMELINE[n]
            else:
                TEST[n] = 0
        with open(test_root + f'TIMELINE_{base}_TEST_2.pkl', 'wb') as f:
            pickle.dump(TEST, f, protocol=pickle.HIGHEST_PROTOCOL)
            
        print(f'Tiempo total : {round((time.time() - t0) / 60, 2)} - Tiempo en {base} : {round((time.time() - t0_base) / 60, 2)}')

##################################################################
#####  SSA   +    EXTRAER TRENDS Y OSCILACIONES #######
##################################################################

    total_years, total_words, _, _ = auxiliar.leer_totales(gz_files_root + 'totalcounts-1.txt', first_year, last_year)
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

    os.makedirs(os.path.dirname(output_root + f"TIMELINE_{base}_3.pkl"), exist_ok=True)
    with open(output_root + f"TIMELINE_{base}_3.pkl", 'wb') as f:
        pickle.dump(TIMELINE, f, protocol=pickle.HIGHEST_PROTOCOL)

    print(f'Palabras guardadas: {len(TIMELINE)}')
    print(f'Pickle guardado en: {output_root + f"TIMELINE_{base}_3.pkl"}')
    print(f'Tiempo total : {round((time.time() - t0) / 60, 2)} - Tiempo en {base} : {round((time.time() - t0_base) / 60, 2)}')

    TEST = {}
    for n in test_nouns:
        if n in TIMELINE.keys():
            TEST[n] = TIMELINE[n]
        else:
            TEST[n] = 0
    with open(test_root + f'TIMELINE_{base}_TEST_3.pkl', 'wb') as f:
        pickle.dump(TEST, f, protocol=pickle.HIGHEST_PROTOCOL)


##################################################################
#####       LPC      +     Fourier     #######
##################################################################

    print('Fourier y LPC')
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
        # print(f'Repetición {n}')

    # Promedio y desviación estándar entre repeticiones
    y = np.mean(Amps, axis=0)
    ystd = np.std(Amps, axis=0, ddof=1)

    # Encontrar picos como findpeaks(y, w)
    peaks, _ = find_peaks(y)
    peak_freq = w[peaks]
    peak_power = y[peaks]
    ind = peak_freq <= 0.2

    N_words = OSC.shape[1]
    N_years = OSC.shape[0]
    L_four = N_words * N_years

    # Acumuladores para media y varianza (Welford)
    mean_four = None
    M2_four = None
    for n in range(nrepes):
        OSC_perm = OSC[:, np.random.permutation(N_words)]
        # Concatenar columnas, equivalente a MATLAB vec(:)'
        x_four = OSC_perm.flatten(order="F")

        # Eliminar NaN/inf
        x_four = x_four[np.isfinite(x_four)]
        x_four = x_four - np.mean(x_four)
        x_four = detrend(x_four, type="linear") # Resta la parte lineal a los datos para tirar esa parte del espectro
        L = len(x_four)
        Y = np.fft.fft(x_four)

        # Espectro de amplitud unilateral
        P1 = np.abs(Y) / L
        if L % 2 == 0:
            P1[1:-1] *= 2
        else:
            P1[1:] *= 2

        f = np.fft.fftfreq(L, d=1/Fs_four)
        fr = 1 / N_years
        for j in range(1, 51):
            target_f = fr * j
            indmin = np.argmin(np.abs(f - target_f))
            if 0 < indmin < len(P1) - 1:
                P1[indmin] = (P1[indmin - 1] + P1[indmin + 1]) / 2
        P1_smooth = uniform_filter1d( P1, size=smooth_four, mode="nearest")

        if mean_four is None:
            mean_four = P1_smooth.copy()
            M2_four = np.zeros_like(P1_smooth)
        else:
            delta = P1_smooth - mean_four
            mean_four += delta / (n + 1)
            M2_four += delta * (P1_smooth - mean_four)
        
    f_four = f
    yFour = mean_four
    if nrepes > 1:
        yFourstd = np.sqrt(M2_four / (nrepes - 1))
    else:
        yFourstd = np.zeros_like(yFour)

    MM = {"base": base, "xLPC": w, "yLPC": y, "aLPC": coefLPC, "xFour": f_four,
        "yFour": yFour, "yLPCstd": ystd, "yFourstd": yFourstd, "pks": peak_power[ind],
        "loks": peak_freq[ind], "n_words": int(OSC.shape[1]), "n_samples": int(len(x))}
    
    with open(output_root + f'Fourier_LPC_{base}.pkl', "wb") as f:
        pickle.dump(MM, f, protocol=pickle.HIGHEST_PROTOCOL)

    print('Calculado los espectro Fourier y LPC')
    print(f'Tiempo total : {round((time.time() - t0) / 60, 2)} - Tiempo en {base} : {round((time.time() - t0_base) / 60, 2)}')
