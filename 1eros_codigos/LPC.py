import pickle, os
import numpy as np
from scipy.linalg import solve_toeplitz
from scipy.signal import freqz, find_peaks

base = 'American'
first_year, last_year = (1820, 2019) # Rango de años a considerar en el análisis
years = np.arange(first_year, last_year + 1)
cota = 1e6

gz_files_root = f'1-gramas/{base}/'
gz_files_out_folder = gz_files_root + 'raw/lista_NOUN_'
output_root = f'1-gramas/output/'

ordenLPC = 50
nfft = 512
fs = 1.0
nrepes = 75 
MM = {}
yds = [1.2, 1.2, 1.4, 1.2, 1.5]
yus = [2.7, 3, 2.3, 2.7, 3.3]

MM['base'] = base
with open(output_root + f'TIMELINE_{base}_3.pkl', "rb") as entry:
    TIMELINE = pickle.load(entry)
N = len(TIMELINE)
# TIMELINE[noun] = [orig, y, s, freqrel, Trends, OscFilt]

columnas = []
for data in TIMELINE.values():
    freqrel = np.asarray(data[3], dtype=float).reshape(-1)
    trend = np.asarray(data[4], dtype=float).reshape(-1)

    osc = freqrel - trend
    columnas.append(osc)
print('ok')

# Filas = años; columnas = palabras
OSC = np.column_stack(columnas)

# Normalización por palabra (por columna)
stds = np.std(OSC, axis=0, ddof=1)
medias = np.mean(OSC, axis=0)

valid = np.isfinite(stds) & (stds > 0)
OSC = OSC[:, valid]
stds = stds[valid]

OSC = OSC / stds
OSC = OSC - np.mean(OSC, axis=0)
Amps = np.zeros((nrepes,nfft))
print('ok')

def lpc(x, order):
    """
    Estimación LPC mediante autocorrelación y ecuaciones
    de Yule-Walker, equivalente en método a MATLAB lpc.

    Devuelve a = [1, a1, ..., a_order].
    """
    x = np.asarray(x, dtype=float)
    print(1)
    x = x - np.mean(x)
    print(2)
    # Autocorrelación sesgada (normalizada por N)
    r_full = np.correlate(x, x, mode="full")
    print(3)
    r = r_full[len(x) - 1:] / len(x)
    print(4)
    # Ecuaciones de Yule-Walker:
    coef = solve_toeplitz(r[:order], -r[1:order + 1])
    return np.r_[1.0, coef]

for n in range(nrepes):
    print(f'Iteración {n}')
    x = OSC.flatten(order="F")
    coefLPC = lpc(x, ordenLPC)
    print('lpc')
    w, h = freqz([1.0], coefLPC, worN=nfft, fs=fs)
    Amps[n, :] = 20 * np.log10(np.maximum(np.abs(h), 1e-15))

y = np.mean(Amps, axis=0)
ystd = np.std(y, ddof=1)
x = OSC.flatten(order="F")

peaks, _ = find_peaks(y)
peak_freq = w[peaks]
peak_power = Amps[peaks]
ind = peak_freq <= 0.2

MM.update({
    "xLPC": w, "yLPC": y, "aLPC": coefLPC, "xFour": np.array([]), "yFour": np.array([]), 
    "yLPCstd": ystd, "pks": peak_power[ind], "loks": peak_freq[ind], "n_words": int(OSC.shape[1]), 
    "n_samples": int(len(x))})
print('ok')

with open(output_root + 'LPC', "wb") as f:
    pickle.dump(MM, f, protocol=pickle.HIGHEST_PROTOCOL)
print(f"Guardado en: {output_root}")