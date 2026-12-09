import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from scipy.linalg import solve_toeplitz

def leer_totales(ruta_archivo, desde, hasta):
    file = np.loadtxt(ruta_archivo, delimiter='\t', unpack=True, dtype=str)[1:-1]
    years = []
    words = []
    pages = []
    books = []

    for line in file:
        y, w, p, b = line.split(',')
        if float(y) >= desde and float(y) <= hasta:
            years.append(float(y))
            words.append(float(w))
            pages.append(float(p))
            books.append(float(b))
    
    # data_totales = {'year' : years, 'words' : words, 'pages' : pages, 'books' : books}
    return years, words, pages, books

def check_noun_content(noun, base):
    if not bool(noun.strip()): # Verifico si está vacío
        return True
    if len(noun) < 2: # que tenga al menos 2 letras
        return True
    if not noun[:1].isalpha():
        return True

    # No cuento el sust si hay nums o caracteres especificos
    if base in ['American', 'British', 'Fiction', 'English', 'OneMillion']:
        if any(char.isdigit() or ord(char) in [39, 46, 230, 233] for char in noun):
            return True
    if base == 'Italian':
        if any(ord(char) in [39, 42, 45, 46] for char in noun):
            return True
    if base in ['Spanish', 'German']:
        if any(ord(char) in [42, 46] for char in noun):
            return True
    if base == 'French':
        if any(char.isdigit() or ord(char) in [46, 339] for char in noun):
            return True

    return False

def lpc(x, order):
        """
        Estimación LPC mediante autocorrelación y ecuaciones
        de Yule-Walker, equivalente en método a MATLAB lpc.

        Devuelve a = [1, a1, ..., a_order].
        """
        x = np.asarray(x, dtype=float)
        x = x - np.mean(x)

        # Autocorrelación sesgada (normalizada por N)
        N = len(x)

        # Tamaño adecuado para evitar autocorrelación circular
        nfft_corr = next_fast_len(2*N - 1)

        # Autocorrelación mediante FFT
        X = rfft(x, n=nfft_corr, workers=1)
        r = irfft(X * np.conj(X), n=nfft_corr, workers=1)

        # Ecuaciones de Yule-Walker:
        coef = solve_toeplitz(r[:order], -r[1:order + 1])
        return np.r_[1.0, coef]


def save_noun_data(parts, year_range, cota, save_books=False):
    save = False
    first_year, last_year = year_range
    years = []
    samples = []
    books = []

    for d in parts[1:]:  # Guardo y colapso repetidos
        y, s, b = d.split(',') # years, samples, books
        y = int(y)
        if first_year <= y <= last_year:
            years.append(y)
            samples.append(int(s))
            if save_books:
                books.append(int(b))

    if (sum(samples) >= cota or len(years) >= 0.95 * (last_year - first_year + 1)):
        save = True

    if save_books:
        out = list(zip(years, samples, books))
    else:
        out = list(zip(years, samples))

    return save, out