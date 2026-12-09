
from pathlib import Path
import pickle
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import periodogram

# ============================================================
# CONFIGURACIÓN
# ============================================================

DATA_DIR = Path("1-gramas/output")
OUTPUT_DIR = Path("figuras")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BASES = ["COHA", "American", "British", "German", "French", "Spanish", "Italian"]
WORDS = ["mujer", "lugar", "ojo"]
SPECTRAL_WORD = "money"

YEAR_MIN = 1820
YEAR_MAX = 2020
# Ventana de períodos que se muestran en el espectro.
PERIOD_MIN = 5
PERIOD_MAX = 50

# Archivo opcional con datos del PBI.
# Debe contener dos columnas: year,gdp_growth
GDP_FILE = None
# Ejemplo:
# GDP_FILE = Path("datos/gdp_growth.csv")

# ============================================================
# CARGA DE LOS TIMELINES
# ============================================================

def load_timeline(base):
    """Carga TIMELINE_{base}_3.pkl."""
    path = DATA_DIR / f"TIMELINE_{base}_3.pkl"

    if not path.exists():
        print(f"No se encuentra: {path}")
        return None

    with open(path, "rb") as f:
        timeline = pickle.load(f)

    return timeline


def find_word(timeline, word):
    """Busca una palabra sin distinguir mayúsculas."""
    if timeline is None:
        return None

    word = word.casefold()

    for noun, values in timeline.items():
        if noun.casefold() == word:
            orig, y, s, freqrel, trends, oscfilt = values

            return {
                "noun": noun,
                "orig": orig,
                "y": np.asarray(y).ravel(),
                "s": np.asarray(s).ravel(),
                "freqrel": np.asarray(freqrel).ravel(),
                "trends": np.asarray(trends).ravel(),
                "osc": np.asarray(oscfilt).ravel(),
            }

    return None


# Cargar los archivos disponibles.
TIMELINES = {base: load_timeline(base)
    for base in BASES}
american = TIMELINES.get("Spanish")

# ============================================================
# ESPECTRO DE POTENCIA
# ============================================================

def calculate_spectrum(years, signal):
    """
    Calcula el periodograma con frecuencia de muestreo
    de una muestra por año.

    Devuelve período (años) y potencia espectral.
    """
    years = np.asarray(years, dtype=float)
    signal = np.asarray(signal, dtype=float)

    valid = np.isfinite(years) & np.isfinite(signal)
    years = years[valid]
    signal = signal[valid]

    if len(signal) < 8:
        return np.array([]), np.array([])

    # Ordenar cronológicamente.
    order = np.argsort(years)
    years = years[order]
    signal = signal[order]

    # El periodograma supone muestreo uniforme.
    if len(years) < 2 or not np.allclose(np.diff(years), 1):
        print("Advertencia: la serie no tiene años consecutivos.")
        return np.array([]), np.array([])

    # Eliminar la media y evitar que el nivel medio domine.
    signal = signal - np.mean(signal)

    frequencies, power = periodogram(
        signal,
        fs=1.0,          # una muestra por año
        window="hann",
        detrend=False,
        scaling="spectrum",
    )

    # Excluir frecuencia cero: su período sería infinito.
    valid = frequencies > 0
    periods = 1.0 / frequencies[valid]
    power = power[valid]

    # Mostrar los períodos de interés.
    valid = (
        (periods >= PERIOD_MIN)
        & (periods <= PERIOD_MAX)
    )

    periods = periods[valid]
    power = power[valid]

    order = np.argsort(periods)
    return periods[order], power[order]


# ============================================================
# DATOS OPCIONALES DEL PBI
# ============================================================

def load_gdp(path):
    """Lee un CSV con columnas year y gdp_growth."""
    if path is None:
        return None

    import pandas as pd

    df = pd.read_csv(path)
    years = df["year"].to_numpy(dtype=float)
    growth = df["gdp_growth"].to_numpy(dtype=float)

    return years, growth


# ============================================================
# FIGURA
# ============================================================

def make_figure():
    fig = plt.figure(figsize=(12, 8), constrained_layout=True)

    # Distribución similar a la figura de referencia:
    # columna izquierda: series temporales y oscilaciones;
    # columna derecha: espectros.
    gs = fig.add_gridspec(
        3, 2,
        width_ratios=[1.05, 1],
        height_ratios=[2.2, 0.75, 0.75],
    )

    ax_usage = fig.add_subplot(gs[0, 0])
    ax_osc = fig.add_subplot(gs[1, 0], sharex=ax_usage)
    ax_gdp_left = fig.add_subplot(gs[2, 0], sharex=ax_usage)

    ax_spectrum = fig.add_subplot(gs[0:2, 1])
    ax_gdp_spectrum = fig.add_subplot(gs[2, 1])

    # --------------------------------------------------------
    # Panel a: uso relativo de palabras y tendencias
    # --------------------------------------------------------
    

    if american is not None:
        for word in WORDS:
            item = find_word(american, word)

            if item is None:
                print(f"No se encontró '{word}' en American.")
                continue

            years = item["y"]
            freqrel = item["freqrel"]
            trends = item["trends"]
            osc = item["osc"]

            # valid = (
            #     np.isfinite(years)
            #     & np.isfinite(freqrel)
            #     & np.isfinite(trends)
            #     & np.isfinite(osc)
            #     & (years >= YEAR_MIN)
            #     & (years <= YEAR_MAX)
            # )

            # years = years[valid]
            # freqrel = freqrel[valid]
            # trends = trends[valid]
            # osc = osc[valid]

            # Uso observado y tendencia.
            ax_usage.plot(
                years, freqrel,
                linewidth=0.9,
                alpha=0.45,
            )
            ax_usage.plot(
                years, trends,
                linewidth=1.8,
                label=word,
            )

            # Oscilaciones después de sustraer la tendencia.
            ax_osc.plot(
                years, osc,
                linewidth=0.8,
                alpha=0.8,
                label=word,
            )

    ax_usage.set_ylabel("Relative word usage")
    ax_usage.legend(frameon=False, fontsize=8)
    ax_usage.grid(alpha=0.2)
    ax_usage.tick_params(labelbottom=False)
    ax_usage.text(
        -0.15, 1.03, "a",
        transform=ax_usage.transAxes,
        fontsize=14,
        fontweight="bold",
    )

    ax_osc.set_ylabel("Oscillations")
    ax_osc.grid(alpha=0.2)
    ax_osc.tick_params(labelbottom=False)

    # --------------------------------------------------------
    # Panel b: espectros de las oscilaciones por idioma
    # --------------------------------------------------------
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    for i, base in enumerate(BASES):
        timeline = TIMELINES.get(base)
        item = find_word(timeline, SPECTRAL_WORD)

        if item is None:
            continue

        periods, power = calculate_spectrum(
            item["y"], item["osc"]
        )

        if len(periods) == 0:
            continue

        # Desplazamiento vertical para facilitar la comparación
        # visual entre idiomas. No representa potencia absoluta.
        positive = power[power > 0]
        if len(positive) == 0:
            continue

        power = power / np.max(positive)
        offset = (len(BASES) - i - 1) * 1.15

        ax_spectrum.plot(
            periods,
            power + offset,
            color=colors[i % len(colors)],
            linewidth=1.7,
            label=base,
        )

    ax_spectrum.set_xlim(PERIOD_MIN, PERIOD_MAX)
    ax_spectrum.set_xlabel("Period (years)")
    ax_spectrum.set_ylabel("Normalized spectral power\n(offset vertically)")
    ax_spectrum.set_xticks([5, 6, 9, 12, 18, 30, 50])
    ax_spectrum.grid(alpha=0.2)
    ax_spectrum.legend(
        frameon=False,
        fontsize=8,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
    )
    ax_spectrum.text(
        -0.12, 1.03, "b",
        transform=ax_spectrum.transAxes,
        fontsize=14,
        fontweight="bold",
    )

    # --------------------------------------------------------
    # Paneles opcionales del PBI
    # --------------------------------------------------------
    gdp = load_gdp(GDP_FILE)

    if gdp is not None:
        gdp_years, gdp_growth = gdp

        valid = (
            np.isfinite(gdp_years)
            & np.isfinite(gdp_growth)
        )
        gdp_years = gdp_years[valid]
        gdp_growth = gdp_growth[valid]

        ax_gdp_left.plot(
            gdp_years, gdp_growth,
            color="black", linewidth=1,
        )
        ax_gdp_left.set_ylabel("GDP rate")
        ax_gdp_left.grid(alpha=0.2)

        periods, power = calculate_spectrum(
            gdp_years, gdp_growth
        )

        if len(periods):
            ax_gdp_spectrum.plot(
                periods, power,
                color="black", linewidth=1.5,
            )
            ax_gdp_spectrum.set_xlim(
                PERIOD_MIN, PERIOD_MAX
            )
            ax_gdp_spectrum.set_xticks(
                [5, 6, 9, 12, 18, 30, 50]
            )
            ax_gdp_spectrum.set_ylabel("GDP power")
            ax_gdp_spectrum.grid(alpha=0.2)
    else:
        ax_gdp_left.text(
            0.5, 0.5,
            "GDP data not provided",
            transform=ax_gdp_left.transAxes,
            ha="center", va="center",
        )
        ax_gdp_spectrum.text(
            0.5, 0.5,
            "GDP spectrum not available",
            transform=ax_gdp_spectrum.transAxes,
            ha="center", va="center",
        )
        ax_gdp_left.set_ylabel("GDP rate")
        ax_gdp_spectrum.set_ylabel("GDP power")

    ax_gdp_left.set_xlabel("Year")
    ax_gdp_left.set_xlim(YEAR_MIN, YEAR_MAX)
    ax_gdp_left.grid(alpha=0.2)

    ax_gdp_spectrum.set_xlabel("Period (years)")
    ax_gdp_spectrum.set_xlim(PERIOD_MIN, PERIOD_MAX)
    ax_gdp_spectrum.grid(alpha=0.2)

    # Guardar en ambos formatos.
    fig.savefig(
        OUTPUT_DIR / f"timeline_spectrum_{SPECTRAL_WORD}.png",
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        OUTPUT_DIR / f"timeline_spectrum_{SPECTRAL_WORD}.pdf",
        bbox_inches="tight",
    )

    plt.show()


if __name__ == "__main__":
    make_figure()
