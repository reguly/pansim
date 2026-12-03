"""Közös állandók és útvonalak a panSim-elemzésekhez (experiments/*).

Minden elemző szkript innen veszi a kezdőnapot, a populációt, a hullámhatárokat és az adatfájlok helyét, hogy ezek
ne térjenek el szkriptenként.
"""
from pathlib import Path

import pandas as pd

EXPERIMENTS = Path(__file__).resolve().parents[1]
REPO = EXPERIMENTS.parent
DATA = EXPERIMENTS / "data"                  # gitignored: bizalmas SZTE-adat (NDA)
ARCHIVE = EXPERIMENTS / "_archiv"            # gitignored: elavult futások és kimenetek, csak helyben

KORONA_XLSX = REPO / "korona_hun.xlsx"       # országos adatok (koronavirus.gov.hu)
SZTE_CSV = DATA / "hungarian_data/szte_kieso_digitalizalt.csv"

# --- panSim-futás ---
START = pd.Timestamp("2020-09-23")           # a panSim 0. napja (--startDate 267)
LAST_DAY = 363                               # 52 hét utolsó napja
FIT_END_DAY = 280                            # 2021-06-30, a 3. hullám vége (illesztési végpont)

# inputRealExample/agents1.json + locations0.json (hcw_interventions/compute_population_constants.py):
# 184 745 ágens, ebből 5999 turista (--disableTourists alapból 1), marad 178 746.
N_ALL = 178_746
N_HCW = 10_136                               # 12-es (kórház) és 14-es (rendelő) munkahely
N_CIV = N_ALL - N_HCW
HUNGARY_POPULATION = 9_700_000               # a valós adatok skálázása: N_ALL / HUNGARY_POPULATION

# --- időszakok ---
WAVES = {"w2": (0, 130), "w3": (131, FIT_END_DAY)}   # napindex, zárt: 2020-09-23..2021-01-31, 2021-02-01..06-30
PLATEAU = ("2020-09-29", "2020-10-27")              # az SZTE-kiesés szept.-okt. platója
SZTE_UNTIL = pd.Timestamp("2021-06-10")             # utána a digitalizált görbe 0 nov. közepéig: hiányzó adat

# --- SZTE COVID-centrum ---
JEK = "28565_1491,178777_1503,221632_1504,221633_1505"   # a JEK négy telephelye (szte_covid_center/hospitals.csv)


def day_to_date(days):
    """panSim-napindex(ek) -> dátum(ok)."""
    return START + pd.to_timedelta(days, "D")


def wave_dates(w):
    """Egy hullám első és utolsó napja dátumként."""
    a, b = WAVES[w]
    return day_to_date(a), day_to_date(b)
