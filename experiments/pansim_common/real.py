"""Valós adatok a panSim populációjára skálázva: országos kórházi és halálozási adatok (korona_hun.xlsx) és az SZTE
dolgozói kiesése (bizalmas, experiments/data/)."""
import numpy as np
import pandas as pd

from .config import HUNGARY_POPULATION, KORONA_XLSX, LAST_DAY, N_ALL, START, SZTE_CSV, SZTE_UNTIL

SCALE = N_ALL / HUNGARY_POPULATION


def load_szte(daily=False, until=SZTE_UNTIL) -> pd.Series:
    """Az SZTE kieső dolgozóinak aránya (%), dátum szerint. Az `until` utáni 0-k hiányzó adatok, ezért levágjuk.
    daily=True: napi rácsra interpolálva (a digitalizált pontok között)."""
    s = pd.read_csv(SZTE_CSV, comment="#", parse_dates=["datum"]).set_index("datum")["kieso_szazalek"]
    if until is not None:
        s = s[s.index <= until]
    if daily:
        s = s.reindex(pd.date_range(s.index[0], s.index[-1])).interpolate()
    return s


def load_real(last_day=LAST_DAY) -> pd.DataFrame:
    """Napi valós adatok a 0..last_day panSim-napokra, a populációra skálázva:
    hosp (kórházban lévő COVID-betegek), deaths (kumulált halálozás a 0. naptól), doses (napi első oltások),
    szte (SZTE-kiesés %, napi interpolációval; csak ha a bizalmas fájl megvan)."""
    k = pd.read_excel(KORONA_XLSX, sheet_name="koronahun", header=0)
    k = k.iloc[:, [0, 3, 19, 32]]
    k.columns = ["date", "deaths_cum", "hosp", "vacc1_cum"]
    k["date"] = pd.to_datetime(k["date"], errors="coerce")
    k = k.dropna(subset=["date"]).drop_duplicates("date").set_index("date").apply(pd.to_numeric, errors="coerce")
    idx = pd.date_range(START, periods=last_day + 1)
    k = k.reindex(idx).interpolate(limit_area="inside")
    r = pd.DataFrame(index=pd.RangeIndex(last_day + 1, name="day"))
    r["hosp"] = k["hosp"].values * SCALE
    r["deaths"] = (k["deaths_cum"].values - k["deaths_cum"].iloc[0]) * SCALE
    r["doses"] = np.diff(k["vacc1_cum"].fillna(0).values, prepend=0.0).clip(0) * SCALE
    if SZTE_CSV.exists():
        r["szte"] = load_szte(daily=True).reindex(idx).values
    return r


def registered_cumulative(last_day) -> np.ndarray:
    """A regisztrált esetek kumulált száma a 0. naptól, napra (0..last_day), a populációra skálázva."""
    x = pd.read_excel(KORONA_XLSX, sheet_name="koronahun", header=0)
    reg = x.set_index(x.columns[0])[x.columns[1]].astype(float)
    days = START + pd.to_timedelta(np.arange(last_day + 1), "D")
    before = float(reg.loc[:START - pd.Timedelta(days=1)].dropna().iloc[-1])
    reg = reg.reindex(reg.index.union(days)).ffill().reindex(days)
    return (reg.to_numpy() - before) * SCALE
