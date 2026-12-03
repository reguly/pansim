"""Modell és valós adat összevetése: illeszkedés, hullámonkénti kórházi csúcs és halálozás, HCW-kiesés az SZTE-hez.

A görbék napindexű tömbök (0 = 2020-09-23); a hullámok a config.WAVES zárt napindex-tartományai.
"""
import numpy as np
import pandas as pd

from .config import PLATEAU, WAVES, day_to_date


def fit_stats(mod, obs) -> dict:
    """Korreláció, RMSE és a két csúcs ott, ahol mindkét görbe ismert."""
    mod, obs = np.asarray(mod, float), np.asarray(obs, float)
    ok = ~np.isnan(obs) & ~np.isnan(mod)
    m, o = mod[ok], obs[ok]
    return dict(r=float(np.corrcoef(m, o)[0, 1]), rmse=float(np.sqrt(np.mean((m - o) ** 2))),
                peak_obs=float(o.max()), peak_mod=float(m.max()))


def window_peak(series, a, b):
    """Egy napi görbe (0. naptól) csúcsa és dátuma az [a, b] dátumok között: (érték 2 tizedesre, 'ÉÉÉÉ-HH-NN')."""
    s = pd.Series(np.asarray(series), index=day_to_date(np.arange(len(series))))[a:b]
    if s.empty:
        return np.nan, ""
    return round(float(s.max()), 2), str(s.idxmax().date())


def wave_metrics(hosp, deaths, real_hosp, real_deaths, waves=WAVES) -> dict:
    """Hullámonként a modell / valós arányok.

    hosp, real_hosp: kórházban lévők naponta; deaths, real_deaths: kumulált halálozás a 0. naptól.
    Kulcsok hullámonként (w = 'w2', 'w3'): H_csucs_<w> (fő), H_csucs_<w>_arany, H_csucsnap_<w>_elteres (nap, + = később),
    hal_<w>_arany. A halálozás a hullám előtti nap kumulált értékétől számít.
    """
    h, rh = np.asarray(hosp, float), np.asarray(real_hosp, float)
    D, rd = np.asarray(deaths, float), np.asarray(real_deaths, float)
    out = {}
    for w, (a, b) in waves.items():
        p = a - 1 if a > 0 else 0
        out[f"H_csucs_{w}"] = h[a:b + 1].max()
        out[f"H_csucs_{w}_arany"] = h[a:b + 1].max() / np.nanmax(rh[a:b + 1])
        out[f"H_csucsnap_{w}_elteres"] = int(np.argmax(h[a:b + 1]) - np.nanargmax(rh[a:b + 1]))
        out[f"hal_{w}_arany"] = (D[b] - D[p]) / (rd[b] - rd[p])
    return out


def absence_metrics(absence, szte, run_peaks=None, waves=WAVES, plateau=PLATEAU) -> dict:
    """HCW-kiesés (a futások átlaga, %, dátumindexű Series) az SZTE-görbéhez mérve (real.load_szte()).

    kieses_csucs, kieses_csucs_datum: a 2. hullám csúcsa; csucs_keses_nap: a csúcs késése az SZTE csúcsához képest;
    kieses_plato: a szept.-okt. plató átlaga; kieses_rmse_<w>: RMSE az SZTE saját dátumain hullámonként;
    kieses_csucs_q05/_q95: a futásonkénti 2. hullámos csúcsok 5-95%-a (ha run_peaks meg van adva);
    kieses_csucs_arany, kieses_plato_arany: modell / SZTE.
    """
    w2_end = day_to_date(waves["w2"][1])
    a2, s2 = absence.loc[:w2_end], szte.loc[:w2_end]
    out = dict(kieses_csucs=a2.max(), kieses_csucs_datum=a2.idxmax().date(),
               csucs_keses_nap=(a2.idxmax() - s2.idxmax()).days,
               kieses_plato=absence.loc[plateau[0]:plateau[1]].mean())
    if run_peaks is not None:
        out.update(kieses_csucs_q05=run_peaks.quantile(0.05), kieses_csucs_q95=run_peaks.quantile(0.95))
    for w, (lo, hi) in waves.items():
        obs = szte.loc[day_to_date(lo):day_to_date(hi)]
        out[f"kieses_rmse_{w}"] = float(np.sqrt(((absence.reindex(obs.index) - obs) ** 2).mean()))
    out["kieses_csucs_arany"] = out["kieses_csucs"] / s2.max()
    out["kieses_plato_arany"] = out["kieses_plato"] / szte.loc[plateau[0]:plateau[1]].mean()
    return out


def szte_reference(szte, waves=WAVES, plateau=PLATEAU) -> dict:
    """Az SZTE-görbe saját mutatói (a VALÓS sorhoz)."""
    s2 = szte.loc[:day_to_date(waves["w2"][1])]
    return dict(kieses_csucs=s2.max(), kieses_csucs_datum=s2.idxmax().date(),
                kieses_plato=szte.loc[plateau[0]:plateau[1]].mean())


def deviation(ratios) -> float:
    """Átlagos eltérés modell / valós arányokból: exp(átlag |ln arány|) - 1 (0 = mind talál, 0,2 = átlag 20%)."""
    return float(np.exp(np.mean(np.abs(np.log(np.asarray(ratios, float))))) - 1)


def fmt(v, d=2):
    """Szám magyar tizedesvesszővel a Markdown-táblákhoz ('–', ha hiányzik)."""
    return "–" if v is None or pd.isna(v) else f"{v:.{d}f}".replace(".", ",")
