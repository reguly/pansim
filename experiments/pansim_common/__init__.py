"""Közös kód a panSim-elemzésekhez (experiments/*).

  config       állandók és útvonalak: kezdőnap, populáció, hullámhatárok, adatfájlok, JEK
  sim          panSim-kimenetek betöltése (all_runs.tsv), közös oszlopok (kórházban lévők, HCW-kiesés, variánsarány)
  real         valós adatok a populációra skálázva: korona_hun.xlsx, SZTE-kiesés (bizalmas)
  metrics      modell és valós adat összevetése: illeszkedés, hullámonkénti mutatók, kiesés az SZTE-hez
  hcw_metrics  HCW-beavatkozások: futásonkénti mutatók, szignifikancia, HCW és a többi lakos
  plots        közös színek és ábraelemek

Használat egy experiments/<mappa>/ alatti szkriptből:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # az ODE/ alól: parents[2]
    from pansim_common import config as C, metrics, real, sim
"""
