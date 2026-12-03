"""panSim-kimenetek betöltése (scripts/run_20_sims.sh és hcw_interventions/run_scenarios.sh: <forgatókönyv>/all_runs.tsv)
és a belőlük számolt közös oszlopok."""
from pathlib import Path

import pandas as pd

from .config import ARCHIVE, EXPERIMENTS


def load_scenario(results_dir: Path) -> pd.DataFrame:
    """all_runs.tsv -> DataFrame: run, day, <panSim-oszlopok>.

    A panSim naponta egy sort ír (éjfélkor). Néhány oszlop vesszővel elválasztott lista (pl. MUT, INFV), ezek szövegek
    maradnak.
    """
    df = pd.read_csv(Path(results_dir) / "all_runs.tsv", sep="\t", index_col=False)
    df["day"] = df.groupby("run").cumcount()
    return df


def scenario_dirs(*roots, names=None, prefix=None) -> dict:
    """{forgatókönyv: mappa} a megadott results-mappákból (az első találat nyer), szűrhető névre vagy előtagra."""
    out = {}
    for root in roots:
        root = Path(root)
        if not root.exists():
            continue
        for p in sorted(root.iterdir()):
            if ((p / "all_runs.tsv").exists() and p.name not in out and (names is None or p.name in names)
                    and (prefix is None or p.name.startswith(prefix))):
                out[p.name] = p
    return out


def load_all(results_root: Path, names=None) -> pd.DataFrame:
    """Egy results-mappa összes forgatókönyve egy táblában, 'scenario' oszloppal."""
    frames = []
    for name, d in scenario_dirs(results_root, names=names).items():
        df = load_scenario(d)
        df.insert(0, "scenario", name)
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def archived(path: Path) -> Path:
    """Az experiments/ alatti útvonal párja az archívumban (experiments/_archiv/...)."""
    return ARCHIVE / Path(path).resolve().relative_to(EXPERIMENTS)


def hosp(df: pd.DataFrame) -> pd.Series:
    """Kórházban lévő COVID-betegek (I5_h + I6_h; az R_h lábadozók nélkül)."""
    return df["I5_h"] + df["I6_h"]


def focus_absence(df: pd.DataFrame) -> pd.Series:
    """A --hcwFocus dolgozói körének kiesése, % (kórházban + diagnosztizált + kontaktkarantén, fertőzött és nem)."""
    return 100 * (df["FHCWH"] + df["FHCWD"] + df["FHCWQI"] + df["FHCWQN"]) / df["FHCW"]


def variant_share(df: pd.DataFrame, i: int) -> pd.Series:
    """Az i. variáns aránya a fertőzöttek között, % (MUT oszlop; 0 = alfa, 1 = delta, ...; a vad típus nincs benne)."""
    return df["MUT"].astype(str).str.split(",").str[i].astype(float)
