#!/usr/bin/env python3
"""Dates in the inputs: usage run_dates.py <panSim>

1. The same inputs with days and with dates (made by tools/days_to_dates.py) give the same output, byte for byte: rules, tests,
   vaccination, boosters, hospital totals and dateFactors, with starts before 29 February, before New Year and in a common year.
2. With a start 21 days earlier and the same files, every measure, dose, test and hospital total falls on the same date.
3. First and last day of a rule, --endDate, the date column.
4. Inputs that do not fit together are refused with a message."""
import datetime
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.abspath(sys.argv[1])
WD = tempfile.mkdtemp(prefix="pansim_dates_")
D = datetime.date.fromisoformat
DAY = datetime.timedelta(days=1)
fails = []


def check(ok, what):
    print(("ok   " if ok else "FAIL ") + what)
    if not ok:
        fails.append(what)


def path(name, content=None):
    p = os.path.join(WD, name)
    if content is not None:
        with open(p, "w") as f:
            f.write(content if isinstance(content, str) else json.dumps(content, indent=1))
    return p


def run(name, *args, people=("-n", "3000", "-N", "600")):
    stats = path(name + ".stats.json")
    r = subprocess.run([BIN, "--seed", "7", "--threads", "1", *people, "--diags", "1", "--outAgentStat", stats, *args], cwd=REPO, capture_output=True, text=True)
    out = "\n".join(x for x in r.stdout.splitlines() if not x.endswith(" seconds"))
    return r.returncode, out, hashlib.sha256(open(stats, "rb").read()).hexdigest() if os.path.exists(stats) else "", r.stderr


def to_dates(day0, src, dst, *extra):
    subprocess.run([sys.executable, os.path.join(REPO, "tools/days_to_dates.py"), "--day0", day0, *extra, path(src), path(dst)], check=True)


def rows(out):
    """Per date: the columns of the day and the messages printed for it (after the line of the day)."""
    days, header, date = {}, None, None
    for line in out.splitlines():
        if line.startswith("Total number of days in quarantine"):
            break  # the summary at the end of the run
        c = line.split("\t")
        if c[0] == "S":
            header = c
        elif header and c[0].isdigit() and len(c) == len(header):
            date = c[-1]
            days[date] = (dict(zip(header, c)), [])
        elif date and not line.startswith("Immunized"):
            days[date][1].append(line)
    return days


def rule(kind, start, days, **members):
    return dict({"type": kind, "name": "%s_%d" % (kind, start), "trigger": {"type": "dateRange", "startDay": start, "durationDays": days}}, **members)


TESTS = dict(random=0.02, home=0.2, work=0.1, school=0.1, hospital=0.1, nursingHome=0.1, revertOnEnd=True)
RULES = {"rules": [
    rule("closeLocations", 0, 9, locationTypes=[5, 6], enforceForWorkers=True),
    rule("curfew", 5, 20, **{"from": "20:00", "until": "05:00"}),
    rule("testingProbabilities", 3, 30, **TESTS),
    rule("schoolAgeLimit", 10, 14, minAgeExcluded=14),
    rule("quarantinePolicy", 2, 40, level=2, revertOnEnd=True),
    rule("masks", 21, 1, multiplier=0.7, locationTypes=[7, 8]),
    rule("holidayMode", 27, 2),
    rule("teleworking", 12, 1000, share=0.3),
    {"type": "seedVariant", "name": "always", "trigger": {"type": "always"}, "fraction": 0.0, "variant": 1},
    {"type": "reduceMovement", "name": "epidemic", "trigger": {"type": "hospitalizedFraction", "on": 0.0001, "onAfterDays": 2, "off": 0.00005, "offAfterDays": 3}, "fraction": 0.2}]}
path("rules.json", RULES)
path("vacc.txt", "# doses\n" + ",".join(str(70 + 35 * i) for i in range(6)) + "\n")
SHARES = "0,0.5,0.8,0.8,0.8,0.8,0.9,0.9,0.9,0.9"
path("boost.txt", "70,140,210\n%s\n35.5,70\n%s\n" % (SHARES, SHARES))
path("totals.txt", "300,310,320\n# a note\n" + ",".join(str(320 - 4 * i) for i in range(30)) + "\n")
stays = json.load(open(os.path.join(REPO, "inputConfigFiles/otherHospitalStays_HU2019.json")))
stays["dateFactors"] = [{"fromDay": 0, "factor": 1.2}, {"fromDay": 15, "factor": 0.4}, {"fromDay": 40, "factor": 1.0}]
stays["referencePopulation"] = 30000
path("stays.json", stays)


def case_equal(day0):
    d = D(day0)
    weekday, number = d.weekday(), (d - d.replace(month=1, day=1)).days
    n = "eq_" + day0
    for src, extra in (("rules.json", ()), ("stays.json", ()), ("totals.txt", ()), ("vacc.txt", ("--first-day", "4")), ("boost.txt", ("--first-day", "20,33"))):
        to_dates(day0, src, n + "_" + src, *extra)
    a = run(n + "_days", "-w", "8", "--startDay", str(weekday), "--startDate", str(number), "--closures", path("rules.json"), "--otherDiseaseRates", path("stays.json"),
            "--totalHospitalizations", path("totals.txt"), "--immunizationStart", "4", "--immunizationsPerWeek", path("vacc.txt"), "--boosterStart", "20,33", "--boostersPerWeek", path("boost.txt"))
    dated = ["--startDate", day0, "--closures", path(n + "_rules.json"), "--otherDiseaseRates", path(n + "_stays.json"), "--totalHospitalizations", path(n + "_totals.txt")]
    b = run(n + "_dates", "-w", "8", *dated, "--immunizationsPerWeek", path(n + "_vacc.txt"), "--boostersPerWeek", path(n + "_boost.txt"))
    # files with weeks but without dates, the starts given as dates; the end as a date
    c = run(n + "_starts", "--endDate", str(d + 55 * DAY), *dated, "--immunizationStart", str(d + 4 * DAY), "--immunizationsPerWeek", path("vacc.txt"),
            "--boosterStart", "%s,%s" % (d + 20 * DAY, d + 33 * DAY), "--boostersPerWeek", path("boost.txt"))
    return day0, a, b, c


def moved(start, extra=()):
    healthy = json.load(open(os.path.join(REPO, "inputConfigFiles/configRandom.json")))
    for group in healthy["stateDistribution"]:
        group["diagnosedChance"] = 0.0
        for s in group["distribution"]:
            s["chance"] = 1.0 if s["value"] == "S" else 0.0
    path("healthy.json", healthy)
    return run("moved_" + start, "--startDate", start, "--endDate", "2021-02-10", "--dateColumn", "1", "-k", "0", "-c", path("healthy.json"), "--closures", path("m_rules.json"),
               "--otherDiseaseRates", path("m_stays.json"), "--totalHospitalizations", path("m_totals.txt"), "--immunizationsPerWeek", path("m_vacc.txt"), "--boostersPerWeek", path("m_boost.txt"))


def main():
    pool = ThreadPoolExecutor(int(os.environ.get("JOBS", "6")))
    equal = pool.map(case_equal, ["2020-01-27", "2020-12-01", "2021-02-10", "2020-09-01"])
    # day 0 of the files is 14 December: their first days are after both starts
    for src, extra in (("rules.json", ()), ("stays.json", ()), ("totals.txt", ()), ("vacc.txt", ("--first-day", "4")), ("boost.txt", ("--first-day", "20,33"))):
        to_dates("2020-12-14", src, "m_" + src, *extra)
    late, early = pool.submit(moved, "2020-12-12"), pool.submit(moved, "2020-11-21")

    for day0, a, b, c in equal:
        check(a[0] == 0 and len(rows_plain(a[1])) == 56, "%s: 56 days are run" % day0)
        check("Curfew enabled" in a[1] and "Changing testing rates" in a[1] and a[2] != "", "%s: the measures act" % day0)
        check(a[:3] == b[:3], "%s: days and dates give the same output%s" % (day0, "" if b[0] == 0 else ": " + b[3][-200:]))
        check(a[:3] == c[:3], "%s: also with --immunizationStart, --boosterStart and --endDate as dates%s" % (day0, "" if c[0] == 0 else ": " + c[3][-200:]))

    late, early = late.result(), early.result()
    check(late[0] == 0 and early[0] == 0, "moved start: both run " + (late[3] + early[3])[-300:] * (late[0] + early[0] != 0))
    L, E = rows(late[1]), rows(early[1])
    common = sorted(L)
    check(len(L) == 61 and len(E) == 82 and all(d in E for d in common), "moved start: 61 and 82 days, the last one 10 February")
    same = [d for d in common[1:] if L[d][1] != E[d][1]]
    check(not same, "moved start: rules and tests switch on the same dates %s" % same[:3])
    switched = {d for d in common for m in L[d][1] if "Rule closeLocations_0" in m}
    check(switched == {"2020-12-14", "2020-12-23"}, "a rule from 14 to 22 December is on from the 14th and off from the 23rd: %s" % sorted(switched))
    vacc = {d: 70 // 7 + 5 * (i // 7) for i, d in enumerate(str(D("2020-12-18") + k * DAY) for k in range(42))}
    for name, X in (("late", L), ("early", E)):
        got = [d for d in common if d < "2021-01-03" and (int(X[d][0]["VAC"]) > 0) != (d >= "2020-12-18")]
        check(not got, "%s start: doses from 18 December on %s" % (name, got[:3]))
        planned = [(d, int(X[d][0]["VAC"])) for d in sorted(vacc) if d < "2021-01-03"]
        check(abs(sum(v for _, v in planned) - sum(vacc[d] for d, _ in planned)) < 5 * sum(vacc[d] for d, _ in planned) ** 0.5, "%s start: number of doses as planned" % name)
        boosters = [d for d in common if int(X[d][0]["BSTR"]) > 0]
        check(not boosters or boosters[0] >= "2021-01-03", "%s start: no booster before 3 January" % name)
        tests = [d for d in common if (int(X[d][0]["T"]) > 20) != (0 <= (D(d) - D("2020-12-18")).days < 30)]
        check(len(tests) == 0, "%s start: many tests only from 18 December to 16 January %s" % (name, tests[:3]))
        target = {str(D("2020-12-14") + k * DAY): v / 10 for k, v in enumerate([300, 310, 320] + [320 - 4 * i for i in range(30)])}
        off = [d for d in target if abs(int(X[d][0]["H"]) - target[d]) > 5 * target[d] ** 0.5 + 3]
        check(not off, "%s start: patients as the hospital totals %s" % (name, off[:3]))

    # a rule that began before the run: in force from the first day, for the rest of its time; an old one never
    past = path("past.json", {"rules": [{"type": "closeLocations", "name": n, "trigger": dict({"type": "dateRange", "from": f}, **({"to": t} if t else {})), "locationTypes": [5], "enforceForWorkers": False}
                                        for n, f, t in (("over", "2020-01-01", "2020-02-27"), ("running", "2019-12-30", "2020-02-29"), ("open", "2020-01-01", None), ("one", "2020-03-01", "2020-03-01"))]})
    code, out, _, err = run("past", "--startDate", "2020-02-28", "--endDate", "2020-03-04", "--dateColumn", "1", "--closures", past)
    p = {d: v[1] for d, v in rows(out).items()}
    check(list(p) == ["2020-02-28", "2020-02-29", "2020-03-01", "2020-03-02", "2020-03-03", "2020-03-04"], "29 February is in the date column %s" % err[-200:] * (code != 0))
    check(p.get("2020-02-28") == ["Rule running enabled", "Rule open enabled"] and p.get("2020-02-29") == [] and p.get("2020-03-01") == ["Rule running disabled", "Rule one enabled"]
          and p.get("2020-03-02") == ["Rule one disabled"] and p.get("2020-03-04") == [], "rules begun before the start, last day included")

    # refused, with a message
    small = ("-n", "10", "-N", "5")
    mixed = path("mixed.json", {"rules": [RULES["rules"][0], dict(RULES["rules"][1], trigger={"type": "dateRange", "from": "2020-09-01"})]})
    both = path("both.json", {"rules": [dict(RULES["rules"][0], trigger={"type": "dateRange", "from": "2020-09-01", "durationDays": 3})]})
    back = path("back.json", {"rules": [dict(RULES["rules"][0], trigger={"type": "dateRange", "from": "2020-09-02", "to": "2020-09-01"})]})
    noday = path("noday.json", {"rules": [dict(RULES["rules"][0], trigger={"type": "dateRange", "from": "2021-02-29"})]})
    start = ("-w", "1", "--startDate", "2020-12-20")
    bad_stays = dict(stays, dateFactors=[{"from": "2020-12-01", "factor": 1}, {"fromDay": 5, "factor": 1}])
    for what, message, args in (
            ("weekday that does not fit", "is a Sunday", (*start, "--startDay", "1")),
            ("no such day", "YYYY-MM-DD", ("--startDate", "2021-02-29")),
            ("dates in rules, start a number", "closure rules file", ("--startDate", "244", "--closures", path("m_rules.json"))),
            ("days and dates in one rule file", "write all rules of a file in the same way", (*start, "--closures", mixed)),
            ("days and dates in one trigger", "not both", (*start, "--closures", both)),
            ("end of a rule before its beginning", "'to' is before 'from'", (*start, "--closures", back)),
            ("29 February in a common year", "2021-02-29", (*start, "--closures", noday)),
            ("doses before the start", "doses in the week from 2020-12-18", (*start, "--immunizationsPerWeek", path("m_vacc.txt"))),
            ("start of vaccination before the run", "before the run starts", (*start, "--immunizationStart", "2020-12-01")),
            ("start of boosters before the run", "before the run starts", (*start, "--boosterStart", "2020-12-01,2021-01-01")),
            ("--immunizationStart and dates that differ", "leave it out", ("--startDate", "2020-12-01", "--immunizationStart", "2020-12-19", "--immunizationsPerWeek", path("m_vacc.txt"))),
            ("dates of doses, start a number", "--immunizationsPerWeek", ("--startDate", "244", "--immunizationsPerWeek", path("m_vacc.txt"))),
            ("dates of boosters, start a number", "--boostersPerWeek", ("--startDate", "244", "--boostersPerWeek", path("m_boost.txt"))),
            ("a week left out", "7 days after", (*start, "--immunizationsPerWeek", path("gap.txt", "2021-01-04:7,2021-01-18:7\n"))),
            ("hospital totals, start a number", "--totalHospitalizations", ("--startDate", "244", "--totalHospitalizations", path("m_totals.txt"))),
            ("hospital totals, a day left out", "1 day after", (*start, "--totalHospitalizations", path("gapd.txt", "2020-12-20:5,2020-12-22:5\n"))),
            ("hospital totals, days and dates", "either a date", (*start, "--totalHospitalizations", path("mixd.txt", "5,5\n2020-12-22:5\n"))),
            ("dateFactors, start a number", "dateFactors", ("--startDate", "244", "--otherDiseaseRates", path("m_stays.json"))),
            ("dateFactors, days and dates", "dateFactors", (*start, "--otherDiseaseRates", path("bad_stays.json", bad_stays))),
            ("--endDate, start a number", "--endDate", ("--startDate", "244", "--endDate", "2020-12-31")),
            ("--endDate and --weeks that differ", "different lengths", (*start, "--endDate", "2020-12-31")),
            ("date column, start a number", "--dateColumn", ("--startDate", "244", "--dateColumn", "1")),
            ("new season without its values", "needs --seasonPeak", (*start, "--seasonality", "date")),
            ("new season, start a number", "--seasonality date", ("--startDate", "244", "--seasonality", "date", "--seasonPeak", "02-01", "--seasonStrength", "0.3", "--seasonLowest", "0.5"))):
        quiet = [x for k, v in (("--closures", "inputConfigFiles/noRules.json"), ("--immunizationsPerWeek", "0"), ("--boostersPerWeek", "0"), ("--totalHospitalizations", "")) if k not in args
                 and not (k == "--immunizationsPerWeek" and "--immunizationStart" in args) and not (k == "--boostersPerWeek" and "--boosterStart" in args) for x in (k, v)]
        code, out, _, err = run("bad", *args, *quiet, people=small)
        check(code != 0 and message in err and not re.search(r"^\d+\t", out, re.M), "refused: %s%s" % (what, "" if code != 0 and message in err else " -> %d %s" % (code, err[-200:])))
    print("%d failed; files in %s" % (len(fails), WD))
    return bool(fails)


def rows_plain(out):
    return [x for x in out.splitlines() if re.match(r"\d+\t", x)]


if __name__ == "__main__":
    sys.exit(main())
