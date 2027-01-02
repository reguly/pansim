#!/usr/bin/env python3
"""Behavioural tests of the typed interventions (docs/INTERVENTIONS.md), on a fixture population with known
attributes (make_population.py).

    python3 run_behaviour.py PANSIM_BINARY [--gpu] [--only REGEX] [--jobs N] [--keep DIR]

Every test runs PanSim with one rule file and compares the agents' positions, step by step
(--dumpLocationAgentList), with a run without rules from the same seed. Rules are active on days 3-9 of a
two-week run (steps 432-1439; 144 ten-minute steps per day), unless a test says otherwise. Vaccination is off
(--immunizationStart 100000), so no agent is immune.

Each test prints its measurements, then PASS or FAIL per assertion. Exit status 1 if any assertion fails.

--gpu: for a binary whose runs are not reproducible (a GPU build with GPU_ATOMICS=ON): the checks that a run
equals the run without rules before the rule starts are skipped; all other assertions must hold anyway. GPU builds
with GPU_ATOMICS=OFF are reproducible and need no flag.
"""
import argparse
import concurrent.futures
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
STEPS_PER_DAY = 144
ACTIVE = (3, 10)  # days [3, 10)
SEED = 11
HOME, PUBLIC, SCHOOL, WORK, HOSPITAL, DOCTOR, CLASSROOM = 2, 1, 3, 4, 12, 14, 33
COVID_WARD = 38
GPU = False


def date_range(start=ACTIVE[0], end=ACTIVE[1]):
    return {"type": "dateRange", "startDay": start, "durationDays": end - start}


class Population:
    def __init__(self, directory):
        meta = json.load(open(os.path.join(directory, "meta.json")))
        self.dir = directory
        self.n = len(meta["agents"])
        self.age = np.array([a["age"] for a in meta["agents"]])
        self.type = np.array([a["type"] for a in meta["agents"]])
        self.precond = np.array([a["precond"] for a in meta["agents"]])
        self.home = np.array([a["home"] for a in meta["agents"]])
        nloc = len(meta["locations"])
        # one extra location at the end: the cemetery
        self.loc_type = np.array([l["type"] for l in meta["locations"]] + [-1])
        self.loc_essential = np.array([l["essential"] for l in meta["locations"]] + [0])
        self.cemetery = nloc
        # each agent's workplace (location of type 4 in its list), -1 if none
        people = json.load(open(os.path.join(directory, "agents.json")))["people"]
        self.loc_ids = [p["ID"] for p in json.load(open(os.path.join(directory, "locations.json")))["places"]]
        ids = {lid: i for i, lid in enumerate(self.loc_ids)}
        self.work = np.array([next((ids[l["locID"]] for l in p["locations"] if l["typeID"] == WORK), -1) for p in people])


def regions_file(pop, wd):
    """Even-numbered locations in region A, odd-numbered in B; every location also in AB."""
    path = os.path.join(wd, "regions.csv")
    with open(path, "w") as f:
        f.write("locationID,regions\n")
        for i, lid in enumerate(pop.loc_ids):
            f.write("%s,%s;AB\n" % (lid, "A" if i % 2 == 0 else "B"))
    return path


def in_region_a(location_index):
    return location_index % 2 == 0


class Run:
    def __init__(self, pos, stdout, stats_file):
        self.pos = pos  # [step, agent] -> location index
        self.stdout = stdout
        self.stats_file = stats_file

    def recovered_timestamp(self):
        """Per agent: time step of the last recovery (2**32-1 if never), from --outAgentStat."""
        stats = json.load(open(self.stats_file))["Statistics"]
        out = np.full(len(stats), 2**32 - 1, dtype=np.int64)
        for a in stats:
            out[a["ID"]] = a["recoveredTimestamp"]
        return out

    def column(self, name):
        """A column of the daily statistics table, one number per day."""
        out, header = [], None
        for line in self.stdout.splitlines():
            cols = line.split("\t")
            if cols[0] == "S":
                header = cols
            elif header and len(cols) == len(header) and cols[0].isdigit():
                out.append(int(cols[header.index(name)]))
        return out

    def agent_stat(self, name):
        """Per agent: a member of --outAgentStat."""
        stats = json.load(open(self.stats_file))["Statistics"]
        out = np.zeros(len(stats), dtype=np.int64)
        for a in stats:
            out[a["ID"]] = a[name]
        return out

    def infections(self):
        header, last = None, None
        for line in self.stdout.splitlines():
            cols = line.split("\t")
            if cols[0] == "S":
                header = cols
            elif header and len(cols) == len(header) and cols[0].isdigit():
                last = dict(zip(header, cols))
        return int(last["INF"])


def run_pansim(binary, pop, name, rules, workdir, weeks=2, seed=SEED, extra=(), positions=True):
    d = os.path.join(workdir, name)
    os.makedirs(d, exist_ok=True)
    rules_file = os.path.join(d, "rules.json")
    with open(rules_file, "w") as f:
        json.dump({"rules": rules}, f, indent=1)
    dump = os.path.join(d, "dump")
    os.makedirs(dump, exist_ok=True)
    cmd = [binary, "--seed", str(seed), "--threads", "1", "-w", str(weeks), "-a", os.path.join(pop.dir, "agents.json"),
           "-l", os.path.join(pop.dir, "locations.json"), "--closures", rules_file, "--immunizationStart", "100000",
           "--totalHospitalizations", "/dev/null",
           "--diags", "1", "--outAgentStat", os.path.join(d, "agentstats.json")] + (["--dumpLocationAgentList", dump] if positions else []) + list(extra)
    res = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError("%s: panSim failed (%d): %s" % (name, res.returncode, res.stderr[-2000:]))
    files = [f for f in os.listdir(dump) if f.startswith("locationList")]
    steps = sorted(int(re.sub(r"\D", "", f)) for f in files)
    pos = np.empty((len(steps), pop.n), dtype=np.int32)
    for s in steps:
        lines = open(os.path.join(dump, "locationList%d.txt" % s)).read().split("\n")
        nl = int(lines[0])
        off = np.array(lines[1].split(), dtype=np.int64)
        agents = np.array(lines[2].split(), dtype=np.int64)
        pos[s, agents] = np.repeat(np.arange(nl), np.diff(off))
    shutil.rmtree(dump)
    with open(os.path.join(d, "stdout.txt"), "w") as f:
        f.write(res.stdout)
    return Run(pos, res.stdout, os.path.join(d, "agentstats.json"))


def active_steps(day_from=ACTIVE[0], day_to=ACTIVE[1], minute_from=0, minute_to=24 * 60):
    """Steps of days [day_from, day_to) whose time of day lies in [minute_from, minute_to)."""
    out = []
    for d in range(day_from, day_to):
        for s in range(minute_from // 10, minute_to // 10):
            out.append(d * STEPS_PER_DAY + s)
    return np.array(out)


def unit_hash(a, b, c):
    """Python copy of npi::unitHash (include/policies/npiMovement.h)."""
    m = 0xFFFFFFFF
    h = (a * 0x9E3779B1) & m
    h ^= (b + 0x85EBCA77 + ((h << 6) & m) + (h >> 2)) & m
    h ^= (c + 0xC2B2AE3D + ((h << 6) & m) + (h >> 2)) & m
    h ^= h >> 16
    h = (h * 0x7FEB352D) & m
    h ^= h >> 15
    h = (h * 0x846CA68B) & m
    h ^= h >> 16
    return (h >> 8) / 16777216.0


class Report:
    def __init__(self, name):
        self.name, self.lines, self.failed = name, [], 0

    def info(self, text):
        self.lines.append("    " + text)

    def check(self, ok, text):
        self.lines.append("  %s %s" % ("PASS" if ok else "FAIL", text))
        self.failed += 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
# Tests: each returns a Report. 'base' is the run without rules (same seed).


def same_before_activation(r, run, base):
    if GPU:
        return
    first = ACTIVE[0] * STEPS_PER_DAY
    r.check(np.array_equal(run.pos[:first], base.pos[:first]), "positions identical to the run without rules before day %d" % ACTIVE[0])


def t_curfew_midnight(binary, pop, wd, base):
    r = Report("curfew 00:00-05:00 (typed): home from midnight to 05:00, normal day afterwards")
    run = run_pansim(binary, pop, "curfew_midnight", [{"type": "curfew", "trigger": date_range(), "from": "00:00", "until": "05:00",
                                                       "exemptAgentTypes": []}], wd)
    same_before_activation(r, run, base)
    night = active_steps(minute_from=0, minute_to=5 * 60)
    lt = pop.loc_type[run.pos[night]]
    away = (lt != HOME) & (lt != HOSPITAL) & (run.pos[night] != pop.cemetery)
    r.info("agent-steps away from home (not in hospital) 00:00-05:00 on days 3-9: %d of %d" % (away.sum(), away.size))
    r.check(away.sum() == 0, "nobody away from home 00:00-05:00 while active")
    morning = active_steps(minute_from=10 * 60, minute_to=10 * 60 + 10)
    home_run = (pop.loc_type[run.pos[morning]] == HOME).mean()
    home_base = (pop.loc_type[base.pos[morning]] == HOME).mean()
    r.info("share at home at 10:00 on days 3-9: %.3f (no rules: %.3f)" % (home_run, home_base))
    r.check(abs(home_run - home_base) < 0.05, "daytime not confined: share at home at 10:00 within 0.05 of the run without rules")
    return r


def t_curfew_exempt(binary, pop, wd, base):
    r = Report("curfew 20:00-05:00 (typed): exempt agent types")
    late = active_steps(minute_from=21 * 60, minute_to=24 * 60)
    shift = pop.type == 7
    for label, exempt in (("default exemptAgentTypes [7]", None), ("exemptAgentTypes [5, 7]", [5, 7]), ("exemptAgentTypes []", [])):
        rule = {"type": "curfew", "trigger": date_range(), "from": "20:00", "until": "05:00"}
        if exempt is not None:
            rule["exemptAgentTypes"] = exempt
        tag = "default" if exempt is None else ("none" if exempt == [] else "nonworker")
        run = run_pansim(binary, pop, "curfew_exempt_%s" % tag, [rule], wd)
        lt = pop.loc_type[run.pos[late]]
        away = (lt != HOME) & (lt != HOSPITAL) & (run.pos[late] != pop.cemetery)
        at_work_shift = (away & (lt == WORK) & shift[None, :]).sum()
        away_other = (away & ~((lt == WORK) & shift[None, :])).sum()
        r.info("%s: agent-steps 21:00-24:00 away from home: afternoon-shift workers at work %d, anyone else %d" % (label, at_work_shift, away_other))
        r.check(away_other == 0, "%s: no other agent away from home 21:00-24:00" % label)
        if exempt != []:
            r.check(at_work_shift > 0, "%s: afternoon-shift workers stay at work during the curfew" % label)
        else:
            r.check(at_work_shift == 0, "%s: afternoon-shift workers are home too" % label)
    # A window shorter than one 10-minute step must fail at initialization instead of wrapping to 24h.
    short_rules = os.path.join(wd, "curfew_short.json")
    with open(short_rules, "w") as f:
        json.dump({"rules": [{"type": "curfew", "trigger": date_range(), "from": "20:00", "until": "20:05"}]}, f)
    res = subprocess.run([binary, "--seed", str(SEED), "--threads", "1", "-w", "1", "-a", os.path.join(pop.dir, "agents.json"),
                          "-l", os.path.join(pop.dir, "locations.json"), "--closures", short_rules],
                         cwd=REPO, capture_output=True, text=True)
    r.check(res.returncode != 0 and "same" in res.stderr, "curfew 20:00-20:05 (same 10-min step) is rejected at setup")
    return r


def t_close_work(binary, pop, wd, base):
    r = Report("closeLocations [4] and non-type-4 workplaces [7]: enforceForWorkers keeps workers of closed venues home")
    steps = active_steps()
    for enforce in (True, False):
        run = run_pansim(binary, pop, "close_work_%s" % enforce,
                         [{"type": "closeLocations", "trigger": date_range(), "locationTypes": [WORK], "enforceForWorkers": enforce}], wd)
        loc = run.pos[steps]
        at_work = pop.loc_type[loc] == WORK
        nonessential = (at_work & (pop.loc_essential[loc] == 0)).sum()
        essential = (at_work & (pop.loc_essential[loc] == 1)).sum()
        r.info("enforceForWorkers %s: agent-steps at non-essential workplaces %d, at essential workplaces %d" % (enforce, nonessential, essential))
        if enforce:
            same_before_activation(r, run, base)
            r.check(nonessential == 0, "enforceForWorkers true: nobody at a non-essential workplace while active")
            r.check(essential > 0, "enforceForWorkers true: essential workplaces still work")
        else:
            r.check(nonessential > 0, "enforceForWorkers false (legacy behaviour): workers still go to closed workplaces")
    # Workers whose work slot points to a non-essential shop (locType 7, as in inputRealExample)
    shop_dir = os.path.join(wd, "population_shop_workers")
    shutil.copytree(pop.dir, shop_dir, dirs_exist_ok=True)
    locs_j = json.load(open(os.path.join(shop_dir, "locations.json")))
    agents_j = json.load(open(os.path.join(shop_dir, "agents.json")))
    shop_ids = [p["ID"] for p in locs_j["places"] if p["type"] == 7 and p.get("essential", 0) == 0]
    shop_workers = []
    for idx, a in enumerate(agents_j["people"]):
        for loc_entry in a["locations"]:
            if loc_entry["typeID"] == WORK and len(shop_workers) < 100:
                loc_entry["locID"] = shop_ids[len(shop_workers) % len(shop_ids)]
                shop_workers.append(idx)
                break
    json.dump(agents_j, open(os.path.join(shop_dir, "agents.json"), "w"))
    spop = Population(shop_dir)
    sw = np.array(shop_workers)
    workday = active_steps(5, 7, minute_from=10 * 60, minute_to=14 * 60)
    for enforce in (True, False):
        run = run_pansim(binary, spop, "close_shop_workers_%s" % enforce,
                         [{"type": "closeLocations", "trigger": date_range(), "locationTypes": [7], "enforceForWorkers": enforce}], wd)
        sloc = run.pos[workday][:, sw]
        at_shop = ((spop.loc_type[sloc] == 7) & (spop.loc_essential[sloc] == 0)).sum()
        r.info("closeLocations [7] enforceForWorkers %s: shop-worker agent-steps at closed non-essential shops %d" % (enforce, at_shop))
        if enforce:
            r.check(at_shop == 0, "enforceForWorkers true on [7]: shop workers stay home")
        else:
            r.check(at_shop > 0, "enforceForWorkers false on [7]: shop workers still go")
    return r


def changed_population(pop, wd, name, change=None):
    """A copy of the fixture population with nobody ill, after change(people, places), which edits the two JSON lists.
    Agents keep their indices; adding places changes those of locations, so use the returned Population."""
    d = os.path.join(wd, "population_" + name)
    os.makedirs(d, exist_ok=True)
    people = json.load(open(os.path.join(pop.dir, "agents.json")))["people"]
    places = json.load(open(os.path.join(pop.dir, "locations.json")))["places"]
    for p in people:
        p["state"] = "S"
    if change:
        change(people, places)
    index = {p["ID"]: i for i, p in enumerate(places)}
    meta = {"agents": [{"age": p["age"], "type": p["typeID"], "precond": int(p["preCond"]), "home": index[place_of(p, HOME)]} for p in people],
            "locations": [{"type": p["type"], "essential": p["essential"]} for p in places]}
    for file, content in (("agents", {"people": people}), ("locations", {"places": places}), ("meta", meta)):
        with open(os.path.join(d, file + ".json"), "w") as f:
            json.dump(content, f)
    return Population(d)


def place_of(person, role):
    return next((l["locID"] for l in person["locations"] if l["typeID"] == role), None)


def move(person, role, place_id):
    next(l for l in person["locations"] if l["typeID"] == role)["locID"] = place_id


def classes_by_school(places):
    out = {p["ID"]: [] for p in places if p["type"] == SCHOOL}
    for p in places:
        if p["type"] == CLASSROOM:
            out[p["ID"].split("_", 1)[1]].append(p["ID"])
    return out


def schedule_population(wd, name, schedule):
    """The fixture with one change in the agent types: healthy stay-at-home agents (type 8) have this schedule."""
    d = os.path.join(wd, name)
    if not os.path.exists(os.path.join(d, "meta.json")):
        types = json.load(open(os.path.join(REPO, "inputConfigFiles", "agentTypes.json")))
        for t in types["types"]:
            if t["ID"] == 8:
                for sch in t["schedulesUnique"]:
                    if sch["WB"] == "W":
                        sch["schedule"] = schedule
        os.makedirs(d, exist_ok=True)
        json.dump(types, open(os.path.join(d, "agentTypes.json"), "w"), indent=1)
        subprocess.run([sys.executable, os.path.join(HERE, "make_population.py"), d, "--agent-types",
                        os.path.join(d, "agentTypes.json")], check=True, capture_output=True)
    return Population(d), ["-A", os.path.join(d, "agentTypes.json")]


def gap_population(wd):
    """Stay-at-home agents shop 8:00-8:10 for 30 minutes and have their next activity window at 9:10-9:20. Leaving the
    shop at 8:30-8:40 they have 30-50 minutes with nothing to do, which PanSim spends at the agent's public space
    (type 1). With the stock agent types nobody waits there: the activity windows follow each other without gaps."""
    return schedule_population(wd, "population_gap", [
        {"type": 7, "chance": 1.0, "start": 8, "end": 8.1, "duration": 0.3},
        {"type": 8, "chance": 1.0, "start": 9.1, "end": 9.2, "duration": 1},
        {"type": HOME, "chance": 1.0, "start": 10.2, "end": 24, "duration": 14},
    ])


def early_population(wd):
    """Stay-at-home agents have a schedule that covers the whole day from midnight, as in the Hungarian agent types:
    at home until 6:00, half of them shop between 6:00 and 9:00, all go out between 19:00 and 20:00 for four hours.
    A schedule that is chosen anew at the end of a curfew loses the first trips of the day; the stock agent types,
    whose first window opens at 7:00 or later, cannot show it."""
    return schedule_population(wd, "population_early", [
        {"type": HOME, "chance": 1.0, "start": 0, "end": 6, "duration": 6},
        {"type": 7, "chance": 0.5, "start": 6, "end": 9, "duration": 1},
        {"type": HOME, "chance": 0.5, "start": 6, "end": 9, "duration": 1},
        {"type": HOME, "chance": 1.0, "start": 9, "end": 19, "duration": 10},
        {"type": 8, "chance": 1.0, "start": 19, "end": 20, "duration": 4},
        {"type": HOME, "chance": 1.0, "start": 20, "end": 24, "duration": 4},
    ])


def t_close_public(binary, pop, wd, base):
    r = Report("closeLocations [1]: agents wait at home instead of a closed public space (L19, typed and legacy rules)")
    gpop, extra = gap_population(wd)
    steps = active_steps()
    after = np.arange(ACTIVE[1] * STEPS_PER_DAY, 14 * STEPS_PER_DAY)
    gbase = run_pansim(binary, gpop, "close_public_base", [], wd, extra=extra)
    legacy = {"name": "public", "conditionType": "afterDays", "threshold": ACTIVE[0], "threshold2": ACTIVE[0], "parameter": 0,
              "closeAfter": -1, "openAfter": ACTIVE[1] - ACTIVE[0], "locationTypesToClose": [PUBLIC]}
    typed = {"type": "closeLocations", "trigger": date_range(), "locationTypes": [PUBLIC]}
    count = lambda run, s: int((gpop.loc_type[run.pos[s]] == PUBLIC).sum())  # noqa: E731
    r.info("run without rules: agent-steps at public spaces on days 3-9 %d, days 10-13 %d" % (count(gbase, steps), count(gbase, after)))
    r.check(count(gbase, steps) > 0, "agents wait at public spaces in the run without rules")
    for label, rule in (("typed", typed), ("legacy", legacy)):
        run = run_pansim(binary, gpop, "close_public_%s" % label, [rule], wd, extra=extra)
        if not GPU:
            first = ACTIVE[0] * STEPS_PER_DAY
            r.check(np.array_equal(run.pos[:first], gbase.pos[:first]), "%s: positions identical before day %d" % (label, ACTIVE[0]))
        r.info("%s rule: agent-steps at public spaces on days 3-9 %d, days 10-13 %d" % (label, count(run, steps), count(run, after)))
        r.check(count(run, steps) == 0, "%s: nobody at a public space while it is closed" % label)
        r.check(count(run, after) > 0, "%s: public spaces are used again after the rule ends" % label)
    return r


def t_teleworking(binary, pop, wd, base):
    r = Report("teleworking 0.3: the same 30% of non-essential workers stay home every day")
    # Disable quarantine so stochastic quarantine cascades do not confound essential workplace attendance.
    extra = ("--quarantinePolicy", "0")
    qbase = run_pansim(binary, pop, "teleworking_base", [], wd, extra=extra)
    run = run_pansim(binary, pop, "teleworking", [{"type": "teleworking", "trigger": date_range(), "share": 0.3}], wd, extra=extra)
    same_before_activation(r, run, qbase)
    steps = active_steps(minute_from=11 * 60, minute_to=11 * 60 + 10)
    wp = pop.work
    has_ne_work = (wp >= 0) & (pop.loc_essential[np.maximum(wp, 0)] == 0)
    has_e_work = (wp >= 0) & (pop.loc_essential[np.maximum(wp, 0)] == 1)
    teleworker = np.array([unit_hash(i, 0x7E1E0001, 0) < np.float32(0.3) for i in range(pop.n)]) & has_ne_work
    at_own_work = run.pos[steps] == wp[None, :]
    base_at_work = qbase.pos[steps] == wp[None, :]
    r.info("hashed teleworkers: %d of %d agents with a non-essential workplace (%.3f)" % (teleworker.sum(), has_ne_work.sum(),
                                                                                           teleworker.sum() / has_ne_work.sum()))
    r.check(abs(teleworker.sum() / has_ne_work.sum() - 0.3) < 0.04, "share of teleworkers within 0.04 of 0.3")
    r.check(at_own_work[:, teleworker].sum() == 0, "no teleworker at work at 11:00 on any active day")
    ne_ratio = at_own_work[:, has_ne_work].sum() / max(1, base_at_work[:, has_ne_work].sum())
    e_ratio = at_own_work[:, has_e_work].sum() / max(1, base_at_work[:, has_e_work].sum())
    r.info("at work at 11:00, days 3-9, relative to no rules: non-essential %.3f, essential %.3f" % (ne_ratio, e_ratio))
    r.check(abs(ne_ratio - 0.7) < 0.06, "non-essential workplace attendance within 0.06 of 0.7")
    r.check(abs(e_ratio - 1.0) < 0.06, "essential workplace attendance within 0.06 of 1.0")
    return r


def t_stayhome_age(binary, pop, wd, base):
    r = Report("stayHome ageMin 65, allow [12, 14]: agents 65+ only at home, hospital, doctor")
    run = run_pansim(binary, pop, "stayhome_65", [{"type": "stayHome", "trigger": date_range(), "target": {"ageMin": 65},
                                                   "allowLocationTypes": [HOSPITAL, DOCTOR]}], wd)
    same_before_activation(r, run, base)
    steps = active_steps()
    old = pop.age >= 65
    lt = pop.loc_type[run.pos[steps]]
    allowed = (lt == HOME) | (lt == HOSPITAL) | (lt == DOCTOR) | (run.pos[steps] == pop.cemetery)
    base_lt = pop.loc_type[base.pos[steps]]
    base_out = (~((base_lt == HOME) | (base_lt == HOSPITAL) | (base_lt == DOCTOR)))[:, old].sum()
    r.info("agents 65+: %d; agent-steps elsewhere while active: %d (no rules: %d)" % (old.sum(), (~allowed)[:, old].sum(), base_out))
    r.check(base_out > 0, "without rules, agents 65+ do go out (the test is meaningful)")
    r.check((~allowed)[:, old].sum() == 0, "no agent 65+ outside home, hospital and doctor while active")
    day3 = active_steps(3, 4)
    young_out = (pop.loc_type[run.pos[day3]] != HOME)[:, ~old].sum()
    young_base = (pop.loc_type[base.pos[day3]] != HOME)[:, ~old].sum()
    r.info("agents under 65, agent-steps away from home on day 3: %d (no rules: %d)" % (young_out, young_base))
    r.check(abs(young_out / young_base - 1) < 0.1, "agents under 65 move as without rules on day 3 (within 10%)")
    return r


def t_stayhome_target_and(binary, pop, wd, base):
    r = Report("stayHome target {ageMin 60, preconditions [1, 2]}: all selectors must match")
    run = run_pansim(binary, pop, "stayhome_and", [{"type": "stayHome", "trigger": date_range(),
                                                    "target": {"ageMin": 60, "preconditions": [1, 2]}}], wd)
    steps = active_steps()
    lt = pop.loc_type[run.pos[steps]]
    # Hospital stays (COVID or not) are not affected by stay-home rules.
    away = (lt != HOME) & (lt != HOSPITAL) & (run.pos[steps] != pop.cemetery)
    targeted = (pop.age >= 60) & np.isin(pop.precond, [1, 2])
    others60 = (pop.age >= 60) & ~np.isin(pop.precond, [1, 2])
    r.info("targeted agents %d, agent-steps away %d; agents 60+ with other preconditions %d, agent-steps away %d"
           % (targeted.sum(), away[:, targeted].sum(), others60.sum(), away[:, others60].sum()))
    r.check(targeted.sum() > 0 and away[:, targeted].sum() == 0, "targeted agents stay home or in hospital (no allowed types)")
    r.check(away[:, others60].sum() > 0, "agents 60+ without those preconditions still go out")
    return r


def t_certificate(binary, pop, wd, base):
    r = Report("accessCertificate [5, 6] with nobody vaccinated: nobody enters")
    run = run_pansim(binary, pop, "certificate", [{"type": "accessCertificate", "trigger": date_range(), "locationTypes": [5, 6]}], wd)
    same_before_activation(r, run, base)
    steps = active_steps()
    lt, blt = pop.loc_type[run.pos[steps]], pop.loc_type[base.pos[steps]]
    r.info("agent-steps at types 5/6 while active: %d (no rules: %d)" % (np.isin(lt, [5, 6]).sum(), np.isin(blt, [5, 6]).sum()))
    r.check(np.isin(blt, [5, 6]).sum() > 0, "without rules, agents visit types 5/6")
    r.check(np.isin(lt, [5, 6]).sum() == 0, "no non-immune agent at types 5/6 while active")
    return r


def t_certificate_recovered(binary, pop, wd, base):
    r = Report("accessCertificate requires vaccinatedOrRecovered, nobody vaccinated: only recovered agents enter")
    types = [5, 6, 7, 8, 9, 10]
    run = run_pansim(binary, pop, "certificate_recovered", [{"type": "accessCertificate", "trigger": date_range(3, 14),
                                                             "locationTypes": types, "requires": "vaccinatedOrRecovered"}], wd)
    steps = active_steps(3, 14)
    loc = run.pos[steps]
    limited = np.isin(pop.loc_type[loc], types) & (pop.loc_essential[loc] == 0)
    rec = run.recovered_timestamp()
    step_idx = np.repeat(steps[:, None], pop.n, axis=1)
    entered_recovered = limited & (rec[None, :] <= step_idx)
    entered_other = limited & ~(rec[None, :] <= step_idx)
    r.info("agent-steps at limited locations on days 3-13: by agents recovered at that time %d, by others %d"
           % (entered_recovered.sum(), entered_other.sum()))
    r.check(entered_other.sum() == 0, "nobody who is neither vaccinated nor recovered enters")
    r.check(entered_recovered.sum() > 0, "recovered agents do enter")
    # Overlapping vaccinated (stricter) + vaccinatedOrRecovered (looser): strictest must win.
    run_strict = run_pansim(binary, pop, "certificate_overlap", [
        {"type": "accessCertificate", "trigger": date_range(3, 14), "locationTypes": types, "requires": "vaccinated"},
        {"type": "accessCertificate", "trigger": date_range(3, 14), "locationTypes": types, "requires": "vaccinatedOrRecovered"}], wd)
    loc_s = run_strict.pos[steps]
    limited_s = np.isin(pop.loc_type[loc_s], types) & (pop.loc_essential[loc_s] == 0)
    r.info("overlapping vaccinated + vaccinatedOrRecovered: agent-steps at limited locations %d" % limited_s.sum())
    r.check(limited_s.sum() == 0, "overlapping vaccinated + vaccinatedOrRecovered blocks recovered unvaccinated agents")
    return r


def t_capacity(binary, pop, wd, base):
    r = Report("capacityLimit 0.5 on [5, 6, 7, 8, 9, 10]: occupancy falls to about half; essential shops exempt")
    types = [5, 6, 7, 8, 9, 10]
    run = run_pansim(binary, pop, "capacity", [{"type": "capacityLimit", "trigger": date_range(), "locationTypes": types, "share": 0.5}], wd)
    same_before_activation(r, run, base)
    steps = active_steps(3, 4)  # day 3 only: later days also differ through the epidemic
    loc, bloc = run.pos[steps], base.pos[steps]
    lim = np.isin(pop.loc_type[loc], types) & (pop.loc_essential[loc] == 0)
    blim = np.isin(pop.loc_type[bloc], types) & (pop.loc_essential[bloc] == 0)
    ess = np.isin(pop.loc_type[loc], types) & (pop.loc_essential[loc] == 1)
    bess = np.isin(pop.loc_type[bloc], types) & (pop.loc_essential[bloc] == 1)
    ratio, eratio = lim.sum() / blim.sum(), ess.sum() / max(1, bess.sum())
    r.info("agent-steps on day 3 relative to no rules: limited non-essential locations %.3f, essential %.3f" % (ratio, eratio))
    r.check(0.4 <= ratio <= 0.65, "limited locations: occupancy between 0.40 and 0.65 of normal")
    r.check(eratio >= 0.9, "essential locations of the listed types are not limited (at least 0.9 of normal)")
    return r


def t_masks(binary, pop, wd, base):
    r = Report("masks 0.2 on all non-home types, whole run: fewer infections than without rules (3 seeds)")
    types = [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 22, 33, 44]
    lower = 0
    for seed in (21, 22, 23):
        b = run_pansim(binary, pop, "masks_base_%d" % seed, [], wd, seed=seed)
        m = run_pansim(binary, pop, "masks_%d" % seed, [{"type": "masks", "trigger": {"type": "always"}, "multiplier": 0.2,
                                                         "locationTypes": types}], wd, seed=seed)
        r.info("seed %d: cumulative infections %d without rules, %d with masks" % (seed, b.infections(), m.infections()))
        lower += m.infections() < b.infections()
    r.check(lower == 3, "fewer infections with masks for every seed")
    return r


def t_overlap_union(binary, pop, wd, base):
    r = Report("two typed closeLocations rules sharing type 5 (days 3-6 and 5-9): closed throughout (union)")
    run = run_pansim(binary, pop, "overlap_union", [
        {"type": "closeLocations", "name": "a", "trigger": date_range(3, 7), "locationTypes": [5, 6]},
        {"type": "closeLocations", "name": "b", "trigger": date_range(5, 10), "locationTypes": [5]}], wd)
    steps = active_steps()
    lt = pop.loc_type[run.pos[steps]]
    r.info("agent-steps at type 5 on days 3-9: %d; at type 6 on days 7-9: %d" % ((lt == 5).sum(), (pop.loc_type[run.pos[active_steps(7, 10)]] == 6).sum()))
    r.check((lt == 5).sum() == 0, "type 5 stays closed on days 3-9 (legacy rules would reopen it on day 7)")
    r.check((pop.loc_type[run.pos[active_steps(7, 10)]] == 6).sum() > 0, "type 6 reopens on day 7")
    return r


def t_overlap_school(binary, pop, wd, base):
    # Days 3-4 and 10-11 are a weekend (no school) with the default start day.
    r = Report("two typed schoolAgeLimit rules (14 on days 1-6, 7 on days 5-9): lowest limit applies")
    run = run_pansim(binary, pop, "overlap_school", [
        {"type": "schoolAgeLimit", "trigger": date_range(1, 7), "minAgeExcluded": 14},
        {"type": "schoolAgeLimit", "trigger": date_range(5, 10), "minAgeExcluded": 7}], wd)
    at_school = np.isin(pop.loc_type[run.pos], [SCHOOL, CLASSROOM])

    def max_age(day_from, day_to):
        s = active_steps(day_from, day_to)
        ages = pop.age[np.nonzero(at_school[s])[1]]
        return ages.max() if ages.size else -1
    r.info("oldest agent at school: days 1-2 %d, days 5-6 %d, days 7-9 %d, days 12-13 %d"
           % (max_age(1, 3), max_age(5, 7), max_age(7, 10), max_age(12, 14)))
    r.check(7 <= max_age(1, 3) < 14, "days 1-2 (first rule only): only under 14 at school, pupils 7-13 still go")
    r.check(0 <= max_age(5, 7) < 7, "days 5-6 (both rules): the lower limit, 7, applies")
    r.check(0 <= max_age(7, 10) < 7, "days 7-9 (first rule ended): limit 7 still applies (legacy rules would lift it)")
    r.check(max_age(12, 14) >= 14, "days 12-13: no limit")
    return r


def t_opening_hours(binary, pop, wd, base):
    r = Report("openingHours [5, 6] closed 22:00-06:00: nobody there in the window, normal before it")
    run = run_pansim(binary, pop, "opening_hours", [{"type": "openingHours", "trigger": date_range(), "locationTypes": [5, 6],
                                                     "closedFrom": "22:00", "closedUntil": "06:00"}], wd)
    same_before_activation(r, run, base)
    window = np.concatenate([active_steps(minute_from=0, minute_to=6 * 60), active_steps(minute_from=22 * 60)])
    lt, blt = pop.loc_type[run.pos[window]], pop.loc_type[base.pos[window]]
    r.info("agent-steps at types 5/6 in the window on days 3-9: %d (no rules: %d)" % (np.isin(lt, [5, 6]).sum(), np.isin(blt, [5, 6]).sum()))
    r.check(np.isin(blt, [5, 6]).sum() > 0, "without rules, agents are at types 5/6 in the window")
    r.check(np.isin(lt, [5, 6]).sum() == 0, "nobody at types 5/6 between 22:00 and 06:00 while active")
    evening = active_steps(3, 4, minute_from=18 * 60, minute_to=21 * 60)
    ratio = np.isin(pop.loc_type[run.pos[evening]], [5, 6]).sum() / max(1, np.isin(pop.loc_type[base.pos[evening]], [5, 6]).sum())
    r.info("agent-steps at types 5/6 18:00-21:00 on day 3 relative to no rules: %.3f" % ratio)
    r.check(0.9 <= ratio <= 1.1, "open hours unaffected (within 10%)")
    # Hospitalized agents are never evicted even when openingHours targets hospitals with includeEssential: true.
    run_hosp = run_pansim(binary, pop, "opening_hours_hosp", [
        {"type": "openingHours", "trigger": date_range(0, 14), "locationTypes": [HOSPITAL],
         "closedFrom": "22:00", "closedUntil": "06:00", "includeEssential": True}], wd)
    evicted_hosp = 0
    for d in range(14):
        s = d * STEPS_PER_DAY + 22 * 6
        if 0 < s < len(run_hosp.pos):
            evicted_hosp += int(np.sum((pop.loc_type[run_hosp.pos[s - 1]] == HOSPITAL) & (pop.loc_type[run_hosp.pos[s]] == HOME)))
    r.info("hospitalized agents evicted home at 22:00: %d" % evicted_hosp)
    r.check(evicted_hosp == 0, "openingHours does not evict hospitalized agents")
    # Shop workers (possibleType=4, locType=7) evicted at closedFrom must stay out through the window (no bounce-back).
    shop_dir = os.path.join(wd, "population_oh_shop_workers")
    shutil.copytree(pop.dir, shop_dir, dirs_exist_ok=True)
    locs_j = json.load(open(os.path.join(shop_dir, "locations.json")))
    agents_j = json.load(open(os.path.join(shop_dir, "agents.json")))
    shop_ids = [p["ID"] for p in locs_j["places"] if p["type"] == 7 and p.get("essential", 0) == 0]
    shop_workers = []
    for idx, a in enumerate(agents_j["people"]):
        for loc_entry in a["locations"]:
            if loc_entry["typeID"] == WORK and len(shop_workers) < 100:
                loc_entry["locID"] = shop_ids[len(shop_workers) % len(shop_ids)]
                shop_workers.append(idx)
                break
    json.dump(agents_j, open(os.path.join(shop_dir, "agents.json"), "w"))
    spop = Population(shop_dir)
    sw = np.array(shop_workers)
    run_sw = run_pansim(binary, spop, "opening_hours_shop_workers", [
        {"type": "openingHours", "trigger": date_range(3, 7), "locationTypes": [7], "closedFrom": "10:00", "closedUntil": "16:00"}], wd, weeks=1)
    sloc_oh = run_sw.pos[active_steps(5, 7, minute_from=10 * 60 + 10, minute_to=16 * 60)][:, sw]
    at_shop_win = ((spop.loc_type[sloc_oh] == 7) & (spop.loc_essential[sloc_oh] == 0)).sum()
    r.info("shop-worker agent-steps at non-essential locType 7 during 10:10-16:00 closed window: %d" % at_shop_win)
    r.check(at_shop_win == 0, "openingHours keeps shop workers out of closed shops after eviction")
    # Sub-timestep openingHours window (23:00-23:05) must fail at setup.
    short_oh = os.path.join(wd, "oh_short.json")
    with open(short_oh, "w") as f:
        json.dump({"rules": [{"type": "openingHours", "trigger": date_range(), "locationTypes": [5],
                              "closedFrom": "23:00", "closedUntil": "23:05"}]}, f)
    res = subprocess.run([binary, "--seed", str(SEED), "--threads", "1", "-w", "1", "-a", os.path.join(pop.dir, "agents.json"),
                          "-l", os.path.join(pop.dir, "locations.json"), "--closures", short_oh],
                         cwd=REPO, capture_output=True, text=True)
    r.check(res.returncode != 0 and "same" in res.stderr, "openingHours 23:00-23:05 (same 10-min step) is rejected at setup")
    return r


def t_scope_close(binary, pop, wd, base):
    r = Report("closeLocations [5, 6] with scope region A: closed in A only")
    regions = regions_file(pop, wd)
    run = run_pansim(binary, pop, "scope_close", [{"type": "closeLocations", "trigger": date_range(), "locationTypes": [5, 6],
                                                   "scope": {"regions": ["A"]}}], wd, extra=["--regions", regions])
    same_before_activation(r, run, base)
    loc = run.pos[active_steps()]
    at = np.isin(pop.loc_type[loc], [5, 6])
    in_a = at & in_region_a(loc)
    in_b = at & ~in_region_a(loc)
    r.info("agent-steps at types 5/6 while active: region A %d, region B %d" % (in_a.sum(), in_b.sum()))
    r.check(in_a.sum() == 0, "closed in region A")
    r.check(in_b.sum() > 0, "open in region B")
    run2 = run_pansim(binary, pop, "scope_close_ab", [{"type": "closeLocations", "trigger": date_range(), "locationTypes": [5, 6],
                                                       "scope": {"regions": ["AB"]}}], wd, extra=["--regions", regions])
    at2 = np.isin(pop.loc_type[run2.pos[active_steps()]], [5, 6]).sum()
    r.info("with scope AB (every location): agent-steps at types 5/6 while active %d" % at2)
    r.check(at2 == 0, "a location listed with several codes is in the scope of each")
    # Regional enforceForWorkers: true in A must not leak into B where enforceForWorkers is false.
    run_work = run_pansim(binary, pop, "scope_close_work_enforce", [
        {"type": "closeLocations", "trigger": date_range(), "locationTypes": [WORK], "enforceForWorkers": True, "scope": {"regions": ["A"]}},
        {"type": "closeLocations", "trigger": date_range(), "locationTypes": [WORK], "enforceForWorkers": False, "scope": {"regions": ["B"]}},
    ], wd, extra=["--regions", regions])
    wloc = run_work.pos[active_steps()]
    at_ne_work = (pop.loc_type[wloc] == WORK) & (pop.loc_essential[wloc] == 0)
    work_a = (at_ne_work & in_region_a(wloc)).sum()
    work_b = (at_ne_work & ~in_region_a(wloc)).sum()
    r.info("regional closeLocations [4] (A enforce=true, B enforce=false): non-essential work agent-steps in A %d, in B %d" % (work_a, work_b))
    r.check(work_a == 0, "region A workers stay home when enforceForWorkers is true in A")
    r.check(work_b > 0, "region B workers still go to work when enforceForWorkers is false in B")
    return r


def t_scope_stayhome_adherence(binary, pop, wd, base):
    r = Report("stayHome 65+ with scope A (home region) and adherence 0.5: only complying agents living in A stay home")
    regions = regions_file(pop, wd)
    run = run_pansim(binary, pop, "scope_stayhome", [{"type": "stayHome", "trigger": date_range(), "target": {"ageMin": 65},
                                                      "allowLocationTypes": [HOSPITAL, DOCTOR], "scope": {"regions": ["A"]},
                                                      "adherence": 0.5}], wd, extra=["--regions", regions])
    steps = active_steps()
    lt = pop.loc_type[run.pos[steps]]
    out = ~np.isin(lt, [HOME, HOSPITAL, DOCTOR]) & (run.pos[steps] != pop.cemetery)
    old = pop.age >= 65
    home_a = in_region_a(pop.home)
    complier = np.array([unit_hash(i, 0x5A170000 + 0, 0x0AD4E5E5) < np.float32(0.5) for i in range(pop.n)])
    groups = {"65+, home in A, complying": old & home_a & complier, "65+, home in A, not complying": old & home_a & ~complier,
              "65+, home in B": old & ~home_a}
    for label, g in groups.items():
        r.info("%s: %d agents, agent-steps out %d" % (label, g.sum(), out[:, g].sum()))
    r.check(out[:, groups["65+, home in A, complying"]].sum() == 0, "complying agents 65+ living in A stay home")
    r.check(out[:, groups["65+, home in A, not complying"]].sum() > 0, "non-complying agents 65+ living in A go out")
    r.check(out[:, groups["65+, home in B"]].sum() > 0, "agents 65+ living in B go out")
    share = (old & home_a & complier).sum() / max(1, (old & home_a).sum())
    r.info("share of complying agents among 65+ living in A: %.3f" % share)
    r.check(abs(share - 0.5) < 0.1, "share of complying agents within 0.1 of 0.5")
    return r


def t_curfew_scope_adherence(binary, pop, wd, base):
    r = Report("curfew 20:00-05:00 with scope A and adherence 0.7: only complying agents living in A are home")
    regions = regions_file(pop, wd)
    run = run_pansim(binary, pop, "curfew_scope", [{"type": "curfew", "trigger": date_range(), "from": "20:00", "until": "05:00",
                                                    "exemptAgentTypes": [], "scope": {"regions": ["A"]}, "adherence": 0.7}], wd,
                     extra=["--regions", regions])
    steps = np.concatenate([active_steps(minute_from=21 * 60), active_steps(minute_from=0, minute_to=5 * 60)])
    lt = pop.loc_type[run.pos[steps]]
    away = (lt != HOME) & (lt != HOSPITAL) & (run.pos[steps] != pop.cemetery)
    home_a = in_region_a(pop.home)
    complier = np.array([unit_hash(i, 0x5A170000 + 0, 0x0AD4E5E5) < np.float32(0.7) for i in range(pop.n)])
    subject = home_a & complier
    r.info("agent-steps away from home 21:00-05:00: subject to the curfew %d, others %d" % (away[:, subject].sum(), away[:, ~subject].sum()))
    r.check(away[:, subject].sum() == 0, "complying agents living in A are home")
    r.check(away[:, ~subject].sum() > 0, "other agents are not held")
    return r


def t_regional_curfews(binary, pop, wd, base):
    r = Report("two curfews at once: 20:00-05:00 for agents living in A, 22:00-05:00 for agents living in B")
    regions = regions_file(pop, wd)
    run = run_pansim(binary, pop, "regional_curfews", [
        {"type": "curfew", "name": "A", "trigger": date_range(), "from": "20:00", "until": "05:00", "exemptAgentTypes": [],
         "scope": {"regions": ["A"]}},
        {"type": "curfew", "name": "B", "trigger": date_range(), "from": "22:00", "until": "05:00", "exemptAgentTypes": [],
         "scope": {"regions": ["B"]}}], wd, extra=["--regions", regions])
    home_a = in_region_a(pop.home)

    def away(steps):
        lt = pop.loc_type[run.pos[steps]]
        return (lt != HOME) & (lt != HOSPITAL) & (run.pos[steps] != pop.cemetery)
    between = away(active_steps(minute_from=20 * 60 + 10, minute_to=22 * 60))
    late = away(active_steps(minute_from=22 * 60 + 10))
    r.info("agent-steps away 20:10-22:00: living in A %d, living in B %d; 22:10-24:00: A %d, B %d"
           % (between[:, home_a].sum(), between[:, ~home_a].sum(), late[:, home_a].sum(), late[:, ~home_a].sum()))
    r.check(between[:, home_a].sum() == 0, "agents living in A are home from 20:00")
    r.check(between[:, ~home_a].sum() > 0, "agents living in B are still out before 22:00")
    r.check(late.sum() == 0, "everybody is home after 22:00")
    return r


def t_stayhome_unvaccinated(binary, pop, wd, base):
    r = Report("stayHome target {vaccinated: false} with vaccination running: unvaccinated agents stay home")
    rules = [{"type": "stayHome", "trigger": date_range(3, 14), "target": {"vaccinated": False}, "allowLocationTypes": [HOSPITAL]}]
    run = run_pansim(binary, pop, "stayhome_unvaccinated", rules, wd,
                     extra=["--immunizationStart", "0", "--immunizationsPerWeek", "3000"])
    stats = json.load(open(run.stats_file))["Statistics"]
    vacc_time = np.full(pop.n, 2**32 - 1, dtype=np.int64)
    for a in stats:
        if a["immunizationTimestamp"] > 0:
            vacc_time[a["ID"]] = a["immunizationTimestamp"]
    steps = active_steps(3, 14)
    lt = pop.loc_type[run.pos[steps]]
    out = ~np.isin(lt, [HOME, HOSPITAL]) & (run.pos[steps] != pop.cemetery)
    never = vacc_time == 2**32 - 1
    vaccinated_by_day3 = vacc_time <= 3 * STEPS_PER_DAY
    r.info("agents never vaccinated %d (agent-steps out %d); vaccinated before day 3 %d (agent-steps out %d)"
           % (never.sum(), out[:, never].sum(), vaccinated_by_day3.sum(), out[:, vaccinated_by_day3].sum()))
    r.check(never.sum() > 0 and out[:, never].sum() == 0, "never-vaccinated agents stay home")
    r.check(out[:, vaccinated_by_day3].sum() > 0, "vaccinated agents go out")
    return r


def t_testing_class(binary, pop, wd, base):
    r = Report("--testingProbabilities, school: pupils are tested after a case at their school or in their class, not otherwise")
    extra = ["--quarantinePolicy", "0", "-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "0,0,0,0.25,0,0"]
    run = run_pansim(binary, changed_population(pop, wd, "healthy"), "testing_no_case", [], wd, weeks=1, extra=extra)
    r.info("nobody infected: tests per day %s" % run.column("T"))
    r.check(sum(run.column("T")) == 0, "nobody is tested when nobody was diagnosed")
    # One school with one class, half of it ill. The day after the first diagnosis (at a doctor or hospital) its other
    # members are tested with probability 0.25 (school) + 3 * 0.25 (class) = 1, and nobody else is.
    members = []

    def one_ill_class(people, places):
        schools = classes_by_school(places)
        ill_school, other = sorted(schools)[:2]
        for i, p in enumerate(people):
            if place_of(p, SCHOOL) != ill_school:
                continue
            if place_of(p, CLASSROOM) is None or len(members) == 40:
                move(p, SCHOOL, other)
                if place_of(p, CLASSROOM):
                    move(p, CLASSROOM, schools[other][0])
            else:
                move(p, CLASSROOM, schools[ill_school][0])
                p["state"] = "I3" if len(members) % 2 else "S"
                members.append(i)
    run = run_pansim(binary, changed_population(pop, wd, "ill_class", one_ill_class), "testing_case", [], wd, weeks=1, extra=extra)
    tests, diagnosed = run.column("T"), run.agent_stat("diagnosisTime")[members]
    first = next((d for d in range(1, len(tests)) if ((diagnosed > 0) & (diagnosed < d * STEPS_PER_DAY)).any()), None)
    r.info("half of a class of %d ill: tests per day %s, day after the first diagnosis %s" % (len(members), tests, first))
    r.check(first is not None and sum(tests[:first]) == 0, "nobody is tested before the first diagnosis")
    if first is not None:
        left = len(members) - ((diagnosed > 0) & (diagnosed < first * STEPS_PER_DAY)).sum()
        r.check(tests[first] == left, "the day after it, all %d members of the class not yet diagnosed are tested and nobody else (%d)" % (left, tests[first]))
    return r


def t_vaccination_levels(binary, pop, wd, base):
    r = Report("--vaccinationGroupLevel follows the order of --immunizationOrder: each group gets its own level")

    def add_workers(people, places):
        # The fixture has nobody who works in a hospital, a nursing home or a school.
        workers = [p for p in people if place_of(p, WORK)]
        places.append(dict(places[0], ID="nursinghome", type=22, essential=1))
        types = (HOSPITAL, 22, SCHOOL, CLASSROOM)
        ids = {t: next(p["ID"] for p in places if p["type"] == t) for t in types}
        for k, t in enumerate(types):
            for p in workers[40 * k:40 * k + 40]:
                move(p, WORK, ids[t])
    vpop = changed_population(pop, wd, "vaccination", add_workers)
    age, ill = vpop.age, vpop.precond > 0
    work_type = np.where(vpop.work >= 0, vpop.loc_type[vpop.work], -1)
    groups = [("health workers", np.isin(work_type, [HOSPITAL, DOCTOR])), ("nursing home", work_type == 22), ("60+", age >= 60),
              ("18-59 with a condition", (age >= 18) & (age < 60) & ill),
              ("essential workers", (vpop.work >= 0) & (vpop.loc_essential[vpop.work] == 1)), ("18-59", (age >= 18) & (age < 60)),
              ("60+ with a condition", (age >= 60) & ill), ("school teachers", np.isin(work_type, [SCHOOL, CLASSROOM])),
              ("12-17", (age >= 12) & (age < 18)), ("5-11", (age >= 5) & (age < 12))]
    for k, (label, group) in enumerate(groups):
        only = ",".join("1" if i == k else "0" for i in range(len(groups)))
        run = run_pansim(binary, vpop, "vaccination_%d" % k, [], wd, weeks=1,
                         extra=["-k", "0", "--immunizationStart", "0", "--immunizationsPerWeek", "1000000", "--immunizationOrder", only,
                                "--vaccinationGroupLevel", only])
        vaccinated = run.agent_stat("immunizationCount") > 0
        r.check(group.sum() > 0 and np.array_equal(vaccinated, group),
                "only %s, level 1 at position %d: %d vaccinated, %d of the %d in the group" % (label, k, vaccinated.sum(), (vaccinated & group).sum(), group.sum()))
    return r


def t_vaccination_day_90(binary, pop, wd, base):
    r = Report("--immunizationsPerWeek: first doses go on after day 90 of the run, also when doses are planned for day 90 itself")
    per_day = 10
    for start in (85, 95):  # with doses on day 90, without
        run = run_pansim(binary, changed_population(pop, wd, "healthy_90"), "vaccination_day_90_%d" % start, [], wd, weeks=15, positions=False,
                         extra=["-k", "0", "--immunizationStart", str(start), "--immunizationsPerWeek", str(7 * per_day), "--otherDisease", "0",
                                "--testingProbabilities", "0,0,0,0,0,0"])
        doses = run.column("VAC")
        r.info("doses from day %d: %s" % (start, doses[start - 1:]))
        r.check(sum(doses[:start]) == 0 and min(doses[start + 1:]) > 0 and abs(np.mean(doses[start + 1:]) - per_day) < 3,
                "doses from day %d: on every day until the end, %.1f a day" % (start, np.mean(doses[start + 1:])))
    return r


NURSING_HOME, PRISON, SHOP, SHIFT_WORK = 22, 11, 7, 13
STAFF = 6  # per site, with the ill one
COPIES = 4  # sites of each kind: some cases recover before they are found
# (type of the place, essential, who is ill at the start)
QUARANTINE_SITES = {
    "care home, worker": (NURSING_HOME, 1, "worker"), "care home, resident": (NURSING_HOME, 1, "resident"),
    "prison, worker": (PRISON, 1, "worker"), "prison, resident": (PRISON, 1, "resident"),
    "hospital, worker": (HOSPITAL, 1, "worker"), "hospital, patient": (HOSPITAL, 1, "patient"),
    "ward, worker": (COVID_WARD, 1, "worker"), "ward, patient": (COVID_WARD, 1, "patient"),
    "GP, worker": (DOCTOR, 1, "worker"), "shift work, worker": (SHIFT_WORK, 0, "worker"), "shop, worker": (SHOP, 1, "worker"),
    "ordinary workplace, worker": (WORK, 0, "worker"), "essential workplace of type 4, worker": (WORK, 1, "worker"),
    "ordinary workplace, nobody ill": (WORK, 0, None)}


def quarantine_population(pop, wd, name, kinds, state="I2", copies=COPIES):
    """The fixture with several places for every entry of kinds. All staff live alone, everybody else is healthy.
    Returns the population and, per kind, a list of (location, ill person, other staff, other residents)."""
    groups = {k: [] for k in kinds}

    def change(people, places):
        for p in people:
            p["state"] = "S"
        workers = [i for i, p in enumerate(people) if p["typeID"] == 6]  # day work
        at_home = [i for i, p in enumerate(people) if p["typeID"] == 8]  # no work
        template = dict(places[0])
        for kind, (place_type, essential, ill) in kinds.items():
            for copy in range(copies):
                site, index = "%s %d" % (kind, copy), len(places)
                places.append(dict(template, ID=site, type=place_type, essential=essential))
                staff = [workers.pop() for _ in range(STAFF)]
                for i in staff:
                    places.append(dict(template, ID="home_of_%d" % i, type=HOME, essential=0))
                    move(people[i], HOME, "home_of_%d" % i)
                    move(people[i], WORK, site)
                residents = [at_home.pop() for _ in range(5)] if place_type in (NURSING_HOME, PRISON) else []
                for i in residents:
                    move(people[i], HOME, site)
                case = {"worker": staff, "resident": residents, "patient": at_home, None: [None]}[ill].pop()
                if ill == "patient":
                    people[case]["locations"] = [x for x in people[case]["locations"] if x["typeID"] != HOSPITAL] + [{"typeID": HOSPITAL, "locID": site}]
                if case is not None:
                    people[case]["state"] = "I5_h" if ill == "patient" else state
                groups[kind].append((index, case, np.array(staff), np.array(residents, dtype=int)))
    return changed_population(pop, wd, name, change), groups


def presence(run, groups, days):
    """Per kind, over the sites whose case was found: number of sites, share of the healthy staff who come to work, share of the
    healthy residents who go out (None if nobody lives there)."""
    stats = {a["ID"]: a for a in json.load(open(run.stats_file))["Statistics"]}
    out = {}
    for kind, sites in groups.items():
        found = [s for s in sites if s[1] is None or stats[s[1]]["daysInQuarantine"] > 0 or stats[s[1]]["diagnosisTime"] == 1]
        staff = [(run.pos[days][:, w] == site).any(axis=0).mean() for site, _, w, _ in found]
        away = [(run.pos[days][:, res] != site).any(axis=0).mean() for site, _, _, res in found if len(res)]
        out[kind] = (len(found), np.mean(staff) if staff else np.nan, np.mean(away) if away else None)
    return out


def t_quarantine_places(binary, pop, wd, base):
    r = Report("--quarantinePolicy 2 and 3: who stays away from work after one case, for every kind of place")
    qpop, groups = quarantine_population(pop, wd, "quarantine_sites", QUARANTINE_SITES)
    # Everybody is tested once, at the start of day 2.
    tests = {"type": "testingProbabilities", "trigger": date_range(1, 2), "random": 1, "home": 0, "work": 0, "school": 0, "hospital": 0, "nursingHome": 0}
    days = active_steps(5, 10)  # Monday to Friday, within the 10 days of quarantine
    # Without hospital stays for other causes: they also keep people from work.
    extra = ["-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "0,0,0,0,0,0", "--otherDisease", "0"]
    ordinary = {"ordinary workplace, worker", "essential workplace of type 4, worker"}
    resident = {"care home, resident", "prison, resident"}
    for level, mode in ((0, "site"), (2, "site"), (3, "site"), (2, "contacts"), (3, "contacts")):
        run = run_pansim(binary, qpop, "quarantine_places_%d_%s" % (level, mode), [tests], wd, extra=["--quarantinePolicy", str(level), "--workQuarantine", mode] + extra)
        for kind, (sites, staff, away) in presence(run, groups, days).items():
            what = "level %d, %s, %s" % (level, mode, kind)
            if level == 0:  # nobody is quarantined
                staff_all = np.mean([(run.pos[days][:, w] == site).any(axis=0).mean() for site, _, w, _ in groups[kind]])
                r.check(staff_all == 1, "%s: all staff come to work" % what)
                continue
            # site: a diagnosed resident sends the staff home, but not the other residents; contacts: the other way round
            expected = 0 if level == 3 and kind in (ordinary | resident if mode == "site" else ordinary) else 1
            r.check(sites > 0 and staff == expected, "%s: %.2f of the healthy staff come to work at %d sites, expected %g" % (what, staff, sites, expected))
            if away is not None:
                confined = mode == "contacts" and kind in resident
                r.check(away == 0 if confined else away > 0.5, "%s: %.2f of the healthy residents go out" % (what, away))
    # Severe cases, found by a doctor or in hospital: their own workplace is quarantined.
    kind = "ordinary workplace, worker becomes a patient"
    spop, sgroups = quarantine_population(pop, wd, "quarantine_severe", {kind: (WORK, 0, "worker")}, state="E", copies=24)
    run = run_pansim(binary, spop, "quarantine_severe", [], wd, weeks=3, extra=["--quarantinePolicy", "3", "--diseaseProgressionScaling", ",".join(["1e6"] * 7),
                     "--otherDisease", "0", "-k", "0", "--testingProbabilities", "0,0,0,0,0,0"])
    stats = {a["ID"]: a for a in json.load(open(run.stats_file))["Statistics"]}
    there = []
    for site, case, staff, _ in sgroups[kind]:
        if stats[case]["worstState"]["name"] in ("I5_h", "I6_h", "D1") and stats[case]["diagnosisTime"] > 0:
            day = stats[case]["diagnosisTime"] // STEPS_PER_DAY
            weekdays = [d for d in range(day + 1, min(day + 10, 21)) if d % 7 not in (3, 4)]  # the run begins on a Wednesday
            there += [(run.pos[active_steps(d, d + 1)][:, staff] == site).any(axis=0).mean() for d in weekdays]
    r.check(len(there) > 10 and max(there) == 0, "level 3, %s: %.2f of the healthy staff come to work on %d days at the sites, expected 0" % (kind, np.mean(there), len(there)))
    return r


def site_population(pop, wd, name, sites):
    """The fixture, everybody healthy, with added places and their own workers, who all live alone.
    sites: (key, type of the place, essential, workers, ill workers). Returns the population and (key, location, agents, ill agents) per site."""
    out = []

    def change(people, places):
        for p in people:
            p["state"] = "S"
        worker = next(p for p in people if p["typeID"] == 6)
        template = dict(places[0])
        for k, (key, place_type, essential, workers, ill) in enumerate(sites):
            index = len(places)
            places.append(dict(template, ID="site%d" % k, type=place_type, essential=essential))
            first = len(people)
            for i in range(first, first + workers):
                places.append(dict(template, ID="home_of_%d" % i, type=HOME, essential=0))
                p = dict(worker, locations=[dict(l) for l in worker["locations"]], state="I2" if i < first + ill else "S")
                move(p, HOME, "home_of_%d" % i)
                move(p, WORK, "site%d" % k)
                people.append(p)
            out.append((key, index, np.arange(first, first + workers), np.arange(first, first + ill)))
    return changed_population(pop, wd, name, change), out


def t_work_contacts(binary, pop, wd, base):
    r = Report("--workContacts and rule workContacts: how many of the others at a site are quarantined after a case")
    sites = [((5, 1), WORK, 0, 5, 1)] * 60 + [((50, 1), WORK, 0, 50, 1)] * 40 + [((1000, 1), WORK, 0, 1000, 1)] * 8 \
        + [((50, 3), WORK, 0, 50, 3)] * 30 + [(("essential", 1), WORK, 1, 50, 1)] * 20 + [(("shop", 1), SHOP, 1, 50, 1)] * 20 + [((50, 0), WORK, 0, 50, 0)] * 5
    spop, groups = site_population(pop, wd, "work_contacts", sites)
    # Everybody is tested once, at the start of day 2. Contacts go into quarantine at the start of day 3. Nobody gets infected.
    tests = {"type": "testingProbabilities", "trigger": date_range(1, 2), "random": 1, "home": 0, "work": 0, "school": 0, "hospital": 0, "nursingHome": 0}
    extra = ["-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "0,0,0,0,0,0", "--otherDisease", "0", "--quarantinePolicy", "3"]
    rule = {"type": "workContacts", "trigger": date_range(0, 7), "contactsPerCase": 12, "tracedShare": 0.5, "days": 5}
    every = {"type": "workContacts", "trigger": date_range(0, 7), "contactsPerCase": 5, "otherWorkplaces": True}
    ended = dict(rule, trigger=date_range(0, 2))
    # (name, rules, options, contacts per case, days, shops too)
    runs = [("default", [], [], 5, 10, False), ("options", [], ["--workContacts", "4", "--workContactsTraced", "0.75", "--workContactsDays", "7"], 3, 7, False),
            ("rule", [rule], [], 6, 5, False), ("rule that has ended", [ended], [], 5, 10, False), ("other workplaces", [every], [], 5, 10, True),
            ("none", [], ["--workContacts", "0"], 0, 10, False)]
    chosen = {}
    for name, rules, options, contacts, days, shops in runs:
        run = run_pansim(binary, spop, "work_contacts_" + name.replace(" ", "_"), [tests] + rules, wd, weeks=1, extra=extra + options, positions=False)
        diagnosed, length, start = run.agent_stat("diagnosisTime"), run.agent_stat("daysInQuarantine"), run.agent_stat("quarantinedTime")
        counts, expected, variance, lengths, starts, exact = {}, {}, {}, set(), set(), True
        for key, index, staff, ill in groups:
            # Found and quarantined. Who recovers on the day of the test is not quarantined, and neither are the contacts.
            cases = int(((length[ill] > 0) & (diagnosed[ill] > 0)).sum())
            others = np.setdiff1d(staff, ill)
            sent = others[length[others] > 0]
            lengths |= set(length[sent])
            starts |= set(start[sent])
            p = 0 if key[0] == "shop" and not shops else 1 - (1 - min(1, contacts / (len(staff) - 1))) ** cases
            # who it is: the same people as the documented hash gives
            exact = exact and all((length[i] > 0) == (unit_hash(int(i), index ^ 0xC047AC75, 3) < p) for i in others)
            counts.setdefault(key, []).append(len(sent))
            expected.setdefault(key, []).append(p * len(others))
            variance.setdefault(key, []).append(p * (1 - p) * len(others))
        if name in ("default", "rule that has ended"):
            chosen[name] = length
        r.check(exact, "%s: exactly the workers whose hash of (agent, site, day) is below the chance" % name)
        if contacts > 0:
            r.check(lengths == {days} and starts == {3 * STEPS_PER_DAY}, "%s: they stay at home for %s days, from step %s" % (name, sorted(lengths), sorted(starts)))
        for key in counts:
            n, mean, want, se = len(counts[key]), np.mean(counts[key]), np.mean(expected[key]), np.sqrt(np.sum(variance[key])) / len(counts[key])
            r.check(abs(mean - want) <= 3 * se + 1e-9, "%s, %s workers, %d ill, %d sites: %.2f quarantined on average, expected %.2f, standard error %.2f"
                    % (name, key[0], key[1], n, mean, want, se))
    r.check(np.array_equal(chosen["default"], chosen["rule that has ended"]), "after the end of a rule the values of the command line hold again")
    run = run_pansim(binary, spop, "work_contacts_site", [tests], wd, weeks=1, extra=extra + ["--workQuarantine", "site"], positions=False)
    length = run.agent_stat("daysInQuarantine")
    share = np.mean([(length[np.setdiff1d(staff, ill)] > 0).mean() for key, _, staff, ill in groups if key[0] != "shop" and (length[ill] > 0).any()])
    r.check(share == 1, "--workQuarantine site: %.2f of the staff are quarantined" % share)
    return r


def t_staff_return(binary, pop, wd, base):
    r = Report("--staffReturnTests 4,6,10: staff who live with a case return after two negative tests, in care homes, hospitals and wards only")
    kinds = {"care home": (NURSING_HOME, True), "hospital": (HOSPITAL, True), "ward": (COVID_WARD, True), "GP": (DOCTOR, False), "ordinary workplace": (WORK, False)}
    each, homes = 60, {}

    def change(people, places):
        for p in people:
            p["state"] = "S"
        worker, resident = next(p for p in people if p["typeID"] == 6), next(p for p in people if p["typeID"] == 8)
        template = dict(places[0])
        for kind, (place_type, _) in kinds.items():
            places.append(dict(template, ID=kind, type=place_type, essential=1))
            homes[kind] = []
            for k in range(each):
                home = "%s home %d" % (kind, k)
                places.append(dict(template, ID=home, type=HOME, essential=0))
                pair = []
                # the worker: healthy, or infected shortly before; the other one: ill
                for person, state in ((worker, "S" if k < each // 2 else "E"), (resident, "I2")):
                    p = dict(person, locations=[dict(l) for l in person["locations"]], state=state)
                    move(p, HOME, home)
                    if person is worker:
                        move(p, WORK, kind)
                    pair.append(len(people))
                    people.append(p)
                homes[kind].append(pair)
    spop = changed_population(pop, wd, "staff_return", change)
    # Tests of everybody at the start of day 2 find the ill ones: day 4 of the quarantine is day 6 of the run, day 6 is day 8.
    tests = {"type": "testingProbabilities", "trigger": date_range(1, 2), "random": 1, "home": 0, "work": 0, "school": 0, "hospital": 0, "nursingHome": 0}
    extra = ["-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "0,0,0,0,0,0", "--otherDisease", "0", "--quarantinePolicy", "3", "--workContacts", "0",
             "--covidHospitalType", str(COVID_WARD)]
    # The settings have a PCR test that is never wrong; here it misses half of the infected.
    settings = os.path.join(wd, "half_accuracy")
    shutil.copytree(os.path.join(REPO, "inputConfigFiles", "progressions"), settings)
    path = os.path.join(settings, "transition_config.json")
    text = open(path).read()
    half = re.sub(r'("accuracyPCR"\s*:\s*)1(\.0)?\b', r'\g<1>0.5', text)
    assert half != text
    with open(path, "w") as f:
        f.write(half)
    extra += ["-P", path]
    for name, options in (("off", []), ("on", ["--staffReturnTests", "4,6,10"])):
        run = run_pansim(binary, spop, "staff_return_" + name, [tests], wd, extra=extra + options)
        diagnosed, quarantined = run.agent_stat("diagnosisTime"), run.agent_stat("daysInQuarantine")
        tested = run.column("T")
        all_found = all_missed = 0
        for kind, (_, may_return) in kinds.items():
            place = spop.loc_ids.index(kind)
            # Cases with one quarantine: if the illness outlasts it, the whole household is quarantined again.
            pairs = np.array([p for p in homes[kind] if diagnosed[p[1]] == 2 * STEPS_PER_DAY and quarantined[p[1]] == 10])
            healthy = np.array([w for w, _ in pairs if w in {p[0] for p in homes[kind][:each // 2]}], dtype=int)
            infected = np.array([w for w, _ in pairs if w not in healthy and diagnosed[w] != 2 * STEPS_PER_DAY], dtype=int)

            def at_work(agents, first, last):
                return (run.pos[active_steps(first, last)][:, agents] == place).any(axis=0)
            early, back = at_work(healthy, 3, 8), at_work(healthy, 8, 10)
            want = 1 if name == "on" and may_return else 0
            r.check(len(healthy) > 5 and early.sum() == 0 and back.mean() == want, "%s, %s: of %d healthy contacts %.2f work on days 3-7, %.2f on days 8 and 9 (expected 0 and %d)"
                    % (name, kind, len(healthy), early.mean(), back.mean(), want))
            r.check(set(quarantined[healthy]) == {5 if want else 9}, "%s, %s: days in quarantine of the healthy contacts %s" % (name, kind, sorted(set(quarantined[healthy]))))
            if want:
                found = (diagnosed[infected] > 0) & (diagnosed[infected] <= 8 * STEPS_PER_DAY)
                came = at_work(infected, 8, 10)
                all_found, all_missed = all_found + found.sum(), all_missed + (came & ~found).sum()
                r.check(not came[found].any(), "%s, %s: of %d infected contacts the tests find %d, who stay at home; %d missed ones work"
                        % (name, kind, len(infected), found.sum(), (came & ~found).sum()))
        if name == "on":
            r.check(all_found > 0 and all_missed > 0, "with a test that misses half of the infected, %d are found and %d go back to work" % (all_found, all_missed))
        r.info("%s: tests per day %s" % (name, tested))
        r.check((sum(tested[6:7]) > 0 and tested[8] > 0 and tested[12] > 0) if name == "on" else sum(tested[3:]) == 0, "%s: tests on days 6, 8 and 12 only with the option" % name)
    return r


def t_staff_return_new_case(binary, pop, wd, base):
    r = Report("--staffReturnTests 4,6,10: a case at home during the quarantine as a contact at work starts a new quarantine")
    workers, homes = 40, []

    def change(people, places):
        for p in people:
            p["state"] = "S"
        worker, housemate = next(p for p in people if p["typeID"] == 6), next(p for p in people if p["typeID"] == 8)
        template = dict(places[0])
        places.append(dict(template, ID="the_hospital", type=HOSPITAL, essential=1))
        # Ten colleagues are ill at the start; of the healthy ones, half live with somebody who is infected
        for k in range(10 + 2 * workers):
            home = "staff home %d" % k
            places.append(dict(template, ID=home, type=HOME, essential=0))
            pair = []
            for person, state in ((worker, "I2" if k < 10 else "S"), (housemate, "I2" if k >= 10 + workers else "S")):
                p = dict(person, locations=[dict(l) for l in person["locations"]], state=state)
                move(p, HOME, home)
                if person is worker:
                    move(p, WORK, "the_hospital")
                pair.append(len(people))
                people.append(p)
            homes.append(pair)
    spop = changed_population(pop, wd, "staff_return_new_case", change)
    # The hospital's staff is tested at the start of day 2, so all healthy ones are contacts from day 3. Everybody not
    # tested in the last 4 days is tested at the start of day 5: that finds the ill housemates, whose household has to stay at home until
    # day 15. The contacts at work are not among them.
    nobody = {"random": 0, "home": 0, "work": 0, "school": 0, "hospital": 0, "nursingHome": 0}
    rules = [dict(nobody, type="testingProbabilities", trigger=date_range(1, 2), hospital=1), dict(nobody, type="testingProbabilities", trigger=date_range(4, 5), random=1)]
    extra = ["-k", "0", "--testingRepeatDelay", "4", "--testingProbabilities", "0,0,0,0,0,0", "--otherDisease", "0", "--quarantinePolicy", "3",
             "--workContacts", "1000", "--workContactsEverywhere", "1"]
    contacts = np.array(homes[10:])
    place = spop.loc_ids.index("the_hospital")
    for length in (10, 14):# with 14 days the newer quarantine of the home ends before the one of the contact at work
        for name, options in (("off", []), ("on", ["--staffReturnTests", "4,6,10"])):
            run = run_pansim(binary, spop, "staff_return_new_case_%d_%s" % (length, name), rules, wd, weeks=3, extra=extra + ["--workContactsDays", str(length)] + options)
            diagnosed, quarantined = run.agent_stat("diagnosisTime"), run.agent_stat("daysInQuarantine")
            single = quarantined[contacts[:, 1]] == 10
            late = contacts[(diagnosed[contacts[:, 1]] == 5 * STEPS_PER_DAY) & single, 0]
            alone = contacts[diagnosed[contacts[:, 1]] == 0, 0]
            at_work = (run.pos == place)
            for who, agents, back in (("nobody ill at home", alone, 3 + 6 if name == "on" else 3 + length),
                                      ("a case at home on day 5", late, 5 + 6 if name == "on" else max(3 + length, 15))):
                before, after = (at_work[active_steps(a, b)][:, agents].any(axis=0) for a, b in ((3, back), (back, back + 4)))
                r.check(len(agents) > 5 and not before.any() and after.all(), "%d days, %s, %s: of %d contacts %.2f work before day %d, %.2f on the four days from then"
                        % (length, name, who, len(agents), before.mean(), back, after.mean()))
                r.check(set(quarantined[agents]) == {back - 3}, "%d days, %s, %s: days in quarantine %s, expected %d" % (length, name, who, sorted(set(quarantined[agents])), back - 3))
    return r


def t_school_quarantine(binary, pop, wd, base):
    r = Report("--quarantinePolicy 4 with schools without classrooms in the file: the school with the cases closes, no other")
    closed, half_ill = [], []

    def add_schools(people, places):
        schools = classes_by_school(places)
        closed.append(sorted(schools)[0])
        half_ill.extend(schools[closed[0]][:2])
        seen = {c: 0 for c in half_ill}
        for p in people:
            c = place_of(p, CLASSROOM)
            if c in seen:
                p["state"] = "I3" if seen[c] % 2 else "S"
                seen[c] += 1
        at = next(i for i, p in enumerate(places) if p["ID"] == closed[0])
        places.insert(at + 1, dict(places[at], ID="nursery_next"))
        places.insert(0, dict(places[at], ID="nursery_first"))
    spop = changed_population(pop, wd, "schools", add_schools)
    people = json.load(open(os.path.join(spop.dir, "agents.json")))["people"]
    building, room = (np.array([spop.loc_ids.index(place_of(p, t)) if place_of(p, t) else -1 for p in people]) for t in (SCHOOL, CLASSROOM))
    at_school = building == spop.loc_ids.index(closed[0])
    healthy = at_school & ~np.isin(room, [spop.loc_ids.index(c) for c in half_ill])
    groups = {"pupils of its healthy classes": healthy & (room >= 0), "its children without a classroom": healthy & (room < 0),
              "other schools": (building >= 0) & ~at_school}
    days = active_steps(5, 10)  # weekdays
    share = {}
    for level in (3, 4):
        # Everybody is tested every day and nobody gets infected, so only the two classes have cases.
        run = run_pansim(binary, spop, "school_quarantine_%d" % level, [], wd, extra=["--quarantinePolicy", str(level), "-k", "0",
                         "--testingRepeatDelay", "0", "--testingProbabilities", "1,0,0,0,0,0"])
        there = ((run.pos[days] == building) | (run.pos[days] == room)).any(axis=0)
        share[level] = [there[g].mean() for g in groups.values()]
        r.info("level %d, at school on days 5-9: %s" % (level, ", ".join("%s %.2f of %d" % (k, x, g.sum()) for (k, g), x in zip(groups.items(), share[level]))))
    r.check(min(share[3]) > 0.95, "level 3: only the two classes are closed")
    r.check(share[4][0] == 0 and share[4][1] == 0, "level 4: the whole school with two quarantined classes is closed")
    r.check(share[4][2] > 0.95, "level 4: other schools stay open")
    return r


def t_school_quarantine_days(binary, pop, wd, base):
    r = Report("--quarantinePolicy 4: a class that is still closed counts when a second class is quarantined on a later day")
    classes = []

    def two_cases(people, places):
        schools = classes_by_school(places)
        classes.extend(schools[sorted(schools)[0]])
        for p in people:
            p["state"] = {classes[0]: "I3", classes[1]: "E"}.get(place_of(p, CLASSROOM), "S")
    spop = changed_population(pop, wd, "school_days", two_cases)
    people = json.load(open(os.path.join(spop.dir, "agents.json")))["people"]
    in_class = [np.array([place_of(p, CLASSROOM) == c for p in people]) for c in classes]
    school = np.array([place_of(p, SCHOOL) == classes[0].split("_", 1)[1] for p in people])
    healthy = school & ~in_class[0] & ~in_class[1]
    # One class is ill at the start and is soon found by a doctor. The other is only exposed then; it is found by tests of
    # everybody, which begin two days later. Nobody else gets infected.
    length = 10
    tests = {"type": "testingProbabilities", "trigger": date_range(2, 14), "random": 1, "home": 0, "work": 0, "school": 0, "hospital": 0, "nursingHome": 0}
    run = run_pansim(binary, spop, "school_quarantine_days", [tests], wd, extra=["--quarantinePolicy", "4", "--quarantineLength", str(length),
                     "-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "0,0,0,0,0,0"])
    diagnosed = run.agent_stat("diagnosisTime")
    found = [int(diagnosed[c][diagnosed[c] > 0].min()) for c in in_class[:2]]
    first, second = (t // STEPS_PER_DAY for t in found)
    end = found[1] // STEPS_PER_DAY + length  # the day on which the quarantine for the second case ends
    there = [np.isin(spop.loc_type[run.pos[active_steps(d, d + 1)][:, healthy]], [SCHOOL, CLASSROOM]).any(axis=0).mean() for d in range(14)]
    r.info("cases found on days %d and %d; share of the pupils of the other classes at school, days 0-13: %s"
           % (first, second, " ".join("%.2f" % x for x in there)))
    r.check(first < second, "the two classes are quarantined on different days")
    before = [there[d] for d in range(first + 1, second + 1) if d not in (3, 4, 10, 11)]  # without weekends
    r.check(all(x > 0.8 for x in before), "the other classes stay open while one class is closed (%d school days)" % len(before))
    r.check(sum(there[second + 1:end]) == 0, "the whole school is closed from day %d, the day after the second case, to day %d" % (second + 1, end - 1))
    r.check(there[13] > 0.8, "it is open again on day 13")
    return r


def t_testing_contacts(binary, pop, wd, base):
    r = Report("--testingProbabilities, home: a case found by a test leads to tests in the household, as one found by a doctor does")

    def infected(people, places):
        for p in people[::20]:
            p["state"] = "I2"  # no symptoms yet: hardly anybody sees a doctor
    ipop = changed_population(pop, wd, "contacts", infected)
    rule = {"type": "testingProbabilities", "work": 0, "school": 0, "hospital": 0, "nursingHome": 0}
    for home in (1, 0.3):
        # Everybody is tested on day 1; from day 2 on only members of the households of new cases.
        run = run_pansim(binary, ipop, "testing_contacts_%g" % home, [
            dict(rule, trigger=date_range(0, 1), random=1, home=0), dict(rule, trigger=date_range(1, 14), random=0, home=home)], wd, weeks=1,
            extra=["--quarantinePolicy", "0", "-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "1,0,0,0,0,0"])
        tests, diagnosed = run.column("T"), run.agent_stat("diagnosisTime")
        first = max(d for d in range(len(tests)) if tests[d] > pop.n // 2)
        now = (first + 1) * STEPS_PER_DAY
        new = (diagnosed < now) & (diagnosed >= now - STEPS_PER_DAY)
        positive = (diagnosed > 0) & (diagnosed < now) & (run.recovered_timestamp() >= now)  # not tested again before they recover
        by_test = diagnosed == first * STEPS_PER_DAY
        contacts = (np.isin(ipop.home, ipop.home[new]) & ~positive).sum()
        r.info("home probability %g: tests per day %s; on day %d tests found %d cases, whose households have %d members to test"
               % (home, tests, first, by_test.sum(), contacts))
        r.check(by_test.sum() > 20 and abs(tests[first + 1] - home * contacts) <= (0 if home == 1 else 0.1 * contacts),
                "day %d: %d tests, %g of the %d members of these households" % (first + 1, tests[first + 1], home, contacts))
    return r


def hospital_rates(wd, name, people, short, long, days=((0, 1.0),)):
    """A rates file (--otherDiseaseRates) with the same chance, mean stay and death for everybody: (chance per day, days, death)."""
    kinds = [{"name": k, "locationType": role, **{field: {"M": [v], "F": [v]} for field, v in zip(("admissionsPerDay", "meanStayDays", "deathAtEnd"), values)}}
             for k, role, values in (("short", HOSPITAL, short), ("long", LONG_STAY, long))]
    path = os.path.join(wd, name + ".json")
    with open(path, "w") as f:
        json.dump({"referencePopulation": people, "ageFrom": [0], "kinds": kinds, "preCondFactors": [1.0] * 6,
                   "dateFactors": [{"fromDay": d, "factor": x} for d, x in days]}, f)
    return path


LONG_STAY = 37


def with_wards(people, places):
    """Everybody can go to three wards for short stays and one for long stays. Nobody works there."""
    for w in ("short0", "short1", "short2", "long0"):
        places.append(dict(next(p for p in places if p["type"] == HOSPITAL), ID=w))
    for p in people:
        p["locations"] = [l for l in p["locations"] if l["typeID"] != HOSPITAL]
        p["locations"] += [{"typeID": HOSPITAL, "locID": "short%d" % k} for k in range(3)] + [{"typeID": LONG_STAY, "locID": "long0"}]


def t_hospital_wards(binary, pop, wd, base):
    r = Report("--otherDisease 1: hospitals are full from the start, a patient stays in one ward, long stays have their own")
    wards = changed_population(pop, wd, "wards", with_wards)
    # patients at the start only: no admissions from day 1
    rates = hospital_rates(wd, "wards_start", wards.n, (0.1, 5.0, 0.0), (0.05, 20.0, 0.0), ((0, 1.0), (1, 0.0)))
    run = run_pansim(binary, wards, "wards", [], wd, extra=["-k", "0", "--otherDisease", "1", "--otherDiseaseRates", rates])
    first_ward = len(json.load(open(os.path.join(wards.dir, "locations.json")))["places"]) - 4
    in_ward = run.pos >= first_ward
    in_ward &= run.pos < first_ward + 4
    start = in_ward[0]
    kind = run.pos[0] == first_ward + 3
    for what, share, expected in (("short", (start & ~kind).mean(), 0.5 / 2.5), ("long", (start & kind).mean(), 1.0 / 2.5)):
        r.info("%s stays at the start: %.3f of the people, expected %.3f" % (what, share, expected))
        r.check(abs(share - expected) < 5 * (expected * (1 - expected) / wards.n) ** 0.5, "%s stays at the start as in balance" % what)
    r.check(len(np.unique(run.pos[0][start & ~kind])) == 3, "all three wards for short stays are used")
    days = in_ward.sum(0)[start]
    same = (np.where(in_ward[:, start], run.pos[:, start], run.pos[0][start]) == run.pos[0][start]).all()
    r.check(same, "nobody changes the ward during a stay")
    r.check(all((np.diff(in_ward[:, i].astype(int)) == 1).sum() == 0 for i in np.flatnonzero(start)) and not in_ward[:, ~start].any(), "one stay each, no admission after the first day")
    r.check((days % STEPS_PER_DAY == 0).all(), "stays are whole days")
    for what, mask, mean in (("short", ~kind[start], 5.0), ("long", kind[start], 20.0)):
        left = (days[mask] == STEPS_PER_DAY).mean()
        r.check(abs(left - 1 / mean) < 5 * ((1 / mean) * (1 - 1 / mean) / mask.sum()) ** 0.5, "%s stays: %.3f leave after the first day, expected %.3f" % (what, left, 1 / mean))
    return r


def t_hospital_target(binary, pop, wd, base):
    r = Report("--totalHospitalizations: the target of each day is reached, scaled to the population, over several lines of the file")
    wards = changed_population(pop, wd, "wards_target", with_wards)
    rates = hospital_rates(wd, "wards_rates", 2 * wards.n, (0.02, 4.0, 0.0), (0.004, 10.0, 0.0))
    target = os.path.join(wd, "target.txt")
    with open(target, "w") as f:
        f.write("# people in hospital, population twice as large\n" + "600,600,600\n" + "600\n" * 4 + "900\n" * 7)
    run = run_pansim(binary, wards, "target", [], wd, extra=["-k", "0", "--otherDisease", "1", "--otherDiseaseRates", rates, "--totalHospitalizations", target])
    h = run.column("H")
    r.info("patients per day %s" % h)
    r.check(all(abs(x - 300) < 5 * 300 ** 0.5 for x in h[:7]) and all(abs(x - 450) < 5 * 450 ** 0.5 for x in h[7:]), "300, then 450 patients on every day")
    return r


def t_hospital_files(binary, pop, wd, base):
    r = Report("--otherDiseaseRates: a missing or incomplete file stops the run with a message; --otherDisease 0 needs none")
    good = json.load(open(hospital_rates(wd, "good", pop.n, (0.01, 5.0, 0.0), (0.001, 20.0, 0.0))))
    broken = {"missing": None}
    for name, change in (("age_missing", lambda x: x["kinds"][0]["deathAtEnd"]["F"].pop()), ("no_kind", lambda x: x.pop("kinds")), ("short_stay", lambda x: x["kinds"][1]["meanStayDays"].update(M=[0.5])), ("chance", lambda x: x["kinds"][0]["admissionsPerDay"].update(F=[1.5]))):
        broken[name] = json.loads(json.dumps(good))
        change(broken[name])
    for name, content in broken.items():
        path = os.path.join(wd, "rates_%s.json" % name)
        if content is not None:
            json.dump(content, open(path, "w"))
        for enabled in ("1", "0"):
            res = subprocess.run([binary, "--seed", "1", "--threads", "1", "-w", "1", "-n", "200", "-N", "50", "--otherDisease", enabled, "--otherDiseaseRates", path,
                                  "--totalHospitalizations", "/dev/null", "--closures", "inputConfigFiles/noRules.json"], cwd=REPO, capture_output=True, text=True)
            days = sum(line[:1].isdigit() for line in res.stdout.splitlines())
            if enabled == "1":
                r.check(days == 0 and bool(res.stderr.strip()), "%s: no day is simulated, message: %s" % (name, res.stderr.strip()[-150:]))
            else:
                r.check(days == 7, "%s: ignored with --otherDisease 0" % name)
    return r


def t_other_death(binary, pop, wd, base):
    r = Report("--otherDisease 1: a death from another cause keeps the COVID history (worstState), with a time of its own")
    rates = hospital_rates(wd, "deadly", pop.n, (0.03, 3.0, 0.5), (0.005, 6.0, 0.5))
    trace = os.path.join(wd, "other_death.tsv")
    run = run_pansim(binary, pop, "other_death", [], wd, weeks=6, extra=["-k", "0.003", "--otherDisease", "1", "--otherDiseaseRates", rates, "--infectionTrace", trace])
    stats = json.load(open(run.stats_file))["Statistics"]
    died = [a for a in stats if a["otherDeathTime"] is not None]
    infected = [a for a in died if a["infectedCount"] > 0]
    r.info("%d deaths from another cause, %d of people who had been infected" % (len(died), len(infected)))
    r.check(len(infected) > 50 and len(died) > len(infected) + 50, "both kinds of people occur")
    r.check(all(a["worstState"]["name"] != "D2" and a["infectionTime"] <= a["worstState"]["begin"] <= a["otherDeathTime"] for a in infected),
            "who had been infected keeps the worst state of the infection")
    r.check(all(a["worstState"]["name"] == "D2" and a["worstState"]["begin"] == a["otherDeathTime"] for a in died if a["infectedCount"] == 0), "who had not is D2 from that time")
    r.check(all(a["worstState"]["name"] != "D2" for a in stats if a["otherDeathTime"] is None), "nobody else is D2")
    with open(trace) as f:
        rows = [dict(zip(h, x.rstrip("\n").split("\t"))) for h in [next(f).rstrip("\n").split("\t")] for x in f]
    column = {int(x["agent"]): x["otherDeathTimestamp"] for x in rows}
    r.check(list(rows[0])[-1] == "otherDeathTimestamp" and column == {a["ID"]: "none" if a["otherDeathTime"] is None else str(a["otherDeathTime"]) for a in stats if a["infectedCount"] > 0},
            "--infectionTrace has the same times in its last column, none for the others")
    return r




def t_hospital_covid_wards(binary, pop, wd, base):
    r = Report("--covidHospitalType: COVID patients lie in wards of their own, others do not")

    def change(people, places):
        with_wards(people, places)
        places.append(dict(next(p for p in places if p["type"] == HOSPITAL), ID="covid0"))
        for i, p in enumerate(people):
            p["locations"].append({"typeID": COVID_WARD, "locID": "covid0"})
            p["state"] = "I5_h" if i % 10 == 0 else "S"
    wards = changed_population(pop, wd, "wards_covid", change)
    rates = hospital_rates(wd, "wards_covid_rates", wards.n, (0.02, 5.0, 0.0), (0.005, 20.0, 0.0))
    first = len(json.load(open(os.path.join(wards.dir, "locations.json")))["places"]) - 5
    ill = np.arange(wards.n) % 10 == 0
    for own in (True, False):
        run = run_pansim(binary, wards, "covid_wards_%s" % own, [], wd, weeks=1, extra=["-k", "0", "--otherDisease", "1", "--otherDiseaseRates", rates] + (["--covidHospitalType", str(COVID_WARD)] if own else []))
        day = run.pos[72]
        in_covid = day == first + 4
        in_other = (day >= first) & (day < first + 4)
        r.info("own wards %s: %d ill people, %d in the COVID ward, %d of the others in other wards" % (own, ill.sum(), in_covid.sum(), (in_other & ~ill).sum()))
        r.check((in_covid == (ill & own)).all(), "the COVID ward holds the ill and nobody else" if own else "nobody is in the COVID ward")
        r.check((in_other & ~ill).sum() > 0 and (own or in_other[ill].all()), "other patients lie in the other wards" if own else "COVID patients lie in the ordinary wards")
        start = run.pos[0]
        stay = run.pos[:, ill]
        gone = np.maximum.accumulate(stay != start[ill], axis=0)
        r.check(not own or ((stay != first + 4) == gone).all(), "a COVID patient keeps the ward until the end of the stay")
    return r


def t_infected_patients_apart(binary, pop, wd, base):
    r = Report("--infectedPatientsApart: patients with another illness who have COVID are moved to a ward for COVID patients, the others never")

    def change(people, places):
        with_wards(people, places)
        places.append(dict(next(p for p in places if p["type"] == HOSPITAL), ID="covid0"))
        for i, p in enumerate(people):
            p["locations"].append({"typeID": COVID_WARD, "locID": "covid0"})
            p["state"] = "I1" if i % 4 == 0 else "S"
    wards = changed_population(pop, wd, "wards_apart", change)
    rates = hospital_rates(wd, "wards_apart_rates", wards.n, (0.02, 5.0, 0.0), (0.005, 20.0, 0.0))
    first = len(json.load(open(os.path.join(wards.dir, "locations.json")))["places"]) - 5
    infected = np.arange(wards.n) % 4 == 0
    extra = ["-k", "0", "--otherDisease", "1", "--otherDiseaseRates", rates, "--covidHospitalType", str(COVID_WARD)]
    for apart in (True, False):
        run = run_pansim(binary, wards, "patients_apart_%s" % apart, [], wd, weeks=1, extra=extra + (["--infectedPatientsApart", "1"] if apart else []))
        ends = run.recovered_timestamp()
        noon = np.arange(72, len(run.pos), STEPS_PER_DAY)
        # patients are there all day; people who only see a doctor there go home
        days = run.pos[:len(noon) * STEPS_PER_DAY].reshape(len(noon), STEPS_PER_DAY, -1)[:, 1:]
        covid, other = (days == first + 4).all(axis=1), ((days >= first) & (days < first + 4)).all(axis=1)
        ill = infected & (noon[:, None] < ends)
        r.info("apart %s: patient-days of infected people: %d in the COVID ward, %d in other wards; of people never infected: %d and %d" %
               (apart, (covid & ill).sum(), (other & ill).sum(), covid[:, ~infected].sum(), other[:, ~infected].sum()))
        r.check(covid[:, ~infected].sum() == 0 and other[:, ~infected].sum() > 0, "patients who are not infected are never in the COVID ward")
        if apart:
            r.check((other & ill).sum() == 0 and (covid & ill).sum() > 0, "infected patients are never among the others")
            same = [(run.pos[noon[d]:noon[d] + STEPS_PER_DAY + 1, p] >= first).all() for d, p in zip(*np.nonzero(covid[:-1] & other[1:]))]
            r.check(not any(same), "nobody goes back to another ward during the same stay")
        else:
            r.check((other & ill).sum() > 0, "without the option they stay in their ward")
    res = subprocess.run([binary, "-w", "1", "--infectedPatientsApart", "1"], cwd=REPO, capture_output=True, text=True)
    r.check(res.returncode != 0 and "--covidHospitalType" in res.stderr, "the option without wards for COVID patients is an error")
    return r


def t_several_workplaces(binary, pop, wd, base):
    r = Report("several workplaces: one of them for each time at work, all alike often; people with one workplace as before")
    movers = []

    def change(people, places):
        work = [p["ID"] for p in places if p["type"] == WORK]
        for i, p in enumerate(people):
            if p["typeID"] == 6 and i % 3 == 0:
                own = place_of(p, WORK)
                extra = [w for w in work if w != own][i % 7:][:2]
                p["locations"] += [{"typeID": WORK, "locID": w} for w in extra]
                movers.append((i, [own] + extra))
    several = changed_population(pop, wd, "workplaces", change)
    index = {p["ID"]: i for i, p in enumerate(json.load(open(os.path.join(several.dir, "locations.json")))["places"])}
    run = run_pansim(binary, several, "workplaces", [], wd, extra=["-k", "0", "--otherDisease", "0"])
    counts, changes = np.zeros(3), 0
    for i, places in movers:
        ids = [index[p] for p in places]
        at = run.pos[:, i]
        work = np.isin(at, ids)
        for d in range(14):
            day = at[d * STEPS_PER_DAY:(d + 1) * STEPS_PER_DAY][work[d * STEPS_PER_DAY:(d + 1) * STEPS_PER_DAY]]
            if len(day):
                counts[ids.index(day[0])] += 1
        changes += (work[1:] & work[:-1] & (at[1:] != at[:-1])).sum()
    r.info("days at the main workplace and the two others: %s" % counts.astype(int).tolist())
    r.check((abs(counts - counts.sum() / 3) < 5 * (counts.sum() * 2 / 9) ** 0.5).all(), "each workplace as often as the others")
    r.check(changes == 0, "nobody goes from one workplace straight to another")
    one = [i for i, a in enumerate(json.load(open(os.path.join(several.dir, "agents.json")))["people"]) if a["typeID"] == 6 and i % 3]
    mine = np.array([index[place_of(json.load(open(os.path.join(several.dir, "agents.json")))["people"][i], WORK)] for i in one[:50]])
    types = np.array([p["type"] for p in json.load(open(os.path.join(several.dir, "locations.json")))["places"]])
    seen = run.pos[:, one[:50]]
    r.check((seen[types[seen] == WORK] == np.broadcast_to(mine, seen.shape)[types[seen] == WORK]).all(), "people with one workplace are only there")
    return r


def t_tests_in_quarantine(binary, pop, wd, base):
    r = Report("tests of people who are in quarantine as contacts at work: a negative one changes nothing, a positive one puts the household into quarantine")
    each, homes = 100, {"healthy": [], "infected": []}

    def change(people, places):
        for p in people:
            p["state"] = "S"
        worker = next(p for p in people if p["typeID"] == 6)
        template = dict(places[0])
        places.append(dict(template, ID="the_hospital", type=HOSPITAL, essential=1))
        places.append(dict(template, ID="the_office", type=WORK, essential=0))
        for kind, state in (("healthy", "S"), ("infected", "E"), ("infected", "I2")):
            for k in range(each):
                home = "%s home %d %s" % (kind, k, state)
                places.append(dict(template, ID=home, type=HOME, essential=0))
                pair = []
                for site, st in (("the_hospital", state), ("the_office", "S")):
                    p = dict(worker, locations=[dict(l) for l in worker["locations"]], state=st)
                    move(p, HOME, home)
                    move(p, WORK, site)
                    pair.append(len(people))
                    people.append(p)
                homes[kind].append(pair)
    qpop = changed_population(pop, wd, "tests_in_quarantine", change)
    # A PCR test that misses half of the infected. The hospital's staff is tested at the start of day 2, which finds half of the infected; all
    # others are contacts at work from day 3 to day 12. The second test, at the start of day 5, is negative for the healthy ones and finds
    # another part of the infected: their households have to stay at home until day 14.
    settings = os.path.join(wd, "half_accuracy_contacts")
    shutil.copytree(os.path.join(REPO, "inputConfigFiles", "progressions"), settings)
    path = os.path.join(settings, "transition_config.json")
    half = re.sub(r'("accuracyPCR"\s*:\s*)1(\.0)?\b', r'\g<1>0.5', open(path).read())
    with open(path, "w") as f:
        f.write(half)
    nobody = {"type": "testingProbabilities", "random": 0, "home": 0, "work": 0, "school": 0, "hospital": 1, "nursingHome": 0}
    # Only the cases of the first test have contacts at work: later ones, found by a doctor, would start further quarantines.
    contacts = {"type": "workContacts", "trigger": date_range(1, 5), "contactsPerCase": 1000, "days": 10, "otherWorkplaces": True}
    run = run_pansim(binary, qpop, "tests_in_quarantine", [dict(nobody, trigger=date_range(1, 2)), dict(nobody, trigger=date_range(4, 5)), contacts], wd, weeks=3,
                     extra=["-k", "0", "--testingRepeatDelay", "0", "--testingProbabilities", "0,0,0,0,0,0", "--otherDisease", "0", "--quarantinePolicy", "3",
                            "--workContacts", "0", "-P", path])
    diagnosed, quarantined = run.agent_stat("diagnosisTime"), run.agent_stat("daysInQuarantine")
    hospital, office = qpop.loc_ids.index("the_hospital"), qpop.loc_ids.index("the_office")

    def at_work(agents, place, first, last):  # the run begins on a Wednesday: Monday to Friday are days 5-9 and 12-16
        return np.array([(run.pos[active_steps(d, d + 1)][:, agents] == place).any(axis=0) for d in range(first, last)])
    healthy, infected = np.array(homes["healthy"]), np.array(homes["infected"])
    early, back = at_work(healthy[:, 0], hospital, 3, 13), at_work(healthy[:, 0], hospital, 13, 17)
    r.check(not early.any() and back.all(), "%d healthy contacts with a negative test on day 5: %.2f work on days 3-12, %.2f on days 13-16 (expected 0 and 1)" % (each, early.mean(), back.mean()))
    r.check(set(quarantined[healthy[:, 0]]) == {10}, "their days in quarantine: %s, expected 10" % sorted(int(x) for x in set(quarantined[healthy[:, 0]])))
    r.check(at_work(healthy[:, 1], office, 5, 10).all(), "the people they live with go to work")
    # Who recovers at the midnight of the test is not quarantined for it, like everybody else found on the day of the recovery.
    ill = ~(run.recovered_timestamp() <= 5 * STEPS_PER_DAY)
    found = infected[(diagnosed[infected[:, 0]] == 5 * STEPS_PER_DAY)]
    r.info("found ill on day 5: %d, of whom %d recovered at the same time" % (len(found), (~ill[found[:, 0]]).sum()))
    found = found[ill[found[:, 0]]]
    away = at_work(found[:, 1], office, 6, 10), at_work(found[:, 1], office, 12, 15)
    r.check(len(found) > 5 and not away[0].any() and not away[1].any(),
            "%d contacts found ill on day 5: %.2f and %.2f of the people they live with work on days 6-9 and 12-14 (expected 0)" % (len(found), away[0].mean(), away[1].mean()))
    own = quarantined[found[:, 0]]
    r.check((own >= 12).all() and (own == 12).any(), "their own days in quarantine, 3 to 14 or longer with a long illness: %s" % sorted(int(x) for x in set(own)))
    missed = infected[(diagnosed[infected[:, 0]] == 0)]
    r.check(len(missed) > 5 and not at_work(missed[:, 0], hospital, 3, 13).any(), "%d infected contacts missed twice stay at home until day 12" % len(missed))
    return r


def t_testing_care_homes(binary, pop, wd, base):
    r = Report("--testingProbabilities, last value: the staff of care homes is tested, nobody else")
    kinds = {"care home": (NURSING_HOME, 1, None), "hospital": (HOSPITAL, 1, None), "ordinary workplace": (WORK, 0, None)}
    qpop, groups = quarantine_population(pop, wd, "care_home_tests", kinds)
    staff = sum(len(s[2]) for s in groups["care home"])
    for share in (0, 0.3, 1):
        run = run_pansim(binary, qpop, "care_home_tests_%g" % share, [], wd, weeks=1, extra=["-k", "0", "--testingRepeatDelay", "0", "--otherDisease", "0", "--quarantinePolicy", "0",
                         "--testingProbabilities", "0,0,0,0,0,%g" % share])
        tests = np.array(run.column("T"))[1:]
        spread = 4 * np.sqrt(share * (1 - share) * staff * len(tests))
        r.check(abs(tests.sum() - share * staff * len(tests)) <= spread, "probability %g: tests per day %s, staff of care homes %d" % (share, tests.tolist(), staff))
    return r


def t_curfew_workers(binary, pop, wd, base):
    r = Report("curfew 20:00-05:00 (typed): exempt workers work as long as without it, also those with several workplaces")
    workers = [6, 7]

    def change(people, places):
        work = [p["ID"] for p in places if p["type"] == WORK]
        for i, p in enumerate(people):
            if p["typeID"] in workers and i % 2 == 0:
                own = place_of(p, WORK)
                p["locations"] += [{"typeID": WORK, "locID": w} for w in [w for w in work if w != own][i % 7:][:2]]
    wpop = changed_population(pop, wd, "curfew_workers", change)
    extra = ["-k", "0", "--otherDisease", "0"]
    rule = {"type": "curfew", "trigger": date_range(), "from": "20:00", "until": "05:00", "exemptAgentTypes": workers}
    free, held = (run_pansim(binary, wpop, "curfew_workers_%d" % len(rules), rules, wd, extra=extra) for rules in ([], [rule]))
    kind = np.array([p["type"] for p in json.load(open(os.path.join(wpop.dir, "locations.json")))["places"]] + [0])
    several = np.arange(wpop.n) % 2 == 0
    for name, minute_from, minute_to in (("6:00-10:00", 360, 600), ("20:00-24:00", 1200, 1440), ("the whole day", 0, 1440)):
        steps = active_steps(ACTIVE[0] + 1, ACTIVE[1], minute_from, minute_to)
        for who, agents in (("one workplace", np.isin(wpop.type, workers) & ~several), ("several workplaces", np.isin(wpop.type, workers) & several)):
            a, b = ((kind[np.minimum(x.pos[steps][:, agents], len(kind) - 1)] == WORK).sum() / 6 for x in (free, held))
            # few work in the evening, so chance is larger there
            r.check(a > 0 and abs(b / a - 1) < (0.15 if minute_from == 1200 else 0.03), "%s, %s: %.0f hours at work without the curfew, %.0f with it" % (who, name, a, b))
    return r


def t_curfew_mornings(binary, pop, wd, base):
    r = Report("curfew 20:00-05:00 (typed), nobody exempt: ordinary mornings, and home already on the first night")
    epop, types = early_population(wd)
    extra = ["-k", "0", "--otherDisease", "0"] + types
    rule = {"type": "curfew", "trigger": date_range(), "from": "20:00", "until": "05:00", "exemptAgentTypes": []}
    free, held = (run_pansim(binary, epop, "curfew_mornings_%d" % len(rules), rules, wd, extra=extra) for rules in ([], [rule]))
    same_before_activation(r, held, free)

    def away(run, steps):
        lt = epop.loc_type[run.pos[steps]]
        return (lt != HOME) & (lt != HOSPITAL) & (run.pos[steps] != epop.cemetery)
    night = active_steps(minute_from=0, minute_to=5 * 60)
    r.check(away(held, night).sum() == 0, "agent-steps away from home (not in hospital) 0:00-5:00 on days 3-9, the first night included: %d (no rules: %d)" % (away(held, night).sum(), away(free, night).sum()))
    r.check(away(held, active_steps(minute_from=20 * 60)).sum() == 0, "nobody away from home 20:00-24:00")
    early = epop.type == 8
    for name, minute_from, minute_to in (("5:00-7:00", 300, 420), ("7:00-10:00", 420, 600)):
        steps = active_steps(ACTIVE[0] + 1, ACTIVE[1], minute_from, minute_to)
        a, b = (away(x, steps)[:, early].sum() / 6 for x in (free, held))
        r.check(a > 0 and abs(b / a - 1) < 0.1, "stay-at-home agents %s: %.0f hours away from home without the curfew, %.0f with it" % (name, a, b))
    return r


def t_curfew_mixed_workplaces(binary, pop, wd, base):
    r = Report("curfew 20:00-05:00 and closed shops: exempt workers with an open and a closed workplace work in the open one, whichever is listed first")
    workers, first = [6, 7], {"open": [], "closed": []}

    def change(people, places):
        shops = [p["ID"] for p in places if p["type"] == SHOP and not p["essential"]]
        for i, p in enumerate(people):
            if p["typeID"] in workers:
                closed = {"typeID": WORK, "locID": shops[i % len(shops)]}
                at = next(k for k, l in enumerate(p["locations"]) if l["typeID"] == WORK)
                p["locations"].insert(at + i % 2, closed)
                first["open" if i % 2 else "closed"].append(i)
    wpop = changed_population(pop, wd, "curfew_mixed", change)
    extra = ["-k", "0", "--otherDisease", "0"]
    shut = {"type": "closeLocations", "trigger": date_range(), "locationTypes": [SHOP], "enforceForWorkers": True}
    rule = {"type": "curfew", "trigger": date_range(), "from": "20:00", "until": "05:00", "exemptAgentTypes": workers}
    free, held = (run_pansim(binary, wpop, "curfew_mixed_%d" % len(rules), rules, wd, extra=extra) for rules in ([shut], [shut, rule]))
    for name, minute_from, minute_to in (("20:00-24:00", 1200, 1440), ("the whole day", 0, 1440)):
        steps = active_steps(ACTIVE[0] + 1, ACTIVE[1], minute_from, minute_to)
        for order, agents in first.items():
            a, b = ((wpop.loc_type[x.pos[steps][:, agents]] == WORK).sum() / 6 for x in (free, held))
            # every day they draw one of the two at random: about 4 % of chance in the whole day, 6 % in the evening
            r.check(a > 0 and abs(b / a - 1) < (0.25 if minute_from == 1200 else 0.15), "%s workplace first, %s: %.0f hours at work without the curfew, %.0f with it" % (order, name, a, b))
    return r


def t_school_age_care(binary, pop, wd, base):
    r = Report("schoolAgeLimit: one adult stays at home with a child under 14 who may not go to school, nobody with a pupil of 14")
    steps = active_steps(5, 10)  # Monday to Friday
    extra = ["-k", "0", "--otherDisease", "0"]
    for age, stays in ((14, False), (13, True)):
        def change(people, places):
            for p in people:
                if p["typeID"] == 3:
                    p["age"] = age
        cpop = changed_population(pop, wd, "pupils_%d" % age, change)
        # PanSim chooses the first adult of 27 to 64 in the home
        carers = {}
        for i in np.flatnonzero((cpop.age > 26) & (cpop.age < 65) & np.isin(cpop.home, cpop.home[cpop.type == 3])):
            carers.setdefault(cpop.home[i], i)
        carers = [i for i in carers.values() if cpop.type[i] == 6]
        rule = {"type": "schoolAgeLimit", "trigger": date_range(), "minAgeExcluded": age}
        free, limited = (run_pansim(binary, cpop, "care_%d_%d" % (age, len(rules)), rules, wd, extra=extra) for rules in ([], [rule]))
        a, b = ((cpop.loc_type[x.pos[steps][:, carers]] == WORK).sum() / 6 for x in (free, limited))
        pupils = np.isin(cpop.loc_type[limited.pos[steps][:, cpop.type == 3]], [SCHOOL, CLASSROOM]).sum()
        r.check(pupils == 0, "limit %d: no pupil of %d at school" % (age, age))
        text = "limit %d, pupils of %d: the %d day workers first in line to stay with them work %.0f hours, without the limit %.0f" % (age, age, len(carers), b, a)
        r.check(a > 0 and (b == 0 if stays else abs(b / a - 1) < 0.05), text)
    return r


def t_hospital_age_bands(binary, pop, wd, base):
    r = Report("--variantHospAgeScaling: each of the nine values reaches exactly the ages of its band")
    first = (0, 5, 15, 30, 40, 50, 60, 70, 80)

    def change(people, places):
        for i, p in enumerate(people):
            p["age"], p["preCond"], p["state"], p["sex"] = i % 95, "0", "I1", "M"# for women a factor below 1 comes after this one
    spop = changed_population(pop, wd, "hospital_age_bands", change)
    ages = np.array([a["age"] for a in json.load(open(os.path.join(spop.dir, "meta.json")))["agents"]])
    band = np.searchsorted(first, ages, side="right") - 1
    # 0: nobody goes to hospital; a very large value: everybody with symptoms does. Two runs with opposite patterns.
    for on in (0, 1):
        row = ["1e9" if b % 2 == on else "0" for b in range(9)]
        run = run_pansim(binary, spop, "hospital_age_bands_%d" % on, [], wd, weeks=4, positions=False,
                         extra=["-k", "0", "--otherDisease", "0", "--variantHospAgeScaling", ",".join(row * 7)])
        stats = json.load(open(run.stats_file))["Statistics"]
        ill, admitted = np.zeros(spop.n, dtype=bool), np.zeros(spop.n, dtype=bool)
        for a in stats:
            state = a["worstState"]["name"]
            ill[a["ID"]], admitted[a["ID"]] = state in ("I3", "I4", "I5_h", "I6_h", "R_h", "D1"), state in ("I5_h", "I6_h", "R_h", "D1")
        for b in range(9):
            for age in {first[b], (first[b + 1] if b < 8 else 95) - 1}:
                who = ill & (ages == age)
                expected = 1.0 if b % 2 == on else 0.0
                share = admitted[who].mean() if who.any() else float("nan")
                r.check(who.sum() > 5 and share == expected, "age %d (band %d, value %s): %.3f of %d people with symptoms go to hospital" % (age, b, row[b], share, who.sum()))
            who = ill & (band == b)
            r.check(set(admitted[who]) == {b % 2 == on}, "band %d: the same for all %d people with symptoms" % (b, who.sum()))
    return r


def t_home_weights(binary, pop, wd, base):
    r = Report("--homeGuestWeight, --homeNightWeight: weights of their own for pairs with a guest and for the night, at homes only")
    OTHER_HOME, LODGING = 23, 24
    types = json.load(open(os.path.join(REPO, "inputConfigFiles", "agentTypes.json")))
    for t in types["types"]:
        if t["ID"] == 8:
            for sch in t["schedulesUnique"]:
                sch["schedule"] = [{"type": HOME, "chance": 1.0, "start": 0, "end": 10, "duration": 10}, {"type": OTHER_HOME, "chance": 1.0, "start": 10, "end": 11, "duration": 6},
                                   {"type": HOME, "chance": 1.0, "start": 16, "end": 24, "duration": 8}]
    agent_types = os.path.join(wd, "agentTypes_guests.json")
    with open(agent_types, "w") as f:
        json.dump(types, f)
    visited, lodgers = {}, set()

    def change(people, places):
        homes = [p["ID"] for p in places if p["type"] == HOME]
        for i, p in enumerate(people):
            p["state"] = "I2" if i % 12 == 0 else "S"
            if p["typeID"] == 8:
                other = homes[(homes.index(place_of(p, HOME)) + 1) % len(homes)]
                p["locations"].append({"typeID": OTHER_HOME, "locID": other})
                if i % 4 == 0:  # also sleeps there: belongs to that home and is no guest
                    p["locations"].append({"typeID": LODGING, "locID": other})
                    lodgers.add(i)
                visited[i] = other
    guests = changed_population(pop, wd, "guests", change)
    places = json.load(open(os.path.join(guests.dir, "locations.json")))["places"]
    index = {p["ID"]: i for i, p in enumerate(places)}
    visited = {i: index[v] for i, v in visited.items()}
    guest_at = lambda agent, place: agent not in lodgers and visited.get(agent) == place

    def trace(name, home=None, extra=()):
        out = os.path.join(wd, "home_weights_%s.tsv" % name)
        rules = [] if home is None else [{"type": "masks", "name": "home weight", "trigger": {"type": "always"}, "multiplier": home, "locationTypes": [HOME]}]
        run = run_pansim(binary, guests, "home_weights_" + name, rules, wd, positions=False, extra=["-k", "0.02", "--otherDisease", "0", "-A", agent_types, "--infectionTrace", out] + list(extra))
        lines = [x.split("\t") for x in open(out).read().splitlines()]
        c = {x: i for i, x in enumerate(lines[0])}
        rows = [(int(x[c["agent"]]), int(x[c["infector"]]), int(x[c["location"]]), int(x[c["locType"]]), int(x[c["timestamp"]])) for x in lines[1:] if x[c["infector"]] not in ("-1", "4294967295", "none")]
        at_home = [x for x in rows if x[3] == HOME]
        pairs = [guest_at(x[0], x[2]) or guest_at(x[1], x[2]) for x in at_home]
        r.info("%s: %d infections with a known infector, %d at homes, %d of these between a guest and another person" % (name, len(rows), len(at_home), sum(pairs)))
        return "\n".join(run.stdout.splitlines()[-15:]), rows, at_home, pairs
    plain, same = trace("plain", 0.5), trace("same", 0.5, ["--homeGuestWeight", "0.5", "--homeNightWeight", "0.5"])
    key = lambda rows: [(x[0], x[2], x[3], x[4]) for x in rows]
    r.check(plain[0] == same[0] and key(plain[1]) == key(same[1]), "with the weight the home has anyway both options change nothing")
    r.check(sum(a[1] == b[1] for a, b in zip(plain[1], same[1])) >= 0.99 * len(plain[1]), "and the same people are named as infectors")
    _, rows, home, pairs = trace("only_guests", 1e-9, ["--homeGuestWeight", "1"])
    r.check(len(home) > 20 and all(pairs), "home weight next to 0, guests 1: every infection at a home involves a guest")
    r.check(any(guest_at(x[0], x[2]) for x in home) and any(not guest_at(x[0], x[2]) for x in home), "guests are infected by the people who live there and the other way round")
    _, rows, home, pairs = trace("no_guests", 1.0, ["--homeGuestWeight", "0"])
    r.check(len(home) > 20 and not any(pairs), "guests 0: no infection at a home involves a guest")
    r.check(any(x[2] == visited.get(x[0]) or x[2] == visited.get(x[1]) for x in home), "a person who also sleeps at the visited home is no guest there")
    night = lambda x: (x[4] % STEPS_PER_DAY) * 10 >= 22 * 60 or (x[4] % STEPS_PER_DAY) * 10 < 7 * 60
    _, rows, home, pairs = trace("no_night", 1.0, ["--homeNightWeight", "0"])
    r.check(len(home) > 20 and not any(night(x) for x in home), "night weight 0: nobody is infected at a home between 22:00 and 7:00")
    _, rows, home, pairs = trace("only_night", 1e-9, ["--homeNightWeight", "1", "--homeNight", "01:00-03:00"])
    r.check(len(home) > 5 and all(60 <= (x[4] % STEPS_PER_DAY) * 10 < 180 for x in home), "other hours can be given")
    for wrong in (["--homeGuestWeight", "-1"], ["--homeNightWeight", "nan"], ["--homeNightWeight", "1", "--homeNight", "22-07"], ["--homeNightWeight", "1", "--homeNight", "07:00-07:00"], ["--homeNight", "22:00-07:00"], ["--homeGuestRole", "23"]):
        res = subprocess.run([binary, "-w", "1"] + wrong, cwd=REPO, capture_output=True, text=True)
        r.check(res.returncode != 0 and ("--home" in res.stderr + res.stdout or "nan" in wrong), "an error: " + " ".join(wrong))
    return r


TESTS = [t_curfew_midnight, t_curfew_exempt, t_curfew_workers, t_curfew_mornings, t_curfew_mixed_workplaces, t_close_work, t_close_public, t_teleworking, t_stayhome_age, t_stayhome_target_and, t_certificate,
         t_certificate_recovered, t_capacity, t_masks, t_overlap_union, t_overlap_school, t_school_age_care, t_opening_hours, t_scope_close,
         t_scope_stayhome_adherence, t_curfew_scope_adherence, t_regional_curfews, t_stayhome_unvaccinated,
         t_testing_class, t_vaccination_levels, t_vaccination_day_90, t_quarantine_places, t_work_contacts, t_staff_return, t_staff_return_new_case, t_school_quarantine, t_school_quarantine_days, t_testing_contacts, t_tests_in_quarantine, t_testing_care_homes,
         t_hospital_wards, t_hospital_target, t_hospital_files, t_other_death,
         t_hospital_covid_wards, t_infected_patients_apart, t_several_workplaces, t_hospital_age_bands, t_home_weights]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("binary")
    ap.add_argument("--only", default="")
    ap.add_argument("--gpu", action="store_true", help="binary with non-reproducible runs: skip the reproducibility checks")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--keep", default="")
    args = ap.parse_args()
    binary = os.path.abspath(args.binary)
    global GPU
    GPU = args.gpu
    wd = os.path.abspath(args.keep) if args.keep else tempfile.mkdtemp(prefix="npi_behaviour_")
    os.makedirs(wd, exist_ok=True)
    popdir = os.path.join(wd, "population")
    subprocess.run([sys.executable, os.path.join(HERE, "make_population.py"), popdir], check=True)
    pop = Population(popdir)
    base = run_pansim(binary, pop, "base", [], wd)
    tests = [t for t in TESTS if re.search(args.only, t.__name__)]
    failed = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futures = [(t, ex.submit(t, binary, pop, wd, base)) for t in tests]
        for t, fut in futures:
            try:
                rep = fut.result()
            except Exception as e:  # noqa: BLE001 - report and continue
                print("%s: ERROR %s" % (t.__name__, e))
                failed += 1
                continue
            print("%s: %s" % (t.__name__, rep.name))
            print("\n".join(rep.lines))
            failed += rep.failed
    if not args.keep:
        shutil.rmtree(wd)
    print("behaviour tests: %s" % ("all passed" if failed == 0 else "%d failed" % failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
