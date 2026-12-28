#!/usr/bin/env python3
"""Turns a PanSim input that counts days of the run into one with dates (INPUTS.md, "Dates").

  days_to_dates.py --day0 2020-09-01 rules.json dated.json                       typed rules; legacy rules first need closure_rules_upgrade.py
  days_to_dates.py --day0 2020-09-01 stays.json dated.json                       dateFactors of --otherDiseaseRates
  days_to_dates.py --day0 2020-09-01 totals.txt dated.txt                        --totalHospitalizations, one number per day
  days_to_dates.py --day0 2020-09-01 --first-day 96 vacc.txt dated.txt           --immunizationsPerWeek, --first-day = --immunizationStart
  days_to_dates.py --day0 2020-09-01 --first-day 200,315 boost.txt dated.txt     --boostersPerWeek, --first-day = --boosterStart

Day 0 is the first day of the run. The run with the new file needs --startDate with the same date, and gives the same result."""
import argparse
import datetime
import json
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day0", required=True, type=datetime.date.fromisoformat, help="date of day 0, YYYY-MM-DD")
    ap.add_argument("--first-day", help="vaccination files: day of the run of the first week, one per booster round")
    ap.add_argument("input")
    ap.add_argument("output")
    a = ap.parse_args()

    def date(day):
        return (a.day0 + datetime.timedelta(days=int(day))).isoformat()

    with open(a.input) as f:
        text = f.read()
    if text.lstrip().startswith("{"):
        if a.first_day:
            sys.exit("--first-day is for vaccination files")
        d = json.loads(text)
        if "rules" in d:
            for i, r in enumerate(d["rules"]):
                if "type" not in r:
                    if r.get("conditionType") == "afterDays":
                        sys.exit("rule #%d has no type: run tools/closure_rules_upgrade.py first" % i)
                    continue
                t = r["trigger"]
                if t["type"] != "dateRange":
                    continue
                if "from" in t:
                    sys.exit("rule #%d has dates already" % i)
                new = {"type": "dateRange", "from": date(t["startDay"])}
                # Longer than the calendar of PanSim and Python can write: until the end of the run
                if t["startDay"] + t["durationDays"] <= 100000:
                    new["to"] = date(t["startDay"] + t["durationDays"] - 1)
                new.update({k: v for k, v in t.items() if k.startswith("_")})
                r["trigger"] = new
        elif "dateFactors" in d:
            d["dateFactors"] = [dict(**{"from": date(x["fromDay"])}, factor=x["factor"]) for x in d["dateFactors"]]
        else:
            sys.exit("neither rules nor dateFactors in " + a.input)
        out = json.dumps(d, indent=1, ensure_ascii=False) + "\n"
    else:
        lines = [x.strip() for x in text.splitlines()]
        data = [x for x in lines if x and not x.startswith("#")]
        notes = [x for x in lines if x.startswith("#")]
        if any(":" in x for x in data):
            sys.exit(a.input + " has dates already")
        numbers = lambda x: [v.strip() for v in x.split(",") if v.strip()]
        dated = lambda v, first, step: ",".join("%s:%s" % (date(first + step * i), x) for i, x in enumerate(v))
        if a.first_day is None:
            all_days = [v for x in data for v in numbers(x)]
            new = [dated(all_days[i:i + 7], i, 1) for i in range(0, len(all_days), 7)]
        else:
            first = [int(x) for x in a.first_day.split(",")]
            # As PanSim reads them: one line of weeks, or for boosters a line of weeks and a line of shares by age for each round
            boosters = len(data) > 1 and len(numbers(data[1])) == 10 and all(0 <= float(v) <= 1 for v in numbers(data[1]))
            if boosters:
                if len(data) < 2 * len(first):
                    sys.exit("%d first days, but only %d lines" % (len(first), len(data)))
                new = [x for i, f in enumerate(first) for x in (dated(numbers(data[2 * i]), f, 7), data[2 * i + 1])]
            else:
                if len(first) != 1:
                    sys.exit("one round in the file, but %d first days" % len(first))
                new = [dated(numbers(data[0]), first[0], 7)]
        out = "\n".join(notes + new) + "\n"
    with open(a.output, "w") as f:
        f.write(out)


if __name__ == "__main__":
    main()
