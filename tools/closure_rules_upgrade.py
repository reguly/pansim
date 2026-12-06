#!/usr/bin/env python3
"""Rewrite a legacy PanSim closure-rule file in the typed format (docs/INTERVENTIONS.md).

    python3 tools/closure_rules_upgrade.py OLD.json NEW.json [--strict] [--work-type 4]

Every legacy rule becomes the typed rule that reproduces it exactly:
  - numbers are converted as PanSim converts the legacy "parameter" string (6 significant digits, then
    std::stod / std::stoi), so the typed file gives bit-identical results;
  - closures that list the work location type get "enforceForWorkers": false (legacy closures never kept
    workers home);
  - quarantinePolicy and testingProbabilities get "revertOnEnd": false (legacy rules never reverted).

Typed rules combine overlapping rules of one kind (most restrictive wins), while legacy rules switch a global
state on their own start and end, so the last switch wins. The two agree unless rules of one kind overlap, or one
ends on the day another starts and is listed after it. Curfews whose window lies inside one day (00:00-05:00)
also differ: the legacy curfew confines agents all day. The script lists every such case on stderr; with --strict
it then exits with status 3 and writes nothing. Rules triggered by epidemic state cannot be checked in advance
and are reported when two of one kind exist.

Rules already in the typed format are copied unchanged. Unknown members starting with "_" are kept.
Exit status: 0 converted, 2 the input cannot be converted, 3 (--strict) the typed file could behave differently.
"""
import argparse
import json
import math
import re
import sys

LEGACY_KINDS = {
    "Masks": "masksLegacy",
    "Curfew": "curfew",
    "HolidayMode": "holidayMode",
    "QuarantineImmune": "quarantineImmune",
    "LockdownNonvacc": "lockdownNonImmune",
    "QuarantinePolicy": "quarantinePolicy",
    "SchoolAgeRestriction": "schoolAgeLimit",
    "ExposeToMutation": "seedVariant",
    "ReduceMovement": "reduceMovement",
    "TestingProb": "testingProbabilities",
}
TESTING_FIELDS = ["random", "home", "work", "school", "hospital", "nursingHome"]
# Kinds whose typed state is recomputed from all active rules (seedVariant and masksLegacy act per rule).
COMBINED_KINDS = {"closeLocations", "curfew", "holidayMode", "quarantineImmune", "lockdownNonImmune",
                  "quarantinePolicy", "schoolAgeLimit", "reduceMovement", "testingProbabilities"}


class ConversionError(Exception):
    pass


def legacy_string(value):
    """The string PanSim's reader makes of a legacy string member (JSONDecoder: ostream << double)."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return "%g" % float(value)
    if isinstance(value, str):
        return value
    raise ConversionError("expected a string or a number, got %r" % (value,))


def cpp_stod(text):
    """std::stod: longest valid floating-point prefix after leading whitespace."""
    m = re.match(r"\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)", text)
    if not m:
        raise ConversionError("std::stod would fail on %r" % text)
    return float(m.group(1))


def cpp_stoi(text):
    """std::stoi: longest valid integer prefix after leading whitespace."""
    m = re.match(r"\s*([+-]?\d+)", text)
    if not m:
        raise ConversionError("std::stoi would fail on %r" % text)
    return int(m.group(1))


def json_number(x):
    """An int when integral (so typed integer members accept it), a float otherwise."""
    if isinstance(x, float) and x.is_integer() and abs(x) < 2**53:
        return int(x)
    return x


def active_days(rule):
    """[first, last+1) days of an afterDays legacy rule, or None for epidemic-state triggers."""
    if rule["conditionType"] != "afterDays":
        return None
    t, o = float(rule["threshold"]), int(rule["openAfter"])
    return max(0, math.ceil(t)), math.ceil(t + o)


def convert_trigger(rule):
    ct = rule["conditionType"]
    if ct == "afterDays":
        if int(rule["closeAfter"]) >= 0 or int(rule["openAfter"]) <= 0:
            raise ConversionError("afterDays needs closeAfter -1 and openAfter > 0")
        start, end = active_days(rule)
        if end <= start:
            raise ConversionError("rule is never active (threshold %r, openAfter %r)" % (rule["threshold"], rule["openAfter"]))
        return {"type": "dateRange", "startDay": start, "durationDays": end - start}
    if ct in ("hospitalizedFraction", "newDeadFraction"):
        on, off = float(rule["threshold"]), float(rule.get("threshold2", 0.0))
        if off > on:
            raise ConversionError("threshold2 (%r) above threshold (%r) cannot be expressed" % (off, on))
        return {"type": ct, "on": json_number(on), "onAfterDays": int(rule["closeAfter"]),
                "off": json_number(off), "offAfterDays": int(rule["openAfter"])}
    raise ConversionError("unknown conditionType %r" % ct)


def convert_rule(rule, work_type):
    name = legacy_string(rule["name"])
    kind = LEGACY_KINDS.get(name, "closeLocations")
    param = legacy_string(rule.get("parameter", ""))
    out = {"type": kind, "name": name, "trigger": convert_trigger(rule)}
    for k, v in rule.items():
        if k.startswith("_"):
            out[k] = v
    if kind == "closeLocations":
        types = [int(t) for t in rule.get("locationTypesToClose", [])]
        if len(types) >= 10:
            raise ConversionError("legacy closures accept at most 9 location types")
        if not types:
            raise ConversionError("closure without locationTypesToClose")
        out["locationTypes"] = types
        if work_type in types:
            out["enforceForWorkers"] = False
    elif kind == "masksLegacy":
        out["multiplier"] = json_number(cpp_stod(param))
    elif kind == "curfew":
        if len(param) != 9:
            raise ConversionError("curfew parameter %r must be 'HHMM-HHMM'" % param)
        out["from"] = "%s:%s" % (param[0:2], param[2:4])
        out["until"] = "%s:%s" % (param[5:7], param[7:9])
    elif kind == "quarantinePolicy":
        out["level"] = cpp_stoi(param)
        out["revertOnEnd"] = False
    elif kind == "schoolAgeLimit":
        out["minAgeExcluded"] = cpp_stoi(param)
    elif kind == "seedVariant":
        out["fraction"] = json_number(cpp_stod(param))
        out["variant"] = int(float(rule.get("threshold2", 0.0)))  # C++ double -> int truncates toward zero
    elif kind == "reduceMovement":
        out["fraction"] = json_number(cpp_stod(param))
    elif kind == "testingProbabilities":
        values = [cpp_stod(v) for v in param.split(",")]
        if len(values) != 6:
            raise ConversionError("TestingProb with %d values: the typed rule needs all six" % len(values))
        for f, v in zip(TESTING_FIELDS, values):
            out[f] = json_number(v)
        out["revertOnEnd"] = False
    return out


def order_differences(legacy_rules, typed_rules):
    """Pairs of legacy rules of one combined kind whose result depends on legacy switching order."""
    notes = []
    for i, a in enumerate(legacy_rules):
        ka = typed_rules[i]["type"]
        if ka not in COMBINED_KINDS:
            continue
        for j in range(i + 1, len(legacy_rules)):
            b = legacy_rules[j]
            if typed_rules[j]["type"] != ka:
                continue
            if ka == "closeLocations" and not set(typed_rules[i]["locationTypes"]) & set(typed_rules[j]["locationTypes"]):
                continue
            da, db = active_days(a), active_days(b)
            label = "rules #%d (%s) and #%d (%s), %s" % (i, typed_rules[i]["name"], j, typed_rules[j]["name"], ka)
            if da is None or db is None:
                notes.append(label + ": triggered by epidemic state; cannot check overlap in advance")
                continue
            if da[0] < db[1] and db[0] < da[1]:
                notes.append(label + ": active on the same days (days %d-%d and %d-%d)" % (da[0], da[1] - 1, db[0], db[1] - 1))
            elif db[1] == da[0]:
                # b ends the day a starts; legacy processes a (on) before b (off), so b's switch-off wins
                notes.append(label + ": #%d ends on day %d when #%d starts, and is listed after it" % (j, da[0], i))
    return notes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--strict", action="store_true", help="fail (status 3) if the typed file could behave differently")
    ap.add_argument("--work-type", type=int, default=4, help="id of the work location type (default 4)")
    args = ap.parse_args()

    with open(args.input) as f:
        data = json.load(f)
    out_rules, legacy_in, typed_out = [], [], []
    for idx, rule in enumerate(data.get("rules", [])):
        if "type" in rule:
            out_rules.append(rule)
            continue
        try:
            typed = convert_rule(rule, args.work_type)
        except (ConversionError, KeyError, ValueError) as e:
            print("%s: rule #%d (%s): %s" % (args.input, idx, rule.get("name"), e), file=sys.stderr)
            return 2
        out_rules.append(typed)
        legacy_in.append(rule)
        typed_out.append(typed)

    notes = order_differences(legacy_in, typed_out)
    for i, t in enumerate(typed_out):
        if t["type"] == "curfew" and t["from"] < t["until"]:
            notes.append("rule %s, curfew %s-%s: the window lies inside one day; the legacy curfew confines agents for the "
                         "whole day, the typed curfew only from %s to %s" % (t["name"], t["from"], t["until"], t["from"], t["until"]))
    for n in notes:
        print("%s: %s" % (args.input, n), file=sys.stderr)
    if notes and args.strict:
        return 3

    result = {k: v for k, v in data.items() if k != "rules"}
    result["rules"] = out_rules
    with open(args.output, "w") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
