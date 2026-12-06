#!/usr/bin/env python3
"""Build a small synthetic population with known attributes for the intervention behaviour tests.

    python3 make_population.py OUT_DIR [--agents 3000] [--seed 7]

Writes OUT_DIR/agents.json and OUT_DIR/locations.json in PanSim's input format, and OUT_DIR/meta.json with,
per agent (in file order, which is PanSim's agent index): age, agent type ID, precondition, home location
index; per location (in file order, PanSim's location index): type and essential flag.

Every agent gets a home (type 2), a public space (type 1), and one location of each type its agent type's
schedules use (inputConfigFiles/agentTypes.json). Pupils get a school and one of its classrooms. 30% of
workplaces (type 4) are essential, as are hospitals (12) and doctors (14); 10% of shops (7, 8). Ages follow
the agent type, so that every test target exists: agents aged 65 and over are in the stay-at-home type (8).
"""
import argparse
import json
import os
import random

AGE_RANGE = {1: (0, 2), 2: (3, 6), 3: (7, 14), 4: (15, 18), 5: (19, 25), 6: (20, 64), 7: (20, 64), 8: (20, 95), 9: (18, 80)}
# No tourists (type 9): their schedule uses location type 15, which inputConfigFiles/locationTypes.json does not
# define, and PanSim then drops the agent without a warning.
TYPE_SHARE = {1: 0.03, 2: 0.04, 3: 0.08, 4: 0.06, 5: 0.04, 6: 0.38, 7: 0.07, 8: 0.30}
PRECOND_SHARE = [("0", 0.79), ("1", 0.07), ("2", 0.07), ("3", 0.05), ("4", 0.02)]
AGENTS_PER_LOCATION = {4: 15, 5: 60, 6: 250, 7: 40, 8: 40, 9: 150, 10: 120, 12: 400, 14: 150, 15: 100, 22: 300, 44: 300, 1: 200}
ESSENTIAL_SHARE = {4: 0.3, 7: 0.1, 8: 0.1, 12: 1.0, 14: 1.0}


def pick(rng, pairs):
    r, acc = rng.random(), 0.0
    for value, p in pairs:
        acc += p
        if r < acc:
            return value
    return pairs[-1][0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--agents", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--agent-types", default=os.path.join(os.path.dirname(__file__), "..", "..", "..", "inputConfigFiles", "agentTypes.json"))
    args = ap.parse_args()
    rng = random.Random(args.seed)

    schedule_types = {}
    for t in json.load(open(args.agent_types))["types"]:
        types = {e["type"] for s in t["schedulesUnique"] for e in s["schedule"]}
        schedule_types[t["ID"]] = types | {1, 2}

    n = args.agents
    agent_types = [pick(rng, sorted(TYPE_SHARE.items())) for _ in range(n)]

    places, meta_locs = [], []

    def add_place(loc_id, loc_type, essential):
        places.append({"ID": loc_id, "type": loc_type, "essential": int(essential), "coordinates": [0.0, 0.0],
                       "infectious": 1.0, "area": 100, "state": "ON", "capacity": 100, "ageInter": [0, 100]})
        meta_locs.append({"type": loc_type, "essential": int(essential)})
        return len(places) - 1

    # Homes: households of 1-5 agents in file order.
    home_of = [0] * n
    i = 0
    while i < n:
        size = rng.randint(1, 5)
        h = add_place("home%d" % len(places), 2, 0)
        for k in range(i, min(n, i + size)):
            home_of[k] = h
        i += size

    # Pools of the other types, sized by how many agents use them.
    users = {}
    for t in agent_types:
        for lt in schedule_types[t]:
            users[lt] = users.get(lt, 0) + 1
    pools = {}
    for lt in sorted(users):
        if lt in (2, 3, 33):
            continue
        count = max(3, users[lt] // AGENTS_PER_LOCATION.get(lt, 80))
        share = ESSENTIAL_SHARE.get(lt, 0.0)
        ess = [k < round(count * share) for k in range(count)]
        rng.shuffle(ess)
        pools[lt] = [add_place("t%d_%d" % (lt, k), lt, ess[k]) for k in range(count)]
    # Schools with classrooms ("<class>_<school>" naming links a classroom to its school).
    pupils = sum(1 for t in agent_types if 3 in schedule_types[t])
    schools = []
    for k in range(max(2, pupils // 120)):
        sid = "school%d" % k
        s = add_place(sid, 3, 0)
        classes = [add_place("c%d_%s" % (c, sid), 33, 0) for c in range(4)]
        schools.append((s, classes))

    people, meta_agents = [], []
    for a in range(n):
        t = agent_types[a]
        lo, hi = AGE_RANGE[t]
        age = rng.randint(lo, hi)
        precond = pick(rng, PRECOND_SHARE)
        locs = [{"typeID": 2, "locID": places[home_of[a]]["ID"]}]
        for lt in sorted(schedule_types[t]):
            if lt == 2 or lt == 33:
                continue
            if lt == 3:
                s, classes = schools[rng.randrange(len(schools))]
                locs.append({"typeID": 3, "locID": places[s]["ID"]})
                if 33 in schedule_types[t]:
                    locs.append({"typeID": 33, "locID": places[rng.choice(classes)]["ID"]})
                continue
            locs.append({"typeID": lt, "locID": places[rng.choice(pools[lt])]["ID"]})
        state = "I1" if rng.random() < 0.01 else "S"
        people.append({"age": age, "sex": rng.choice("MF"), "preCond": precond, "state": state, "typeID": t, "locations": locs})
        meta_agents.append({"age": age, "type": t, "precond": int(precond), "home": home_of[a]})

    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "agents.json"), "w") as f:
        json.dump({"people": people}, f)
    with open(os.path.join(args.out, "locations.json"), "w") as f:
        json.dump({"places": places}, f)
    with open(os.path.join(args.out, "meta.json"), "w") as f:
        json.dump({"agents": meta_agents, "locations": meta_locs}, f)
    print("population: %d agents, %d locations -> %s" % (n, len(places), args.out))


if __name__ == "__main__":
    main()
