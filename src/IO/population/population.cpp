#include "IO/population/population.h"
#include <algorithm>
#include <cctype>
#include "customExceptions.h"

namespace population {
void NameIndex::rehash(std::size_t slots) {
    std::vector<Slot> old(slots);
    old.swap(table);
    mask = slots - 1;
    for (const Slot& s : old) {
        if (s.idx == kNone) continue;
        uint64_t p = mix(s.key) & mask;
        while (table[p].idx != kNone) p = (p + 1) & mask;
        table[p] = s;
    }
}

void NameIndex::reserve(std::size_t names, std::size_t bytes) {
    std::size_t s = 16;
    while (s < names + names / 2) s *= 2;
    if (s > table.size()) rehash(s);
    begin.reserve(names + 1);
    chars.reserve(bytes);
}

uint32_t NameIndex::add(const char* s, std::size_t n) {
    if (size() + 1 >= kNone) throw CustomErrors("Too many locations for 32-bit indexes");
    if ((size() + 1) * 3 > table.size() * 2) rehash(std::max<std::size_t>(16, table.size() * 2));
    const auto idx = static_cast<uint32_t>(size());
    const uint32_t earlier = find(s, n);
    chars.append(s, n);
    begin.push_back(chars.size());
    if (earlier != kNone) return earlier;
    Slot t;
    t.key = makeKey(s, n);
    t.idx = idx;
    uint64_t p = mix(t.key) & mask;
    while (table[p].idx != kNone) p = (p + 1) & mask;
    table[p] = t;
    return kNone;
}

namespace {
uint8_t position(std::vector<std::string>& names, const std::string& s) {
    auto it = std::find(names.begin(), names.end(), s);
    if (it == names.end()) {
        if (names.size() == 255) throw CustomErrors("Agents input file error: more than 255 different states or conditions");
        it = names.insert(names.end(), s);
    }
    return static_cast<uint8_t>(it - names.begin());
}
}// namespace

Locations flatten(const parser::Locations& in) {
    Locations l;
    const std::size_t n = in.places.size();
    l.names.reserve(n, n * 8);
    for (const auto& p : in.places) {
        std::string s = p.state;
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        const bool on = s == "ON" || s == "OPEN";
        if (!on && s != "OFF" && s != "CLOSED") throw IOLocations::WrongState(p.state);
        const uint32_t earlier = l.names.add(p.ID.data(), p.ID.size());
        if (earlier != kNone) l.duplicates.emplace_back(static_cast<uint32_t>(l.size()), earlier);
        l.type.push_back(p.type);
        l.area.push_back(p.area);
        l.capacity.push_back(p.capacity);
        l.lat.push_back(p.coordinates[0]);
        l.lon.push_back(p.coordinates[1]);
        l.infectious.push_back(static_cast<float>(p.infectious));
        l.essential.push_back(static_cast<uint8_t>(p.essential));
        l.open.push_back(on);
    }
    return l;
}

Agents flatten(parser::Agents& in, const NameIndex& names) {
    Agents a;
    for (auto& p : in.people) {
        if (p.sex.size() != 1) throw IOAgents::InvalidGender(p.sex);
        if (p.age < 0 || p.age > kMaxAge) throw IOAgents::NotDefinedAge(p.age);
        if (p.typeID < 0 || p.typeID > 65535) throw IOAgents::InvalidAgentType(p.typeID);
        if (a.lists.empty() || a.lists.back().people == 65536) a.lists.emplace_back();
        ListChunk& c = a.lists.back();
        std::sort(p.locations.begin(), p.locations.end(), [](const auto& x, const auto& y) { return x.typeID < y.typeID; });
        for (const auto& l : p.locations) {
            const uint32_t i = names.find(l.locID);
            if (i == kNone) {
                std::string& u = p.typeID == kTouristType ? a.unknownLocationOfTourist : a.unknownLocation;
                if (u.empty()) u = l.locID;
            }
            if (l.typeID < 0 || l.typeID > 255) throw CustomErrors("Agents input file error: location types must be between 0 and 255\n");
            c.location.push_back(i);
            c.type.push_back(static_cast<uint8_t>(l.typeID));
        }
        ++c.people;
        a.age.push_back(static_cast<uint16_t>(p.age));
        a.typeID.push_back(static_cast<uint16_t>(p.typeID));
        a.places.push_back(static_cast<uint16_t>(p.locations.size()));
        a.preCond.push_back(position(a.preCondNames, p.preCond));
        a.state.push_back(position(a.stateNames, p.state));
        a.diagnosed.push_back(p.diagnosed);
        a.sex.push_back(p.sex[0]);
    }
    return a;
}

void removeType(Agents& a, uint16_t typeID) {
    if (std::find(a.typeID.begin(), a.typeID.end(), typeID) == a.typeID.end()) return;
    std::size_t p = 0;
    for (ListChunk& c : a.lists) {
        std::size_t from = 0, to = 0, kept = 0;
        for (std::size_t i = 0; i < c.people; ++i, ++p) {
            const std::size_t n = a.places[p];
            if (a.typeID[p] != typeID) {
                std::copy(c.location.begin() + from, c.location.begin() + from + n, c.location.begin() + to);
                std::copy(c.type.begin() + from, c.type.begin() + from + n, c.type.begin() + to);
                to += n;
                ++kept;
            }
            from += n;
        }
        c.location.resize(to);
        c.type.resize(to);
        c.people = kept;
    }
    std::vector<uint8_t> keep(a.size());
    for (std::size_t i = 0; i < keep.size(); ++i) keep[i] = a.typeID[i] != typeID;
    auto filter = [&keep](auto& v) {
        std::size_t to = 0;
        for (std::size_t i = 0; i < keep.size(); ++i)
            if (keep[i]) v[to++] = v[i];
        v.resize(to);
    };
    filter(a.age); filter(a.typeID); filter(a.places); filter(a.preCond); filter(a.state); filter(a.diagnosed); filter(a.sex);
}
}// namespace population
