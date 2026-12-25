#pragma once
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "agentsFormat.h"
#include "locationsFormat.h"

// The population as flat arrays: what the simulation needs, without a text object per person and place.
namespace population {
constexpr uint32_t kNone = std::numeric_limits<uint32_t>::max();

// Location name -> index (first location with that name). One flat table instead of a tree of strings.
class NameIndex {
    struct Slot {
        uint64_t key;
        uint32_t idx = kNone;
    };
    std::vector<Slot> table;
    std::string chars;
    std::vector<uint64_t> begin{ 0 };
    uint64_t mask = 0;

    static uint64_t mix(uint64_t x) {
        x ^= x >> 32; x *= 0xd6e8feb86659fd93ull; x ^= x >> 32; x *= 0xd6e8feb86659fd93ull; return x ^ (x >> 32);
    }
    // names of at most 7 characters are their own key; longer ones a hash, compared with the stored name
    static uint64_t makeKey(const char* s, std::size_t n) {
        if (n <= 7) {
            uint64_t k = 0;
            std::memcpy(&k, s, n);
            return k | (uint64_t(n) << 56);
        }
        uint64_t h = n;
        for (std::size_t i = 0; i < n; i += 8) {
            uint64_t w = 0;
            std::memcpy(&w, s + i, n - i < 8 ? n - i : 8);
            h = mix(h ^ w) + 0x9e3779b97f4a7c15ull;
        }
        return h | (0xffull << 56);
    }
    void rehash(std::size_t slots);

public:
    void reserve(std::size_t names, std::size_t bytes);
    // appends a name; returns the index of the earlier location with the same name, or kNone
    uint32_t add(const char* s, std::size_t n);
    [[nodiscard]] uint32_t find(const char* s, std::size_t n) const {
        if (table.empty()) return kNone;
        const uint64_t k = makeKey(s, n);
        for (uint64_t p = mix(k) & mask;; p = (p + 1) & mask) {
            const Slot& t = table[p];
            if (t.idx == kNone) return kNone;
            if (t.key == k && (n <= 7 || (length(t.idx) == n && std::memcmp(data(t.idx), s, n) == 0))) return t.idx;
        }
    }
    [[nodiscard]] uint32_t find(const std::string& s) const { return find(s.data(), s.size()); }
    [[nodiscard]] std::size_t size() const { return begin.size() - 1; }
    [[nodiscard]] const char* data(std::size_t i) const { return chars.data() + begin[i]; }
    [[nodiscard]] std::size_t length(std::size_t i) const { return begin[i + 1] - begin[i]; }
    [[nodiscard]] std::string name(std::size_t i) const { return { data(i), length(i) }; }
    [[nodiscard]] const std::string& allNames() const { return chars; }
};

struct Locations {
    std::vector<uint32_t> type, area, capacity;
    std::vector<double> lat, lon;
    std::vector<float> infectious;
    std::vector<uint8_t> essential, open;
    NameIndex names;
    std::vector<std::pair<uint32_t, uint32_t>> duplicates;// (location, earlier location with the same name)
    [[nodiscard]] std::size_t size() const { return type.size(); }
};

// The place lists of some consecutive people, one after the other, sorted by type within a person.
struct ListChunk {
    std::size_t people = 0;
    std::vector<uint32_t> location;
    std::vector<uint8_t> type;
};

struct Agents {
    std::vector<uint16_t> age, typeID, places;// places: length of the person's list
    std::vector<uint8_t> preCond, state, diagnosed;// preCond, state: position in the lists of names
    std::vector<char> sex;
    std::vector<std::string> preCondNames, stateNames;
    std::vector<ListChunk> lists;
    std::string unknownLocation, unknownLocationOfTourist;// first name that is not among the locations
    [[nodiscard]] std::size_t size() const { return age.size(); }
};

constexpr uint16_t kTouristType = 9;
// BasicAgentMeta keeps the age in one byte, so anything above this cannot be simulated.
// Refusing it here keeps --savePopulation from writing a file PanSim would later reject.
constexpr int kMaxAge = 255;

Locations readLocations(const std::string& fileName);// JSON, in parallel, in pieces
Agents readAgents(const std::string& fileName, const NameIndex& names);
Locations flatten(const parser::Locations& in);
Agents flatten(parser::Agents& in, const NameIndex& names);// the lists are sorted in place
void removeType(Agents& a, uint16_t typeID);

void save(const std::string& fileName, const Locations& l, const Agents& a);// binary, the same bytes for any number of threads
void load(const std::string& fileName, Locations& l, Agents& a);
}// namespace population
