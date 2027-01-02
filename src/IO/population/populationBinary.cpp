// The population in one binary file: numbers in place of names, nothing to parse, every part with a checksum.
// Little-endian. "PANSPOP1"; seven uint64: locations, agents, places in all lists, bytes of the location names, bytes of the lists of
// names (conditions, states), people per piece of the lists, pieces. Then the columns (see `columns`), then for each piece
// {uint64 first entry, entries, checksum of locations, of types}, then all places (uint32) and all their types (uint8).
// Each column is followed by its checksum. Every part starts at a multiple of 64 bytes.
#include "IO/population/population.h"
#include <fcntl.h>
#include <omp.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
#include <cstdio>
#include <exception>
#include <mutex>
#include "customExceptions.h"

namespace population {
namespace {
constexpr char kMagic[9] = "PANSPOP1";
constexpr uint64_t kPeople = 65536;
struct Header { char magic[8]; uint64_t locations, agents, entries, nameBytes, dictionaryBytes, people, pieces; };
struct Piece { uint64_t first, entries, locationSum, typeSum; };
uint64_t align(uint64_t x) { return (x + 63) & ~uint64_t(63); }

uint64_t checksum(const void* data, std::size_t n) {
    const auto* p = static_cast<const char*>(data);
    uint64_t h[4] = { 1, 2, 3, 4 };
    constexpr uint64_t m = 0x9e3779b97f4a7c15ull;
    std::size_t i = 0;
    for (; i + 32 <= n; i += 32) {
        uint64_t w[4];
        std::memcpy(w, p + i, 32);
        for (int k = 0; k < 4; ++k) { h[k] = (h[k] ^ w[k]) * m; h[k] ^= h[k] >> 29; }
    }
    for (; i < n; ++i) h[i & 3] = (h[i & 3] ^ static_cast<unsigned char>(p[i])) * m;
    uint64_t r = n;
    for (uint64_t x : h) { r = (r ^ x) * m; r ^= r >> 32; }
    return r;
}

class File {
    int fd;
    std::string name;

public:
    File(const std::string& n, bool write) : fd(write ? ::open(n.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0664) : ::open(n.c_str(), O_RDONLY)), name(n) {
        if (fd < 0) throw init::BadInputFile(n);
    }
    ~File() { if (fd >= 0) ::close(fd); }
    File(const File&) = delete;
    File& operator=(const File&) = delete;
    [[nodiscard]] uint64_t size() const { struct stat s{}; return ::fstat(fd, &s) == 0 ? s.st_size : 0; }
    void close() { const int f = fd; fd = -1; if (::close(f) != 0) throw CustomErrors("Cannot write " + name + "\n"); }
    void write(const void* d, std::size_t n, uint64_t at) const {
        const auto* p = static_cast<const char*>(d);
        while (n > 0) { const ssize_t r = ::pwrite(fd, p, n, at); if (r <= 0) throw CustomErrors("Cannot write " + name + "\n"); p += r; at += r; n -= r; }
    }
    void read(void* d, std::size_t n, uint64_t at) const {
        auto* p = static_cast<char*>(d);
        while (n > 0) { const ssize_t r = ::pread(fd, p, n, at); if (r <= 0) throw CustomErrors("Population file " + name + " is too short\n"); p += r; at += r; n -= r; }
    }
};

// every column, in the order of the file; f(pointer, bytes) for each
template<typename F> void columns(Locations& l, Agents& a, std::vector<uint16_t>& nameLength, std::string& names, std::string& dictionary, F f) {
    auto v = [&f](auto& x) { f(const_cast<void*>(static_cast<const void*>(x.data())), x.size() * sizeof(x[0])); };
    v(l.type); v(l.area); v(l.capacity); v(l.lat); v(l.lon); v(l.infectious); v(l.essential); v(l.open); v(nameLength); v(names);
    v(a.age); v(a.typeID); v(a.places); v(a.preCond); v(a.state); v(a.diagnosed); v(a.sex); v(dictionary);
}

template<typename F> void parallel(long n, F f) {
    std::exception_ptr error;
    std::mutex guard;
#pragma omp parallel for schedule(dynamic)
    for (long i = 0; i < n; ++i) {
        try { f(i); } catch (...) { std::lock_guard<std::mutex> g(guard); if (!error) error = std::current_exception(); }
    }
    if (error) std::rethrow_exception(error);
}
}// namespace

void save(const std::string& fileName, const Locations& lc, const Agents& ac) {
    if (!ac.unknownLocation.empty() || !ac.unknownLocationOfTourist.empty())
        throw IOAgents::InvalidLocationID(ac.unknownLocation.empty() ? ac.unknownLocationOfTourist : ac.unknownLocation);
    auto& l = const_cast<Locations&>(lc);// only read
    auto& a = const_cast<Agents&>(ac);
    std::vector<uint16_t> nameLength(l.size());
    for (std::size_t i = 0; i < l.size(); ++i) {
        if (l.names.length(i) > 65535) throw CustomErrors("Location name too long\n");
        nameLength[i] = static_cast<uint16_t>(l.names.length(i));
    }
    std::string names = l.names.allNames(), dictionary;
    for (const auto* d : { &a.preCondNames, &a.stateNames }) {
        dictionary.push_back(static_cast<char>(d->size()));
        for (const auto& s : *d) { dictionary.append(s); dictionary.push_back('\0'); }
    }
    Header h{};
    std::memcpy(h.magic, kMagic, 8);
    h.locations = l.size(); h.agents = a.size(); h.nameBytes = names.size(); h.dictionaryBytes = dictionary.size(); h.people = kPeople;
    h.pieces = (a.size() + kPeople - 1) / kPeople;
    // where the list of a person starts: in which chunk and at which entry
    std::vector<uint64_t> chunkPerson{ 0 }, chunkEntry{ 0 };
    for (const auto& c : a.lists) { chunkPerson.push_back(chunkPerson.back() + c.people); chunkEntry.push_back(chunkEntry.back() + c.location.size()); }
    h.entries = chunkEntry.back();
    std::vector<Piece> pieces(h.pieces);
    uint64_t e = 0;
    for (uint64_t k = 0; k < h.pieces; ++k) {
        pieces[k].first = e;
        for (uint64_t i = k * kPeople; i < std::min<uint64_t>(a.size(), (k + 1) * kPeople); ++i) e += a.places[i];
        pieces[k].entries = e - pieces[k].first;
    }
    if (e != h.entries) throw CustomErrors("The place lists do not add up\n");
    const std::string part = fileName + ".part";// a broken run leaves no file that looks whole
    File file(part, true);
    uint64_t at = 64;
    columns(l, a, nameLength, names, dictionary, [&](void* p, std::size_t n) {
        const uint64_t sum = checksum(p, n);
        file.write(p, n, at);
        file.write(&sum, 8, align(at + n));
        at = align(at + n) + 64;
    });
    const uint64_t table = at, locations = align(table + pieces.size() * sizeof(Piece)) + 64, types = align(locations + 4 * h.entries);
    parallel(static_cast<long>(h.pieces), [&](long k) {
        Piece& q = pieces[k];
        std::vector<uint32_t> loc(q.entries);
        std::vector<uint8_t> typ(q.entries);
        std::size_t c = std::upper_bound(chunkEntry.begin(), chunkEntry.end(), q.first) - chunkEntry.begin() - 1;
        for (uint64_t done = 0; done < q.entries; ++c) {
            const uint64_t from = q.first + done - chunkEntry[c], n = std::min<uint64_t>(a.lists[c].location.size() - from, q.entries - done);
            std::copy_n(a.lists[c].location.begin() + from, n, loc.begin() + done);
            std::copy_n(a.lists[c].type.begin() + from, n, typ.begin() + done);
            done += n;
        }
        q.locationSum = checksum(loc.data(), 4 * q.entries);
        q.typeSum = checksum(typ.data(), q.entries);
        file.write(loc.data(), 4 * q.entries, locations + 4 * q.first);
        file.write(typ.data(), q.entries, types + q.first);
    });
    const uint64_t sum = checksum(pieces.data(), pieces.size() * sizeof(Piece));
    file.write(pieces.data(), pieces.size() * sizeof(Piece), table);
    file.write(&sum, 8, align(table + pieces.size() * sizeof(Piece)));
    file.write(&h, sizeof h, 0);
    file.close();
    if (std::rename(part.c_str(), fileName.c_str()) != 0) throw CustomErrors("Cannot write " + fileName + "\n");
}

void load(const std::string& fileName, Locations& l, Agents& a) {
    const File file(fileName, false);
    const auto bad = [&fileName](const char* why) { return CustomErrors("Population file " + fileName + ": " + why + "\n"); };
    Header h{};
    const uint64_t size = file.size();
    if (size < sizeof h) throw bad("too short");
    file.read(&h, sizeof h, 0);
    if (std::memcmp(h.magic, kMagic, 8) != 0) throw bad("not a population file of this version");
    if (h.locations > size || h.agents > size || h.nameBytes > size || h.dictionaryBytes > size || h.entries > size / 5 || h.people != kPeople || h.pieces != (h.agents + kPeople - 1) / kPeople)
        throw bad("the header does not fit the size of the file");
    std::vector<uint16_t> nameLength(h.locations);
    std::string names(h.nameBytes, '\0'), dictionary(h.dictionaryBytes, '\0');
    for (auto* v : { &l.type, &l.area, &l.capacity }) v->resize(h.locations);
    for (auto* v : { &l.lat, &l.lon }) v->resize(h.locations);
    for (auto* v : { &l.essential, &l.open }) v->resize(h.locations);
    l.infectious.resize(h.locations);
    for (auto* v : { &a.age, &a.typeID, &a.places }) v->resize(h.agents);
    for (auto* v : { &a.preCond, &a.state, &a.diagnosed }) v->resize(h.agents);
    a.sex.resize(h.agents);
    struct Part { void* p; std::size_t n; uint64_t at; };
    std::vector<Part> parts;
    uint64_t at = 64;
    columns(l, a, nameLength, names, dictionary, [&](void* p, std::size_t n) { parts.push_back({ p, n, at }); at = align(at + n) + 64; });
    std::vector<Piece> pieces(h.pieces);
    parts.push_back({ pieces.data(), pieces.size() * sizeof(Piece), at });
    const uint64_t locations = align(at + pieces.size() * sizeof(Piece)) + 64, types = align(locations + 4 * h.entries);
    parallel(static_cast<long>(parts.size()), [&](long i) {
        uint64_t sum = 0;
        file.read(parts[i].p, parts[i].n, parts[i].at);
        file.read(&sum, 8, align(parts[i].at + parts[i].n));
        if (sum != checksum(parts[i].p, parts[i].n)) throw bad("a checksum is wrong, the file is damaged");
    });
    uint64_t e = 0;
    for (const Piece& q : pieces) { if (q.first != e || q.entries > h.entries) throw bad("the place lists do not add up"); e += q.entries; }
    if (e != h.entries) throw bad("the place lists do not add up");
    a.lists.resize(h.pieces);
    parallel(static_cast<long>(h.pieces), [&](long k) {
        const Piece& q = pieces[k];
        ListChunk& c = a.lists[k];
        const uint64_t from = k * kPeople, to = std::min<uint64_t>(h.agents, from + kPeople);
        uint64_t n = 0;
        for (uint64_t i = from; i < to; ++i) n += a.places[i];
        if (n != q.entries) throw bad("the place lists do not add up");
        c.people = to - from;
        c.location.resize(n);
        c.type.resize(n);
        file.read(c.location.data(), 4 * n, locations + 4 * q.first);
        file.read(c.type.data(), n, types + q.first);
        if (checksum(c.location.data(), 4 * n) != q.locationSum || checksum(c.type.data(), n) != q.typeSum) throw bad("a checksum is wrong, the file is damaged");
        for (uint32_t x : c.location) if (x >= h.locations) throw bad("a place that does not exist");
    });
    l.names.reserve(h.locations, h.nameBytes);
    uint64_t b = 0;
    for (uint64_t i = 0; i < h.locations; ++i) {
        if (b + nameLength[i] > names.size()) throw bad("the location names do not add up");
        const uint32_t earlier = l.names.add(names.data() + b, nameLength[i]);
        if (earlier != kNone) l.duplicates.emplace_back(static_cast<uint32_t>(i), earlier);
        b += nameLength[i];
    }
    const char *p = dictionary.data(), *end = p + dictionary.size();
    for (auto* d : { &a.preCondNames, &a.stateNames }) {
        if (p == end) throw bad("the names of the states are missing");
        for (int n = static_cast<unsigned char>(*p++); n > 0; --n) {
            const char* z = std::find(p, end, '\0');
            if (z == end) throw bad("the names of the states are missing");
            d->emplace_back(p, z);
            p = z + 1;
        }
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a.preCond[i] >= a.preCondNames.size() || a.state[i] >= a.stateNames.size()) throw bad("a state or condition without a name");
        if (a.age[i] > kMaxAge) throw bad("an age PanSim cannot simulate");
        if (a.sex[i] != 'M' && a.sex[i] != 'F') throw bad("a sex that is neither M nor F");
    }
}
}// namespace population
