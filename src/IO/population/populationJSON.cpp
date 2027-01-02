// Today's agents.json and locations.json, read in pieces by all threads. Any valid JSON with the same members is accepted; the
// order of members and the layout do not matter. Only one window of the text is in memory at a time.
#include "IO/population/population.h"
#include <fcntl.h>
#include <omp.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <exception>
#include <mutex>
#include <sstream>
#include "customExceptions.h"
#include "JSONDecoder.h"
#include "rapidjson/error/en.h"
#include "rapidjson/reader.h"

namespace population {
namespace {
using rapidjson::SizeType;

struct File {
    int fd;
    std::size_t size = 0;
    explicit File(const std::string& name) : fd(::open(name.c_str(), O_RDONLY)) {
        struct stat s{};
        if (fd < 0 || ::fstat(fd, &s) != 0) throw init::BadInputFile(name);
        size = s.st_size;
    }
    ~File() { if (fd >= 0) ::close(fd); }
    File(const File&) = delete;
    File& operator=(const File&) = delete;
    void read(char* to, std::size_t n, std::size_t from) const {
        while (n > 0) {
            const ssize_t r = ::pread(fd, to, n, from);
            if (r <= 0) throw CustomErrors("Cannot read the input file at byte " + std::to_string(from) + "\n");
            to += r; from += r; n -= r;
        }
    }
};

// Position in JSON text: inside a string or not, and how many brackets are open.
struct Cursor {
    bool text = false;
    int depth = 0;
};

// A block of text can start inside a string, and that is not known before the blocks in front of it are read. Outside and inside
// swap at every quote, so one pass counts the brackets for both cases.
struct Effect {
    int depth[2] = { 0, 0 };// change if the block starts outside / inside a string
    bool swap = false;
};

Effect effect(const char* p, const char* e) {
    Effect r;
    int q = 0;
    for (; p < e; ++p) {
        switch (*p) {
        case '"': q ^= 1; break;
        case '\\': ++p; break;
        case '{': case '[': ++r.depth[q]; break;
        case '}': case ']': --r.depth[q]; break;
        default: break;
        }
    }
    r.swap = q;
    return r;
}

// first '{' that opens a member of the array (depth 2), or the ']' that closes the array; e if neither is in the block
const char* firstObject(const char* p, const char* e, Cursor c) {
    for (; p < e; ++p) {
        if (c.text) {
            if (*p == '\\') ++p;
            else if (*p == '"') c.text = false;
            continue;
        }
        switch (*p) {
        case '"': c.text = true; break;
        case '{': case '[':
            if (c.depth == 2) return p;
            ++c.depth;
            break;
        case '}': case ']':
            if (c.depth == 2) return p;
            --c.depth;
            break;
        default: break;
        }
    }
    return e;
}

// just behind the last object that ends in the block, or null; closed: the array ended in the block
const char* lastEnd(const char* p, const char* e, Cursor c, bool& closed) {
    const char* last = nullptr;
    closed = false;
    for (; p < e; ++p) {
        if (c.text) {
            if (*p == '\\') ++p;
            else if (*p == '"') c.text = false;
            continue;
        }
        switch (*p) {
        case '"': c.text = true; break;
        case '{': case '[': ++c.depth; break;
        case '}': case ']':
            if (--c.depth == 2) last = p + 1;
            if (c.depth == 1) { closed = true; return p; }
            break;
        default: break;
        }
    }
    return last;
}

// behind the '[' of the member `key` of the root object, or null
const char* arrayStart(const char* p, const char* e, const char* key) {
    const std::size_t n = std::strlen(key);
    int depth = 0;
    for (; p < e; ++p) {
        if (*p == '"') {
            const char* s = ++p;
            while (p < e && *p != '"') p += *p == '\\' ? 2 : 1;
            if (p >= e) return nullptr;
            if (depth == 1 && std::size_t(p - s) == n && std::memcmp(s, key, n) == 0) {
                const char* q = p + 1;
                while (q < e && std::isspace(static_cast<unsigned char>(*q))) ++q;
                if (q < e && *q == ':') {
                    ++q;
                    while (q < e && std::isspace(static_cast<unsigned char>(*q))) ++q;
                    return q < e && *q == '[' ? q + 1 : nullptr;
                }
            }
        } else if (*p == '{' || *p == '[') {
            ++depth;
        } else if (*p == '}' || *p == ']') {
            --depth;
        }
    }
    return nullptr;
}

struct FreeDeleter { void operator()(char* p) const { std::free(p); } };

// Calls the handler for every object of the array `key`, in parallel. pieces: one output per block, in the order of the file.
template<typename Handler, typename Piece, typename Make>
void forEachObject(const std::string& fileName, const char* key, std::vector<Piece>& pieces, Make make) {
    const File file(fileName);
    const int threads = omp_get_max_threads();
    constexpr std::size_t kBlock = std::size_t(8) << 20, kLongest = std::size_t(64) << 20;
    const std::size_t window = std::min(file.size, kBlock * 2 * threads);
    std::unique_ptr<char, FreeDeleter> buffer(static_cast<char*>(std::malloc(window + kLongest + 1)));
    if (!buffer) throw std::bad_alloc();
    char* const b = buffer.get();
    std::size_t kept = 0, done = 0;// text kept from the last window; bytes of the file read so far
    bool first = true, closed = false;
    while (!closed) {
        const std::size_t fresh = std::min(window, file.size - done), n = kept + fresh;
        if (fresh == 0) throw CustomErrors("JSON parse error in " + fileName + ": the array '" + key + "' does not end\n");
        std::exception_ptr error;
        std::mutex guard;
        auto keep = [&error, &guard]() { std::lock_guard<std::mutex> g(guard); if (!error) error = std::current_exception(); };
        const auto parts = static_cast<long>((fresh + kBlock - 1) / kBlock);
#pragma omp parallel for schedule(dynamic)
        for (long i = 0; i < parts; ++i) {
            try {
                const std::size_t at = i * kBlock;
                file.read(b + kept + at, std::min(kBlock, fresh - at), done + at);
            } catch (...) { keep(); }
        }
        if (error) std::rethrow_exception(error);
        b[n] = '\0';
        const std::size_t fileOffset = done - kept;// of b[0]
        done += fresh;
        std::size_t start = 0;
        if (first) {
            const char* s = arrayStart(b, b + n, key);
            if (s == nullptr) throw CustomErrors("JSON parse error in " + fileName + ": no array '" + key + "' at the start\n");
            start = s - b;
            first = false;
        }
        const auto blocks = static_cast<long>(std::max<std::size_t>(1, (n - start) / kBlock));
        std::vector<std::size_t> edge(blocks + 1, n);
        edge[0] = start;
        for (long k = 1; k < blocks; ++k) {
            std::size_t x = std::max(edge[k - 1], start + (n - start) / blocks * k);
            while (x < n && b[x - 1] == '\\') ++x;// never between a backslash and what it protects
            edge[k] = x;
        }
        std::vector<Effect> eff(blocks);
#pragma omp parallel for schedule(dynamic)
        for (long k = 0; k < blocks; ++k) eff[k] = effect(b + edge[k], b + edge[k + 1]);
        std::vector<Cursor> at(blocks);
        at[0].depth = 2;
        for (long k = 1; k < blocks; ++k) {
            at[k].depth = at[k - 1].depth + eff[k - 1].depth[at[k - 1].text];
            at[k].text = at[k - 1].text != eff[k - 1].swap;
        }
        // where the whole objects of this window end
        const char* limit = nullptr;
        long lastBlock = blocks;
        for (long k = 0; k < blocks; ++k) {// the array may end before the window does
            Cursor after{ at[k].text != eff[k].swap, at[k].depth + eff[k].depth[at[k].text] };
            if (after.depth < 2) { lastBlock = k + 1; break; }
        }
        for (long k = lastBlock - 1; k >= 0 && limit == nullptr && !closed; --k) limit = lastEnd(b + edge[k], b + edge[k + 1], at[k], closed);
        if (limit == nullptr) {
            if (n - start > kLongest || done == file.size) throw CustomErrors("JSON parse error in " + fileName + ": an entry of '" + key + "' does not end or is too long\n");
            limit = b + start;
        }
        std::vector<const char*> from(lastBlock);
#pragma omp parallel for schedule(dynamic)
        for (long k = 0; k < lastBlock; ++k) from[k] = firstObject(b + edge[k], b + edge[k + 1], at[k]);
        const std::size_t base = pieces.size();
        pieces.resize(base + lastBlock);
#pragma omp parallel
        {
            rapidjson::Reader reader;
#pragma omp for schedule(dynamic)
            for (long k = 0; k < lastBlock; ++k) {
                try {
                    char* p = b + (from[k] - b);
                    const char* const end = std::min<const char*>(b + edge[k + 1], limit);
                    if (p >= end || *p != '{') {
                        if (p < end && *p != ']') throw CustomErrors("JSON parse error in " + fileName + ": '" + key + "' must hold objects\n");
                        continue;
                    }
                    Handler h = make(pieces[base + k], std::size_t(end - p));
                    while (p < end) {
                        rapidjson::InsituStringStream s(p);
                        reader.Parse<rapidjson::kParseInsituFlag | rapidjson::kParseStopWhenDoneFlag>(s, h);
                        if (reader.HasParseError())
                            throw CustomErrors("JSON parse error in " + fileName + " at byte " + std::to_string(fileOffset + (p - b) + reader.GetErrorOffset())
                                               + ": " + (h.problem.empty() ? std::string(rapidjson::GetParseError_En(reader.GetParseErrorCode())) : h.problem) + "\n");
                        p += s.Tell();
                        while (p < limit && (*p == ',' || std::isspace(static_cast<unsigned char>(*p)))) ++p;
                        if (*p == ']') break;
                    }
                } catch (...) { keep(); }
            }
        }
        if (error) std::rethrow_exception(error);
        kept = b + n - limit;
        if (!closed) {
            if (kept > kLongest) throw CustomErrors("JSON parse error in " + fileName + ": an entry of '" + key + "' is too long\n");
            std::memmove(b, limit, kept);
        }
    }
}

// What both handlers share: which member is being read, and numbers in place of texts and the other way round as in JSONDecoder.h
template<typename Derived>
struct Handler {
    std::string problem;
    int depth = 0, field = 0;
    Derived& self() { return static_cast<Derived&>(*this); }
    bool fail(const char* why) { problem = why; return false; }
    bool Null() { return field == 0 || fail("null is not a valid value"); }
    bool Bool(bool v) { return self().number(v); }
    bool Int(int v) { return integer(v); }
    bool Uint(unsigned v) { return integer(v); }
    bool Int64(int64_t v) { return integer(v); }
    bool Uint64(uint64_t v) { return integer(v); }
    template<typename I> bool integer(I v) {
        if (!self().wantsText()) return self().number(static_cast<double>(v));
        const std::string s = std::to_string(v);
        return self().text(s.data(), s.size());
    }
    bool Double(double v) {
        if (!self().wantsText()) return self().number(v);
        std::ostringstream ss;
        ss << v;
        const std::string s = ss.str();
        return self().text(s.data(), s.size());
    }
    bool RawNumber(const char*, SizeType, bool) { return false; }
    bool String(const char* s, SizeType n, bool) { return field == 0 || (self().wantsText() ? self().text(s, n) : fail("text where a number is needed")); }
};

struct LocationPiece {
    Locations l;// without the names' index
    std::string chars;
    std::vector<uint32_t> length;
};

struct LocationHandler : Handler<LocationHandler> {
    enum { None, ID, Type, Essential, Coordinates, Infectious, Area, State, Capacity, AgeInter };
    LocationPiece& out;
    std::string id;
    double v[10]{};
    double xy[2]{};
    int nxy = 0;
    unsigned seen = 0;
    bool on = false;
    explicit LocationHandler(LocationPiece& o) : out(o) {}
    [[nodiscard]] bool wantsText() const { return field == ID || field == State; }
    bool Key(const char* s, SizeType n, bool) {
        static const char* const names[] = { "", "ID", "type", "essential", "coordinates", "infectious", "area", "state", "capacity", "ageInter" };
        field = None;
        if (depth == 1)
            for (int i = 1; i < 10; ++i)
                if (std::strlen(names[i]) == n && std::memcmp(names[i], s, n) == 0) { field = i; seen |= 1u << i; }
        return true;
    }
    bool number(double x) {
        if (field == Coordinates) { if (depth == 2 && nxy < 2) xy[nxy++] = x; }
        else if (depth == 1) v[field] = x;
        return true;
    }
    bool text(const char* s, std::size_t n) {
        if (field == ID) { id.assign(s, n); return true; }
        std::string u(s, n);
        std::transform(u.begin(), u.end(), u.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        on = u == "ON" || u == "OPEN";
        if (!on && u != "OFF" && u != "CLOSED") throw IOLocations::WrongState(std::string(s, n));
        return true;
    }
    bool StartObject() { if (++depth == 1) { seen = 0; nxy = 0; } else field = None; return true; }
    bool StartArray() { ++depth; return true; }
    bool EndArray(SizeType) { --depth; field = None; return true; }
    bool EndObject(SizeType) {
        if (--depth > 0) { field = None; return true; }
        if ((seen & 0x1feu) != 0x1feu || nxy < 2) return fail("a location without one of ID, type, essential, coordinates, infectious, area, state, capacity");
        Locations& l = out.l;
        l.type.push_back(static_cast<int>(v[Type])); l.area.push_back(static_cast<int>(v[Area])); l.capacity.push_back(static_cast<int>(v[Capacity]));
        l.lat.push_back(xy[0]); l.lon.push_back(xy[1]); l.infectious.push_back(static_cast<float>(v[Infectious]));
        l.essential.push_back(static_cast<uint8_t>(static_cast<int>(v[Essential]))); l.open.push_back(on);
        out.chars.append(id); out.length.push_back(id.size());
        return true;
    }
};

// names that occur a few times each (states, conditions), shared by the threads
struct Dictionary {
    std::mutex guard;
    std::vector<std::string> names;
    uint8_t get(const std::string& s) {
        std::lock_guard<std::mutex> g(guard);
        auto it = std::find(names.begin(), names.end(), s);
        if (it == names.end()) {
            if (names.size() == 255) throw CustomErrors("Agents input file error: more than 255 different states or conditions\n");
            it = names.insert(names.end(), s);
        }
        return static_cast<uint8_t>(it - names.begin());
    }
};
struct Remembered {// asks the dictionary only when the value changes
    std::vector<std::pair<std::string, uint8_t>> known;
    uint8_t get(Dictionary& d, const char* s, std::size_t n) {
        for (const auto& k : known)
            if (k.first.size() == n && std::memcmp(k.first.data(), s, n) == 0) return k.second;
        known.emplace_back(std::string(s, n), 0);
        return known.back().second = d.get(known.back().first);
    }
};

struct AgentHandler : Handler<AgentHandler> {
    enum { None, Age, Sex, PreCond, State, TypeID, Places, PlaceType, PlaceID };
    struct Entry { int type; uint32_t location; };
    const NameIndex& names;
    Dictionary &conditions, &states;
    Agents& out;
    Remembered cond, st;
    std::vector<Entry> list;
    std::string unknown;
    Entry e{};
    int age = 0, typeID = 0;
    uint8_t c = 0, s_ = 0;
    char sex = 0;
    unsigned seen = 0;
    bool inPlaces = false;
    AgentHandler(const NameIndex& n, Dictionary& co, Dictionary& sts, Agents& o) : names(n), conditions(co), states(sts), out(o) {}
    [[nodiscard]] bool wantsText() const { return field == Sex || field == PreCond || field == State || field == PlaceID; }
    static bool is(const char* s, SizeType n, const char* w) { return std::strlen(w) == n && std::memcmp(s, w, n) == 0; }
    bool Key(const char* s, SizeType n, bool) {
        field = None;
        if (inPlaces) {
            if (depth == 3) field = is(s, n, "locID") ? PlaceID : is(s, n, "typeID") ? PlaceType : None;
        } else if (depth == 1) {
            field = is(s, n, "age") ? Age : is(s, n, "sex") ? Sex : is(s, n, "preCond") ? PreCond : is(s, n, "state") ? State
                : is(s, n, "typeID") ? TypeID : is(s, n, "locations") ? Places : None;
        }
        seen |= 1u << field;
        return true;
    }
    bool number(double v) {
        if (field == Age) age = static_cast<int>(v);
        else if (field == TypeID) typeID = static_cast<int>(v);
        else if (field == PlaceType) e.type = static_cast<int>(v);
        return true;
    }
    bool text(const char* s, std::size_t n) {
        if (field == PlaceID) {
            e.location = names.find(s, n);
            if (e.location == kNone && unknown.empty()) unknown.assign(s, n);
        } else if (field == Sex) {
            if (n != 1) throw IOAgents::InvalidGender(std::string(s, n));
            sex = *s;
        } else if (field == PreCond) {
            c = cond.get(conditions, s, n);
        } else {
            s_ = st.get(states, s, n);
        }
        return true;
    }
    bool StartObject() {
        if (++depth == 1) { seen = 0; list.clear(); unknown.clear(); }
        else if (inPlaces && depth == 3) seen &= ~((1u << PlaceType) | (1u << PlaceID));
        else field = None;
        return true;
    }
    bool StartArray() { ++depth; if (depth == 2 && field == Places) inPlaces = true; field = None; return true; }
    bool EndArray(SizeType) { if (--depth == 1) inPlaces = false; field = None; return true; }
    bool EndObject(SizeType) {
        --depth;
        field = None;
        constexpr unsigned place = (1u << PlaceType) | (1u << PlaceID), person = 0x7eu;
        if (inPlaces && depth == 2) {
            if ((seen & place) != place) return fail("a place without typeID or locID");
            if (e.type < 0 || e.type > 255) return fail("location types must be between 0 and 255");
            list.push_back(e);
        }
        if (depth > 0) return true;
        if ((seen & person) != person) return fail("a person without one of age, sex, preCond, state, typeID, locations");
        if (age < 0 || age > kMaxAge) throw IOAgents::NotDefinedAge(age);
        if (typeID < 0 || typeID > 65535) throw IOAgents::InvalidAgentType(typeID);
        if (list.size() > 65535) return fail("more than 65535 places for one person");
        // std::sort does not keep the order of equal elements, but it always moves them in the same way for the same input
        std::sort(list.begin(), list.end(), [](const Entry& x, const Entry& y) { return x.type < y.type; });
        ListChunk& l = out.lists.back();
        for (const Entry& x : list) { l.location.push_back(x.location); l.type.push_back(static_cast<uint8_t>(x.type)); }
        ++l.people;
        out.age.push_back(static_cast<uint16_t>(age)); out.typeID.push_back(static_cast<uint16_t>(typeID)); out.places.push_back(static_cast<uint16_t>(list.size()));
        out.preCond.push_back(c); out.state.push_back(s_); out.diagnosed.push_back(0); out.sex.push_back(sex);
        if (!unknown.empty()) {
            std::string& u = typeID == kTouristType ? out.unknownLocationOfTourist : out.unknownLocation;
            if (u.empty()) u = unknown;
        }
        return true;
    }
};

template<typename T> void append(std::vector<T>& a, std::vector<T>& b) { a.insert(a.end(), b.begin(), b.end()); std::vector<T>().swap(b); }
}// namespace

Locations readLocations(const std::string& fileName) {
    std::vector<LocationPiece> pieces;
    forEachObject<LocationHandler>(fileName, "places", pieces, [](LocationPiece& p, std::size_t) { return LocationHandler(p); });
    Locations l;
    std::size_t n = 0, bytes = 0;
    for (const auto& p : pieces) { n += p.l.size(); bytes += p.chars.size(); }
    l.type.reserve(n); l.area.reserve(n); l.capacity.reserve(n); l.lat.reserve(n); l.lon.reserve(n); l.infectious.reserve(n); l.essential.reserve(n); l.open.reserve(n);
    l.names.reserve(n, bytes);
    for (auto& p : pieces) {
        const char* s = p.chars.data();
        for (uint32_t k : p.length) {
            const auto i = static_cast<uint32_t>(l.names.size());
            const uint32_t earlier = l.names.add(s, k);
            if (earlier != kNone) l.duplicates.emplace_back(i, earlier);
            s += k;
        }
        append(l.type, p.l.type); append(l.area, p.l.area); append(l.capacity, p.l.capacity); append(l.lat, p.l.lat); append(l.lon, p.l.lon);
        append(l.infectious, p.l.infectious); append(l.essential, p.l.essential); append(l.open, p.l.open);
        p = LocationPiece();
    }
    return l;
}

Agents readAgents(const std::string& fileName, const NameIndex& names) {
    Dictionary conditions, states;
    std::vector<Agents> pieces;
    forEachObject<AgentHandler>(fileName, "people", pieces, [&](Agents& p, std::size_t bytes) {
        p.lists.emplace_back();
        p.lists.back().location.reserve(bytes / 20);// {"typeID":1,"locID":"a"} and a comma is longer: never too small, and unused memory is not touched
        p.lists.back().type.reserve(bytes / 20);
        return AgentHandler(names, conditions, states, p);
    });
    Agents a;
    std::size_t n = 0;
    for (const auto& p : pieces) n += p.size();
    a.age.reserve(n); a.typeID.reserve(n); a.places.reserve(n); a.preCond.reserve(n); a.state.reserve(n); a.diagnosed.reserve(n); a.sex.reserve(n);
    for (auto& p : pieces) {
        append(a.age, p.age); append(a.typeID, p.typeID); append(a.places, p.places); append(a.preCond, p.preCond); append(a.state, p.state);
        append(a.diagnosed, p.diagnosed); append(a.sex, p.sex);
        for (auto& c : p.lists) a.lists.push_back(std::move(c));
        if (a.unknownLocation.empty()) a.unknownLocation = p.unknownLocation;
        if (a.unknownLocationOfTourist.empty()) a.unknownLocationOfTourist = p.unknownLocationOfTourist;
    }
    // the threads found the names in any order: sort them, so that the result does not depend on it
    auto order = [](std::vector<std::string>& names, std::vector<uint8_t>& values) {
        std::vector<std::string> sorted(names);
        std::sort(sorted.begin(), sorted.end());
        std::vector<uint8_t> to;
        for (const auto& x : names) to.push_back(static_cast<uint8_t>(std::find(sorted.begin(), sorted.end(), x) - sorted.begin()));
        for (auto& v : values) v = to[v];
        names.swap(sorted);
    };
    order(conditions.names, a.preCond);
    order(states.names, a.state);
    a.preCondNames = std::move(conditions.names);
    a.stateNames = std::move(states.names);
    return a;
}
}// namespace population
