#include "agentStatOutput.h"
#include <omp.h>
#include <algorithm>
#include <charconv>
#include <cstring>
#include <fstream>
#include <limits>
#include <vector>
#include "customExceptions.h"
#include "dynamicPPState.h"

namespace {
template<std::size_t N> void text(std::string& o, const char (&s)[N]) { o.append(s, N - 1); }
void number(std::string& o, unsigned v) {
    char b[16];
    o.append(b, std::to_chars(b, b + sizeof b, v).ptr - b);
}

void record(std::string& o, unsigned id, const AgentStats& e, const std::vector<std::string>& names) {
    text(o, "        {\n            \"ID\": "); number(o, id);
    text(o, ",\n            \"infectionTime\": "); number(o, e.infectedTimestamp);
    text(o, ",\n            \"infectedCount\": "); number(o, e.infectedCount);
    text(o, ",\n            \"variant\": "); number(o, e.variant);
    text(o, ",\n            \"InfectionLoc\": "); number(o, e.infectedLocation);
    text(o, ",\n            \"diagnosisTime\": "); number(o, e.diagnosedTimestamp);
    text(o, ",\n            \"quarantinedTime\": "); number(o, e.quarantinedTimestamp);
    text(o, ",\n            \"quarantinedUntilTime\": "); number(o, e.quarantinedUntilTimestamp);
    text(o, ",\n            \"daysInQuarantine\": "); number(o, e.daysInQuarantine);
    text(o, ",\n            \"hospitalizedTime\": "); number(o, e.hospitalizedTimestamp);
    text(o, ",\n            \"hospitalizedUntilTime\": "); number(o, e.hospitalizedUntilTimestamp);
    text(o, ",\n            \"immunizationTimestamp\": "); number(o, e.immunizationTimestamp);
    text(o, ",\n            \"immunizationCount\": "); number(o, e.immunizationCount);
    text(o, ",\n            \"recoveredTimestamp\": "); number(o, e.recoveredTimestamp);
    text(o, ",\n            \"worstState\": {\n                \"name\": \""); o += names[e.worstState];
    text(o, "\",\n                \"begin\": "); number(o, e.worstStateTimestamp);
    text(o, ",\n                \"end\": ");
    if (e.worstStateEndTimestamp == 0) text(o, "-1"); else number(o, e.worstStateEndTimestamp);
    text(o, "\n            },\n            \"otherDeathTime\": ");
    if (e.otherDeathTimestamp == std::numeric_limits<unsigned>::max()) text(o, "null"); else number(o, e.otherDeathTimestamp);
    text(o, "\n        }");
}
}// namespace

void AgentStatOutput::write(const std::string& fileName, const thrust::device_vector<AgentStats>& stats) {
    std::ofstream out(fileName, std::ios::binary);
    if (!out) throw CustomErrors("Cannot write " + fileName + "\n");
    const auto names = DynamicPPState::getStateNames();
    const std::size_t n = stats.size(), part = 16384, parts = 4 * static_cast<std::size_t>(omp_get_max_threads());
    std::vector<std::string> pieces(parts);
    thrust::host_vector<AgentStats> h(std::min(n, part * parts));
    out << "{\n    \"Statistics\": [";
    for (std::size_t b = 0; b < n; b += part * parts) {
        const std::size_t m = std::min(part * parts, n - b);
        thrust::copy(stats.begin() + b, stats.begin() + b + m, h.begin());
#pragma omp parallel for schedule(dynamic)
        for (long p = 0; p < static_cast<long>(parts); ++p) {
            std::string& o = pieces[p];
            o.clear();
            for (std::size_t i = p * part; i < std::min(m, (p + 1) * part); ++i) {
                o += b + i == 0 ? "\n" : ",\n";
                record(o, static_cast<unsigned>(b + i), h[i], names);
            }
        }
        for (const auto& o : pieces) out.write(o.data(), static_cast<std::streamsize>(o.size()));
    }
    out << (n > 0 ? "\n    ]\n}" : "]\n}");
    out.close();
    if (!out) throw CustomErrors("Cannot write " + fileName + "\n");
}
