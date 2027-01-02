#include "progressionType.h"
#include <cassert>

ProgressionType::ProgressionType(const parser::ProgressionDirectory::ProgressionFile& file)
    : ageBegin(file.age[0]), ageEnd(file.age[1]), preCond(file.preCond) {}


bool operator<(const ProgressionType& lhs, const ProgressionType& rhs) {
    if (lhs.ageBegin == rhs.ageBegin) {
        assert(lhs.ageEnd == rhs.ageEnd);
        return lhs.preCond < rhs.preCond;
    }
    return lhs.ageBegin < rhs.ageBegin;
}

bool operator<(const ProgressionType& lhs, const std::pair<unsigned, std::string>& rhs) {
    if (lhs.ageEnd < rhs.first) { return true; }
    if (rhs.first < lhs.ageBegin) { return false; }
    return lhs.preCond < rhs.second;
}

bool operator<(const std::pair<unsigned, std::string>& lhs, const ProgressionType& rhs) {
    if (lhs.first < rhs.ageBegin) { return true; }
    if (rhs.ageEnd < lhs.first) { return false; }
    return lhs.second < rhs.preCond;
}