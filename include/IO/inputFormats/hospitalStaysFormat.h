#pragma once
#include <string>
#include <vector>

#include "JSONDecoder.h"

namespace parser {
    // Hospital stays for causes other than COVID (--otherDiseaseRates). See INPUTS.md.
    struct HospitalStays : public jsond::JSONDecodable<HospitalStays> {
        struct BySex : public jsond::JSONDecodable<BySex> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_MEMBER(std::vector<double>, M);
            DECODABLE_MEMBER(std::vector<double>, F);
            END_MEMBER_DECLARATIONS();
        };
        struct Kind : public jsond::JSONDecodable<Kind> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_MEMBER(std::string, name);
            DECODABLE_MEMBER(int, locationType);
            DECODABLE_MEMBER(::parser::HospitalStays::BySex, admissionsPerDay);
            DECODABLE_MEMBER(::parser::HospitalStays::BySex, meanStayDays);
            DECODABLE_MEMBER(::parser::HospitalStays::BySex, deathAtEnd);
            END_MEMBER_DECLARATIONS();
        };
        struct DateFactor : public jsond::JSONDecodable<DateFactor> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_OPTIONAL_MEMBER(int, fromDay, -1);// day of the run
            DECODABLE_OPTIONAL_MEMBER(std::string, from, "");// or a date
            DECODABLE_MEMBER(double, factor);
            END_MEMBER_DECLARATIONS();
        };

        BEGIN_MEMBER_DECLARATIONS();
        DECODABLE_MEMBER(int, referencePopulation);
        DECODABLE_MEMBER(std::vector<int>, ageFrom);
        DECODABLE_MEMBER(std::vector<::parser::HospitalStays::Kind>, kinds);
        DECODABLE_MEMBER(std::vector<double>, preCondFactors);
        DECODABLE_MEMBER(std::vector<::parser::HospitalStays::DateFactor>, dateFactors);
        END_MEMBER_DECLARATIONS();
    };
}// namespace parser
