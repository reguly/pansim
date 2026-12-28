// Unit tests for the closure-rule reader (src/IO/dataProviders/closureRulesReader.cpp).
// Standalone: no GoogleTest needed. Run: npiReaderTests (built with -DENABLE_TESTING=ON).
#include "closureRulesReader.h"
#include "customExceptions.h"
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>

namespace {
    int failures = 0;
    int checks = 0;

    void check(bool ok, const std::string& what, int line) {
        checks++;
        if (!ok) {
            failures++;
            std::cerr << "FAILED (line " << line << "): " << what << '\n';
        }
    }
#define CHECK(cond) check((cond), #cond, __LINE__)

    // The call must throw CustomErrors whose message contains every fragment.
    void checkThrows(const std::function<void()>& f, const std::vector<std::string>& fragments, int line) {
        checks++;
        try {
            f();
        } catch (const CustomErrors& e) {
            std::string msg = e.what();
            for (const auto& frag : fragments) {
                if (msg.find(frag) == std::string::npos) {
                    failures++;
                    std::cerr << "FAILED (line " << line << "): message \"" << msg << "\" lacks \"" << frag << "\"\n";
                    return;
                }
            }
            return;
        }
        failures++;
        std::cerr << "FAILED (line " << line << "): expected CustomErrors\n";
    }
#define CHECK_THROWS(expr, ...) checkThrows([&] { (void)(expr); }, { __VA_ARGS__ }, __LINE__)

    parser::ClosureRules read(const std::string& rulesArray) {
        return parser::readClosureRulesString("{\"rules\": [" + rulesArray + "]}", "test.json");
    }
    npi::InterventionSpec one(const std::string& rule) { return read(rule).rules.at(0); }

    std::string legacy(const std::string& name, const std::string& parameter, const std::string& extra = "") {
        return "{\"name\": \"" + name
               + "\", \"conditionType\": \"afterDays\", \"threshold\": 10, \"threshold2\": 1, \"openAfter\": 5, \"closeAfter\": -1, "
                 "\"parameter\": "
               + parameter + ", \"locationTypesToClose\": [5, 6]" + extra + "}";
    }
    const std::string dateRange = "\"trigger\": {\"type\": \"dateRange\", \"startDay\": 10, \"durationDays\": 5}";
    std::string typed(const std::string& type, const std::string& members) {
        return "{\"type\": \"" + type + "\", " + dateRange + (members.empty() ? "" : ", " + members) + "}";
    }

    void legacyConversions() {
        // A numeric parameter is formatted with 6 significant digits, as the generic decoder did.
        CHECK(one(legacy("Masks", "10e-5")).parameter == "0.0001");
        CHECK(one(legacy("Masks", "1.0")).parameter == "1");
        CHECK(one(legacy("Masks", "0.094929")).parameter == "0.094929");
        CHECK(one(legacy("Masks", "0.1234567")).parameter == "0.123457");
        CHECK(one(legacy("Masks", "1e-5")).parameter == "1e-05");
        CHECK(one(legacy("Masks", "true")).parameter == "true");
        CHECK(one(legacy("Curfew", "\"2000-0500\"")).parameter == "2000-0500");

        auto r = one(legacy("x", "0"));
        CHECK(r.legacy);
        CHECK(r.trigger.type == npi::TriggerType::AfterDays);
        CHECK(r.trigger.threshold == 10.0);
        CHECK(r.trigger.threshold2 == 1.0);
        CHECK(r.trigger.openAfter == 5);
        CHECK(r.trigger.closeAfter == -1);
        CHECK((r.locationTypes == std::vector<int>{ 5, 6 }));

        // int members truncate, as static_cast<int>(GetDouble()) did
        auto t = one(
            "{\"name\": \"x\", \"conditionType\": \"afterDays\", \"threshold\": 2.5, \"threshold2\": 0, \"openAfter\": 3.7, "
            "\"closeAfter\": -1, \"parameter\": 0, \"locationTypesToClose\": []}");
        CHECK(t.trigger.openAfter == 3);
        CHECK(t.trigger.threshold == 2.5);

        // Optional legacy members
        auto m = one("{\"name\": \"x\", \"conditionType\": \"afterDays\", \"threshold\": 1, \"openAfter\": 3, \"closeAfter\": -1}");
        CHECK(m.trigger.threshold2 == 0.0);
        CHECK(m.parameter.empty());
        CHECK(m.locationTypes.empty());

        // Unknown members are ignored in legacy rules, except the typed-only "scope" and "adherence"
        CHECK(one(legacy("x", "0", ", \"_comment\": \"hello\", \"whatever\": 3")).kind == npi::Kind::CloseLocations);
        CHECK_THROWS(one(legacy("SchoolAgeRestriction", "14", ", \"scope\": {\"regions\": [\"HU110\"]}")), "rule #0 ('SchoolAgeRestriction')",
            "member 'scope'", "only typed rules");
        CHECK_THROWS(one(legacy("venues", "0", ", \"adherence\": 0.5")), "member 'adherence'", "only typed rules");

        // Fraction triggers
        auto h = one(
            "{\"name\": \"x\", \"conditionType\": \"hospitalizedFraction\", \"threshold\": 0.002, \"threshold2\": 0.001, "
            "\"openAfter\": 7, \"closeAfter\": 3, \"parameter\": 0, \"locationTypesToClose\": [5]}");
        CHECK(h.trigger.type == npi::TriggerType::HospitalizedFraction);
        CHECK(h.trigger.closeAfter == 3);
        auto d = one(
            "{\"name\": \"x\", \"conditionType\": \"newDeadFraction\", \"threshold\": 0.002, \"threshold2\": 0.001, "
            "\"openAfter\": 7, \"closeAfter\": 3, \"parameter\": 0, \"locationTypesToClose\": [5]}");
        CHECK(d.trigger.type == npi::TriggerType::NewDeadFraction);
    }

    void legacyDispatch() {
        struct {
            const char* name;
            npi::Kind kind;
        } cases[] = { { "Masks", npi::Kind::MasksLegacy },
            { "Curfew", npi::Kind::Curfew },
            { "HolidayMode", npi::Kind::HolidayMode },
            { "QuarantineImmune", npi::Kind::QuarantineImmune },
            { "LockdownNonvacc", npi::Kind::LockdownNonImmune },
            { "QuarantinePolicy", npi::Kind::QuarantinePolicy },
            { "SchoolAgeRestriction", npi::Kind::SchoolAgeLimit },
            { "ExposeToMutation", npi::Kind::SeedVariant },
            { "ReduceMovement", npi::Kind::ReduceMovement },
            { "TestingProb", npi::Kind::TestingProbabilities },
            // Every other name is a generic closure, including the names of new interventions:
            // a legacy file that used them as labels keeps its meaning.
            { "nov_11_", npi::Kind::CloseLocations },
            { "Capacity", npi::Kind::CloseLocations },
            { "Teleworking", npi::Kind::CloseLocations },
            { "closeLocations", npi::Kind::CloseLocations },
            { "masks", npi::Kind::CloseLocations },
            { "curfew", npi::Kind::CloseLocations } };
        for (const auto& c : cases) {
            const std::string param = (c.kind == npi::Kind::Curfew) ? "\"2000-0500\"" : "0";
            check(one(legacy(c.name, param)).kind == c.kind, std::string("legacy kind of ") + c.name, __LINE__);
        }
    }

    void legacyErrors() {
        CHECK_THROWS(one("{\"conditionType\": \"afterDays\", \"threshold\": 1, \"openAfter\": 3, \"closeAfter\": -1}"), "rule #0",
            "'name'", "missing");
        CHECK_THROWS(one("{\"name\": \"r\", \"conditionType\": \"afterDays\", \"threshold\": \"49\", \"openAfter\": 3, \"closeAfter\": -1}"),
            "rule #0 ('r')", "'threshold'", "expected a number");
        CHECK_THROWS(one("{\"name\": \"r\", \"conditionType\": \"afterDays\", \"threshold\": 1, \"closeAfter\": -1}"), "'openAfter'", "missing");
        CHECK_THROWS(one("{\"name\": \"r\", \"conditionType\": \"sometimes\", \"threshold\": 1, \"openAfter\": 3, \"closeAfter\": -1}"),
            "Unknown closure type sometimes");
        CHECK_THROWS(one(legacy("r", "[1]")), "'parameter'");
        CHECK_THROWS(read("3"), "rule #0", "must be an object");
        CHECK_THROWS(parser::readClosureRulesString("{\"rule\": []}", "t.json"), "missing 'rules' array");
        CHECK_THROWS(parser::readClosureRulesString("[]", "t.json"), "top level");
        CHECK(read("").rules.empty());

        // Port notes item 6: strict HHMM-HHMM validation on legacy Curfew parameter
        CHECK(one(legacy("Curfew", "\"2000-0500\"")).parameter == "2000-0500");
        CHECK(one(legacy("Curfew", "\"0000-0500\"")).parameter == "0000-0500");
        CHECK_THROWS(one(legacy("Curfew", "\"\"")), "Curfew parameter must be HHMM-HHMM");
        CHECK_THROWS(one(legacy("Curfew", "\"2200-06xx\"")), "Curfew parameter must be HHMM-HHMM");
        CHECK_THROWS(one(legacy("Curfew", "\"2500-0500\"")), "Curfew parameter must be HHMM-HHMM");
        CHECK_THROWS(one(legacy("Curfew", "\"22000500\"")), "Curfew parameter must be HHMM-HHMM");
    }

    void typedRules() {
        auto c = one(typed("closeLocations", "\"name\": \"venues\", \"locationTypes\": [5, 6, 7, 8, 9, 10, 11, 14, 15, 22, 44]"));
        CHECK(!c.legacy);
        CHECK(c.kind == npi::Kind::CloseLocations);
        CHECK(c.name == "venues");
        CHECK(c.locationTypes.size() == 11);// no 9-type limit
        CHECK(c.enforceForWorkers);
        CHECK(c.trigger.type == npi::TriggerType::AfterDays && c.trigger.threshold == 10.0 && c.trigger.openAfter == 5
              && c.trigger.closeAfter == -1);
        CHECK(!one(typed("closeLocations", "\"locationTypes\": [4], \"enforceForWorkers\": false")).enforceForWorkers);
        CHECK(one(typed("holidayMode", "")).name == "holidayMode");// default label is the type

        auto cf = one(typed("curfew", "\"from\": \"20:30\", \"until\": \"05:00\""));
        CHECK(cf.curfewFrom == 20 * 60 + 30 && cf.curfewUntil == 300);

        CHECK(one(typed("masksLegacy", "\"multiplier\": 0.8")).multiplier == 0.8);
        auto q = one(typed("quarantinePolicy", "\"level\": 4"));
        CHECK(q.level == 4 && q.revertOnEnd);
        CHECK(!one(typed("quarantinePolicy", "\"level\": 1, \"revertOnEnd\": false")).revertOnEnd);
        CHECK(one(typed("schoolAgeLimit", "\"minAgeExcluded\": 14")).minAgeExcluded == 14);
        auto sv = one(typed("seedVariant", "\"fraction\": 1e-4, \"variant\": 2"));
        CHECK(sv.fraction == 1e-4 && sv.variant == 2);
        CHECK(one(typed("reduceMovement", "\"fraction\": 0.094929")).fraction == std::stod("0.094929"));
        auto tp = one(typed("testingProbabilities",
            "\"random\": 0.00005, \"home\": 0.2, \"work\": 0.04, \"school\": 0.04, \"hospital\": 0.005, \"nursingHome\": 0.05"));
        CHECK((tp.testingProbabilities == std::vector<double>{ 0.00005, 0.2, 0.04, 0.04, 0.005, 0.05 }));
        CHECK(one(typed("lockdownNonImmune", "")).kind == npi::Kind::LockdownNonImmune);
        CHECK(one(typed("quarantineImmune", "\"_comment\": \"ignored\"")).kind == npi::Kind::QuarantineImmune);

        // Typed numbers are parsed at full precision, i.e. exactly as std::stod rounds them.
        CHECK(one(typed("reduceMovement", "\"fraction\": 0.30000000000000004")).fraction == std::stod("0.30000000000000004"));
        CHECK(one(typed("reduceMovement", "\"fraction\": 0.123456789012345678")).fraction == std::stod("0.123456789012345678"));

        // Triggers
        auto al = one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"always\"}}");
        CHECK(al.trigger.type == npi::TriggerType::AfterDays && al.trigger.threshold == 0.0 && al.trigger.openAfter == 2147483647);
        auto hf = one(
            "{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"hospitalizedFraction\", \"on\": 0.002, \"onAfterDays\": 3, "
            "\"off\": 0.001, \"offAfterDays\": 7}}");
        CHECK(hf.trigger.type == npi::TriggerType::HospitalizedFraction && hf.trigger.threshold == 0.002 && hf.trigger.threshold2 == 0.001
              && hf.trigger.closeAfter == 3 && hf.trigger.openAfter == 7);
        auto nd = one(
            "{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"newDeadFraction\", \"on\": 0.002, \"onAfterDays\": 3, "
            "\"off\": 0.001, \"offAfterDays\": 7}}");
        CHECK(nd.trigger.type == npi::TriggerType::NewDeadFraction);
    }

    // How many warnings about overlapping rules come out when the file is read.
    int overlapWarnings(const std::string& rulesArray) {
        std::ostringstream text;
        std::streambuf* const old = std::cerr.rdbuf(text.rdbuf());
        read(rulesArray);
        std::cerr.rdbuf(old);
        const std::string all = text.str(), warning = "can be active on the same day";
        int n = 0;
        for (std::size_t at = all.find(warning); at != std::string::npos; at = all.find(warning, at + 1)) n++;
        return n;
    }

    void overlaps() {
        const auto rule = [](const std::string& type, const std::string& trigger, const std::string& more = "") {
            const std::string members = type == "curfew" ? "\"from\": \"20:00\", \"until\": \"05:00\""
                                        : type == "workContacts" ? "\"contactsPerCase\": 5"
                                                                 : "\"random\": 0, \"home\": 0, \"work\": 0, \"school\": 0, \"hospital\": 0, \"nursingHome\": 0";
            return "{\"type\": \"" + type + "\", \"trigger\": {" + trigger + "}, " + members + more + "}";
        };
        const auto dates = [](const std::string& from, const std::string& to) {
            return "\"type\": \"dateRange\", \"from\": \"" + from + "\"" + (to.empty() ? "" : ", \"to\": \"" + to + "\"");
        };
        const std::string always = "\"type\": \"always\"";
        const auto days = [](int start, int length) {
            return "\"type\": \"dateRange\", \"startDay\": " + std::to_string(start) + ", \"durationDays\": " + std::to_string(length);
        };
        for (const std::string type : { "curfew", "testingProbabilities", "workContacts" }) {
            const auto two = [&](const std::string& a, const std::string& b) { return overlapWarnings(rule(type, a) + "," + rule(type, b)); };
            // one after the other, in either order; also before the start of the run
            CHECK((two(dates("2020-11-04", "2020-11-10"), dates("2020-11-11", "2020-12-23")) == 0));
            CHECK((two(dates("2020-11-11", "2020-12-23"), dates("2020-11-04", "2020-11-10")) == 0));
            CHECK((two(dates("2020-07-01", "2020-08-10"), dates("2020-08-11", "2020-08-20")) == 0));
            CHECK((two(days(10, 5), days(15, 5)) == 0));
            // the last day of one is the first day of the other; one inside the other
            CHECK((two(dates("2020-11-04", "2020-11-11"), dates("2020-11-11", "2020-12-23")) == 1));
            CHECK((two(dates("2020-11-01", "2020-12-31"), dates("2020-12-01", "2020-12-02")) == 1));
            CHECK((two(days(10, 6), days(15, 5)) == 1));
            // no end
            CHECK((two(dates("2020-11-11", ""), dates("2020-11-04", "2020-11-10")) == 0));
            CHECK((two(dates("2020-11-11", ""), dates("2021-01-04", "2021-01-10")) == 1));
            CHECK((two(dates("2020-11-11", ""), dates("2021-01-04", "")) == 1));
            CHECK((two(always, dates("2020-11-04", "2020-11-10")) == 1));
            CHECK((two(days(10, 6), always) == 1));
        }
        const std::string both = dates("2020-11-04", "2020-11-10");
        CHECK((overlapWarnings(rule("curfew", both, ", \"scope\": {\"regions\": [\"HU110\"]}") + "," + rule("curfew", both, ", \"scope\": {\"regions\": [\"HU120\"]}")) == 0));
        CHECK((overlapWarnings(rule("curfew", both, ", \"scope\": {\"regions\": [\"HU110\"]}") + "," + rule("curfew", both)) == 1));
    }

    void newInterventions() {
        // curfew windows inside one day are accepted by typed rules; exempt agent types default to 7 (afternoon shift)
        auto cf = one(typed("curfew", "\"from\": \"00:00\", \"until\": \"05:00\""));
        CHECK(cf.curfewFrom == 0 && cf.curfewUntil == 300);
        CHECK((cf.exemptAgentTypes == std::vector<int>{ 7 }));
        CHECK(one(typed("curfew", "\"from\": \"22:00\", \"until\": \"05:00\", \"exemptAgentTypes\": []")).exemptAgentTypes.empty());

        auto m = one(typed("masks", "\"multiplier\": 0.75, \"locationTypes\": [3, 4, 5]"));
        CHECK(m.kind == npi::Kind::Masks && m.multiplier == 0.75 && m.locationTypes.size() == 3);

        auto tw = one(typed("teleworking", "\"share\": 0.3"));
        CHECK(tw.kind == npi::Kind::Teleworking && tw.share == 0.3 && !tw.includeEssential);
        CHECK(one(typed("teleworking", "\"share\": 0.3, \"includeEssential\": true")).includeEssential);

        auto wc = one(typed("workContacts", "\"contactsPerCase\": 4.5"));
        CHECK(wc.kind == npi::Kind::WorkContacts && wc.contactsPerCase == 4.5 && wc.tracedShare == 1.0 && wc.contactDays == 10 && !wc.otherWorkplaces);
        auto wc2 = one(typed("workContacts", "\"contactsPerCase\": 5, \"tracedShare\": 0.6, \"days\": 7, \"otherWorkplaces\": true"));
        CHECK(wc2.tracedShare == 0.6 && wc2.contactDays == 7 && wc2.otherWorkplaces);
        CHECK_THROWS(one(typed("workContacts", "\"days\": 7")), "'contactsPerCase'", "missing");
        CHECK_THROWS(one(typed("workContacts", "\"contactsPerCase\": 5, \"tracedShare\": 1.2")), "'tracedShare'", "outside");
        CHECK_THROWS(one(typed("workContacts", "\"contactsPerCase\": 5, \"days\": 0")), "'days'", "outside");

        auto sh = one(typed("stayHome", "\"target\": {\"ageMin\": 65}, \"allowLocationTypes\": [12, 14]"));
        CHECK(sh.kind == npi::Kind::StayHome && sh.targetAgeMin == 65 && sh.targetAgeMax == 255);
        CHECK((sh.allowLocationTypes == std::vector<int>{ 12, 14 }));
        auto sh2 = one(typed("stayHome", "\"target\": {\"ageMax\": 19, \"preconditions\": [1, 2], \"agentTypes\": [3, 4]}"));
        CHECK(sh2.targetAgeMin == 0 && sh2.targetAgeMax == 19);
        CHECK((sh2.targetPreconditions == std::vector<int>{ 1, 2 }) && (sh2.targetAgentTypes == std::vector<int>{ 3, 4 }));
        CHECK(sh2.allowLocationTypes.empty());

        auto ac = one(typed("accessCertificate", "\"locationTypes\": [5, 6]"));
        CHECK(ac.kind == npi::Kind::AccessCertificate && ac.locationTypes.size() == 2 && !ac.includeEssential);
        CHECK(!ac.acceptRecovered);
        CHECK(!one(typed("accessCertificate", "\"locationTypes\": [5], \"requires\": \"vaccinated\"")).acceptRecovered);
        CHECK(one(typed("accessCertificate", "\"locationTypes\": [5], \"requires\": \"vaccinatedOrRecovered\"")).acceptRecovered);

        auto cl = one(typed("capacityLimit", "\"locationTypes\": [5, 8], \"share\": 0.5"));
        CHECK(cl.kind == npi::Kind::CapacityLimit && cl.share == 0.5 && !cl.includeEssential);

        // errors
        CHECK_THROWS(one(typed("masks", "\"multiplier\": 1.25, \"locationTypes\": [5]")), "'multiplier'", "outside (0, 1]");
        CHECK_THROWS(one(typed("masks", "\"multiplier\": 0.8")), "'locationTypes'", "missing");
        CHECK_THROWS(one(typed("teleworking", "\"share\": 1.5")), "'share'", "outside");
        CHECK_THROWS(one(typed("stayHome", "")), "'target'", "missing");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {}")), "at least one of");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"_comment\": \"no selector\"}")), "at least one of");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"preconditions\": []}")), "'preconditions'", "at least one");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"agentTypes\": []}")), "'agentTypes'", "at least one");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"ageMin\": 70, \"ageMax\": 60}")), "ageMin is above ageMax");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"age\": 65}")), "unknown member 'age' in target");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"preconditions\": [40]}")), "'preconditions'", "between 0 and 31");
        CHECK_THROWS(one(typed("accessCertificate", "\"locationTypes\": [5], \"requires\": \"test\"")), "'requires'", "negative test");
        CHECK_THROWS(one(typed("accessCertificate", "\"locationTypes\": [5], \"requires\": \"immune\"")), "\"immune\" is not supported",
            "vaccinatedOrRecovered");
        CHECK_THROWS(one(typed("capacityLimit", "\"locationTypes\": [5], \"maxPersons\": 200")), "'maxPersons'", "absolute capacity caps");
        CHECK_THROWS(one(typed("capacityLimit", "\"locationTypes\": [5], \"m2PerPerson\": 10")), "'m2PerPerson'", "absolute capacity caps");
        CHECK_THROWS(one(typed("capacityLimit", "\"locationTypes\": [5], \"share\": 0")), "'share'", "outside (0, 1]");
        CHECK_THROWS(one(typed("homeVisits", "")), "'homeVisits' is not supported", "household-to-household");
        CHECK_THROWS(one(typed("publicTransport", "")), "'publicTransport' is not supported", "transport location type");
        // No limit on the number of rules of a kind (the active rules are kept in device memory).
        std::string many;
        for (int k = 0; k < 40; k++) many += std::string(k ? "," : "") + typed("stayHome", "\"target\": {\"ageMin\": 65}");
        CHECK(read(many).rules.size() == 40);
        CHECK_THROWS(read(typed("masks", "\"multiplier\": 0.8, \"locationTypes\": [5]") + "," + legacy("Masks", "1.25")),
            "cannot be combined");
    }

    void phase3() {
        auto oh = one(typed("openingHours", "\"locationTypes\": [5, 6], \"closedFrom\": \"23:00\", \"closedUntil\": \"06:00\""));
        CHECK(oh.kind == npi::Kind::OpeningHours && oh.closedFrom == 23 * 60 && oh.closedUntil == 360 && !oh.includeEssential);
        CHECK_THROWS(one(typed("openingHours", "\"locationTypes\": [5], \"closedFrom\": \"23:00\", \"closedUntil\": \"23:00\"")),
            "must differ");
        CHECK_THROWS(one(typed("openingHours", "\"locationTypes\": [5], \"closedFrom\": \"23:00\"")), "'closedUntil'", "missing");

        auto sc = one(typed("closeLocations", "\"locationTypes\": [5], \"scope\": {\"regions\": [\"HU110\", \"ES511\"]}"));
        CHECK((sc.scopeRegions == std::vector<std::string>{ "HU110", "ES511" }));
        CHECK(one(typed("closeLocations", "\"locationTypes\": [5]")).scopeRegions.empty());
        CHECK(one(typed("curfew", "\"from\": \"20:00\", \"until\": \"05:00\", \"scope\": {\"regions\": [\"A\"]}, \"adherence\": 0.8"))
                  .adherence == 0.8);
        CHECK(one(typed("stayHome", "\"target\": {\"ageMin\": 65}")).adherence == 1.0);
        CHECK(one(typed("stayHome", "\"target\": {\"vaccinated\": false}")).targetVaccinated == 0);
        CHECK(one(typed("stayHome", "\"target\": {\"vaccinated\": true}")).targetVaccinated == 1);
        CHECK(one(typed("stayHome", "\"target\": {\"ageMin\": 1}")).targetVaccinated == -1);
        CHECK_THROWS(one(typed("schoolAgeLimit", "\"minAgeExcluded\": 14, \"scope\": {\"regions\": [\"A\"]}")),
            "'scope'", "not supported for type 'schoolAgeLimit'");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [5], \"adherence\": 0.5")), "'adherence'",
            "not supported for type 'closeLocations'");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [5], \"scope\": {\"regions\": []}")), "non-empty array");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [5], \"scope\": [\"A\"]")), "expected an object");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [5], \"scope\": {\"region\": [\"A\"]}")), "unknown member 'region'");
        CHECK_THROWS(one(typed("stayHome", "\"target\": {\"ageMin\": 65}, \"adherence\": 1.2")), "'adherence'", "outside");
        std::string codes;
        for (int k = 0; k < 65; k++) codes += std::string(k ? "," : "") + "\"R" + std::to_string(k) + "\"";
        CHECK_THROWS(read(typed("closeLocations", "\"locationTypes\": [5], \"scope\": {\"regions\": [" + codes + "]}")),
            "65 distinct region codes", "at most 64");
        std::string locRules;
        for (int k = 0; k < 200; k++) locRules += std::string(k ? "," : "") + typed("capacityLimit", "\"locationTypes\": [5], \"share\": 0.5");
        CHECK(read(locRules).rules.size() == 200);
    }

    void typedErrors() {
        CHECK_THROWS(one(typed("capacity", "")), "unknown intervention type 'capacity'", "closeLocations", "capacityLimit", "openingHours");
        CHECK_THROWS(one("{\"type\": \"holidayMode\"}"), "'trigger'", "missing");
        CHECK_THROWS(one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"weekly\"}}"), "unknown trigger type 'weekly'");
        CHECK_THROWS(one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"dateRange\", \"startDay\": 3}}"), "'durationDays'", "missing");
        CHECK_THROWS(one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"dateRange\", \"startDay\": 3, \"durationDays\": 0}}"),
            "durationDays >= 1");
        CHECK_THROWS(one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"dateRange\", \"startDay\": 3.5, \"durationDays\": 2}}"),
            "'startDay'", "expected an integer");
        CHECK_THROWS(one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"dateRange\", \"startDay\": 3, \"durationDays\": 2, "
                         "\"days\": 1}}"),
            "unknown member 'days' in trigger");
        CHECK_THROWS(one("{\"type\": \"holidayMode\", \"trigger\": {\"type\": \"hospitalizedFraction\", \"on\": 0.001, \"onAfterDays\": 3, "
                         "\"off\": 0.002, \"offAfterDays\": 7}}"),
            "'off' must not be above 'on'");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [5], \"locationTypesToClose\": [6]")),
            "unknown member 'locationTypesToClose'");
        CHECK_THROWS(one(typed("closeLocations", "")), "'locationTypes'", "missing");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": []")), "at least one");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [64]")), "between 0 and 63");
        CHECK_THROWS(one(typed("closeLocations", "\"locationTypes\": [5], \"enforceForWorkers\": 0")), "expected true or false");
        CHECK_THROWS(one(typed("curfew", "\"from\": \"2000\", \"until\": \"05:00\"")), "'from'", "HH:MM");
        CHECK_THROWS(one(typed("curfew", "\"from\": \"24:00\", \"until\": \"05:00\"")), "'from'", "HH:MM");
        CHECK_THROWS(one(typed("curfew", "\"from\": \"05:00\", \"until\": \"05:00\"")), "must differ");
        CHECK_THROWS(one(typed("masksLegacy", "\"multiplier\": 0")), "'multiplier'", "outside");
        CHECK_THROWS(one(typed("quarantinePolicy", "\"level\": 5")), "'level'", "outside");
        CHECK_THROWS(one(typed("quarantinePolicy", "\"level\": 1.5")), "'level'", "expected an integer");
        CHECK_THROWS(one(typed("reduceMovement", "\"fraction\": 1")), "must be below 1");
        CHECK_THROWS(one(typed("reduceMovement", "\"fraction\": \"0.3\"")), "expected a number");
        CHECK_THROWS(one(typed("seedVariant", "\"fraction\": 0.1")), "'variant'", "missing");
        CHECK_THROWS(one(typed("testingProbabilities", "\"random\": 0.1")), "'home'", "missing");
        CHECK_THROWS(one(typed("schoolAgeLimit", "\"minAgeExcluded\": -1")), "outside");

        // A kind is written either in the legacy or in the typed format, not both.
        CHECK_THROWS(read(legacy("SchoolAgeRestriction", "14") + "," + typed("schoolAgeLimit", "\"minAgeExcluded\": 6")),
            "rule #0 ('SchoolAgeRestriction') is a legacy rule", "rule #1", "schoolAgeLimit");
        CHECK_THROWS(read(legacy("nov_11_", "0") + "," + typed("closeLocations", "\"locationTypes\": [5]")), "closeLocations");
        // ...but different kinds can be mixed.
        CHECK(read(legacy("SchoolAgeRestriction", "14") + "," + typed("closeLocations", "\"locationTypes\": [5]")).rules.size() == 2);
    }
}// namespace

int main(int argc, char** argv) {
    // With file arguments: read each closure-rule file and report errors (no unit tests).
    if (argc > 1) {
        int bad = 0;
        for (int i = 1; i < argc; i++) {
            try {
                auto rules = parser::readClosureRulesFile(argv[i]);
                std::cout << "ok   " << argv[i] << " (" << rules.rules.size() << " rules)\n";
            } catch (const std::exception& e) {
                std::cout << "FAIL " << argv[i] << ": " << e.what() << '\n';
                bad++;
            }
        }
        std::cout << (argc - 1 - bad) << " of " << (argc - 1) << " files read\n";
        return bad == 0 ? 0 : 1;
    }
    legacyConversions();
    legacyDispatch();
    legacyErrors();
    typedRules();
    typedErrors();
    newInterventions();
    overlaps();
    phase3();
    std::cout << (failures == 0 ? "npiReaderTests: all " : "npiReaderTests: FAILED ") << (failures == 0 ? checks : failures)
              << (failures == 0 ? " checks passed" : " of " + std::to_string(checks) + " checks failed") << '\n';
    return failures == 0 ? 0 : 1;
}
