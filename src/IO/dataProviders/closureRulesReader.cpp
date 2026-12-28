#include "closureRulesReader.h"
#include "customExceptions.h"
#include "rapidjson/document.h"
#include "rapidjson/error/en.h"
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>

namespace {
    using rapidjson::Value;

    class RuleContext {
        const std::string& source;
        std::size_t index;
        std::string name;

    public:
        RuleContext(const std::string& source_p, std::size_t index_p) : source(source_p), index(index_p) {}
        void setName(const std::string& n) { name = n; }
        [[nodiscard]] std::string where(const char* member) const {
            std::string w = "closure rules file '" + source + "', rule #" + std::to_string(index);
            if (!name.empty()) w += " ('" + name + "')";
            if (member != nullptr) w += ", member '" + std::string(member) + "'";
            return w;
        }
    };

    const char* typeName(const Value& v) {
        switch (v.GetType()) {
        case rapidjson::kNullType: return "null";
        case rapidjson::kFalseType:
        case rapidjson::kTrueType: return "a boolean";
        case rapidjson::kObjectType: return "an object";
        case rapidjson::kArrayType: return "an array";
        case rapidjson::kStringType: return "a string";
        case rapidjson::kNumberType: return "a number";
        }
        return "unknown";
    }

    // Mirrors jsond::impl::__primitive_value_decoder<std::string>.
    std::string legacyString(const Value& v, const RuleContext& ctx, const char* member) {
        switch (v.GetType()) {
        case rapidjson::kStringType: return v.GetString();
        case rapidjson::kTrueType:
        case rapidjson::kFalseType: return v.GetBool() ? "true" : "false";
        case rapidjson::kNumberType: {
            std::ostringstream ss;
            ss << v.GetDouble();
            return ss.str();
        }
        default: break;
        }
        throw CustomErrors(ctx.where(member) + ": expected a string or a number, got " + typeName(v));
    }

    // Mirrors jsond::impl::__primitive_value_decoder<R> for arithmetic R.
    template<typename R>
    R legacyNumber(const Value& v, const RuleContext& ctx, const char* member) {
        switch (v.GetType()) {
        case rapidjson::kTrueType:
        case rapidjson::kFalseType: return static_cast<R>(v.GetBool());
        case rapidjson::kNumberType: return static_cast<R>(v.GetDouble());
        default: break;
        }
        throw CustomErrors(ctx.where(member) + ": expected a number, got " + typeName(v));
    }

    const Value* findMember(const Value& obj, const char* member) {
        auto it = obj.FindMember(member);
        return it == obj.MemberEnd() ? nullptr : &it->value;
    }

    const Value& requireMember(const Value& obj, const char* member, const RuleContext& ctx) {
        const Value* v = findMember(obj, member);
        if (v == nullptr) throw CustomErrors(ctx.where(member) + ": missing");
        return *v;
    }

    npi::TriggerType legacyTriggerType(const std::string& conditionType, const RuleContext& ctx) {
        if (conditionType == "afterDays") return npi::TriggerType::AfterDays;
        if (conditionType == "hospitalizedFraction") return npi::TriggerType::HospitalizedFraction;
        if (conditionType == "newDeadFraction") return npi::TriggerType::NewDeadFraction;
        throw CustomErrors(ctx.where("conditionType") + ": Unknown closure type " + conditionType);
    }

    void validateLegacyCurfewParameter(const std::string& param) {
        auto isDigit = [](char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };
        if (param.size() != 9 || param[4] != '-'
            || !isDigit(param[0]) || !isDigit(param[1]) || !isDigit(param[2]) || !isDigit(param[3])
            || !isDigit(param[5]) || !isDigit(param[6]) || !isDigit(param[7]) || !isDigit(param[8])) {
            throw CustomErrors("Curfew parameter must be HHMM-HHMM, got '" + param + "'");
        }
        unsigned bhours = static_cast<unsigned>((param[0] - '0') * 10 + (param[1] - '0'));
        unsigned bminutes = static_cast<unsigned>((param[2] - '0') * 10 + (param[3] - '0'));
        unsigned ehours = static_cast<unsigned>((param[5] - '0') * 10 + (param[6] - '0'));
        unsigned eminutes = static_cast<unsigned>((param[7] - '0') * 10 + (param[8] - '0'));
        if (bhours >= 24 || bminutes >= 60 || ehours >= 24 || eminutes >= 60) {
            throw CustomErrors("Curfew parameter must be HHMM-HHMM, got '" + param + "'");
        }
    }

    // A rule without a "type" member: read the eight legacy members, dispatch on "name".
    npi::InterventionSpec readLegacyRule(const Value& obj, const RuleContext& ctxIn, bool& missingThreshold2) {
        RuleContext ctx = ctxIn;
        npi::InterventionSpec spec;
        spec.legacy = true;
        spec.name = legacyString(requireMember(obj, "name", ctx), ctx, "name");
        ctx.setName(spec.name);
        spec.kind = npi::legacyKindFromName(spec.name);
        // Legacy rules ignore unknown members, but these two would silently be ignored although they look effective.
        for (const char* typedOnly : { "scope", "adherence" })
            if (findMember(obj, typedOnly) != nullptr)
                throw CustomErrors(ctx.where(typedOnly) + ": only typed rules (with a \"type\" member) support '" + typedOnly
                                   + "'; this legacy rule would ignore it. Write the rule in the typed format "
                                     "(tools/closure_rules_upgrade.py converts legacy rules)");
        spec.conditionType = legacyString(requireMember(obj, "conditionType", ctx), ctx, "conditionType");
        spec.trigger.type = legacyTriggerType(spec.conditionType, ctx);
        spec.trigger.threshold = legacyNumber<double>(requireMember(obj, "threshold", ctx), ctx, "threshold");
        if (const Value* t2 = findMember(obj, "threshold2")) {
            spec.trigger.threshold2 = legacyNumber<double>(*t2, ctx, "threshold2");
        } else {
            spec.trigger.threshold2 = 0.0;
            missingThreshold2 = true;
        }
        if (const Value* p = findMember(obj, "parameter")) spec.parameter = legacyString(*p, ctx, "parameter");
        if (spec.kind == npi::Kind::Curfew) {
            validateLegacyCurfewParameter(spec.parameter);
        }
        spec.trigger.closeAfter = legacyNumber<int>(requireMember(obj, "closeAfter", ctx), ctx, "closeAfter");
        spec.trigger.openAfter = legacyNumber<int>(requireMember(obj, "openAfter", ctx), ctx, "openAfter");
        if (const Value* types = findMember(obj, "locationTypesToClose")) {
            if (!types->IsArray())
                throw CustomErrors(ctx.where("locationTypesToClose") + ": expected an array, got " + typeName(*types));
            for (const Value& t : types->GetArray()) spec.locationTypes.push_back(legacyNumber<int>(t, ctx, "locationTypesToClose"));
        }
        return spec;
    }

    // ---- Typed rules ("type" member), read from the full-precision parse ----

    std::string typedString(const Value& obj, const char* member, const RuleContext& ctx, bool required, const std::string& dflt = "") {
        const Value* v = findMember(obj, member);
        if (v == nullptr) {
            if (required) throw CustomErrors(ctx.where(member) + ": missing");
            return dflt;
        }
        if (!v->IsString()) throw CustomErrors(ctx.where(member) + ": expected a string, got " + typeName(*v));
        return v->GetString();
    }

    double typedNumber(const Value& obj, const char* member, const RuleContext& ctx, bool required, double dflt = 0.0) {
        const Value* v = findMember(obj, member);
        if (v == nullptr) {
            if (required) throw CustomErrors(ctx.where(member) + ": missing");
            return dflt;
        }
        if (!v->IsNumber()) throw CustomErrors(ctx.where(member) + ": expected a number, got " + typeName(*v));
        return v->GetDouble();
    }

    long long typedInteger(const Value& obj, const char* member, const RuleContext& ctx, bool required, long long dflt = 0) {
        const Value* v = findMember(obj, member);
        if (v == nullptr) {
            if (required) throw CustomErrors(ctx.where(member) + ": missing");
            return dflt;
        }
        if (!v->IsNumber() || v->GetDouble() != static_cast<double>(static_cast<long long>(v->GetDouble())))
            throw CustomErrors(ctx.where(member) + ": expected an integer, got " + (v->IsNumber() ? std::to_string(v->GetDouble()) : typeName(*v)));
        return static_cast<long long>(v->GetDouble());
    }

    bool typedBool(const Value& obj, const char* member, const RuleContext& ctx, bool dflt) {
        const Value* v = findMember(obj, member);
        if (v == nullptr) return dflt;
        if (!v->IsBool()) throw CustomErrors(ctx.where(member) + ": expected true or false, got " + typeName(*v));
        return v->GetBool();
    }

    double inRange(double x, double lo, double hi, bool loOpen, const RuleContext& ctx, const char* member) {
        if (x < lo || x > hi || (loOpen && x == lo)) {
            std::ostringstream ss;
            ss << ctx.where(member) << ": " << x << " is outside " << (loOpen ? "(" : "[") << lo << ", " << hi << "]";
            throw CustomErrors(ss.str());
        }
        return x;
    }

    std::vector<int> typedLocationTypes(const Value& obj, const RuleContext& ctx, bool required) {
        std::vector<int> types;
        const Value* v = findMember(obj, "locationTypes");
        if (v == nullptr) {
            if (required) throw CustomErrors(ctx.where("locationTypes") + ": missing");
            return types;
        }
        if (!v->IsArray()) throw CustomErrors(ctx.where("locationTypes") + ": expected an array, got " + typeName(*v));
        for (const Value& t : v->GetArray()) {
            if (!t.IsNumber() || t.GetDouble() != static_cast<double>(static_cast<int>(t.GetDouble())) || t.GetDouble() < 0
                || t.GetDouble() > npi::maxLocationTypeId)
                throw CustomErrors(ctx.where("locationTypes") + ": entries must be location type ids between 0 and "
                                   + std::to_string(npi::maxLocationTypeId));
            types.push_back(static_cast<int>(t.GetDouble()));
        }
        if (required && types.empty()) throw CustomErrors(ctx.where("locationTypes") + ": must list at least one location type");
        return types;
    }

    // Array of integer ids in [lo, hi]; may be empty.
    std::vector<int> typedIdList(const Value& obj, const char* member, const RuleContext& ctx, int lo, int hi) {
        std::vector<int> ids;
        const Value* v = findMember(obj, member);
        if (v == nullptr) return ids;
        if (!v->IsArray()) throw CustomErrors(ctx.where(member) + ": expected an array, got " + typeName(*v));
        for (const Value& t : v->GetArray()) {
            if (!t.IsNumber() || t.GetDouble() != static_cast<double>(static_cast<int>(t.GetDouble())) || t.GetDouble() < lo
                || t.GetDouble() > hi)
                throw CustomErrors(ctx.where(member) + ": entries must be integers between " + std::to_string(lo) + " and " + std::to_string(hi));
            ids.push_back(static_cast<int>(t.GetDouble()));
        }
        return ids;
    }

    // "HH:MM" -> minutes after midnight
    unsigned typedTime(const Value& obj, const char* member, const RuleContext& ctx) {
        std::string t = typedString(obj, member, ctx, true);
        bool ok = t.size() == 5 && t[2] == ':' && std::isdigit(static_cast<unsigned char>(t[0])) && std::isdigit(static_cast<unsigned char>(t[1]))
                  && std::isdigit(static_cast<unsigned char>(t[3])) && std::isdigit(static_cast<unsigned char>(t[4]));
        unsigned h = ok ? unsigned(std::stoi(t.substr(0, 2))) : 0;
        unsigned m = ok ? unsigned(std::stoi(t.substr(3, 2))) : 0;
        if (!ok || h > 23 || m > 59) throw CustomErrors(ctx.where(member) + ": expected a time \"HH:MM\" (00:00-23:59), got \"" + t + "\"");
        return h * 60 + m;
    }

    void checkMembers(const Value& obj, const std::vector<const char*>& allowed, const RuleContext& ctx, const char* what) {
        for (auto it = obj.MemberBegin(); it != obj.MemberEnd(); ++it) {
            std::string key = it->name.GetString();
            if (!key.empty() && key[0] == '_') continue;// "_comment" and the like
            bool known = false;
            for (const char* a : allowed) known = known || key == a;
            if (!known) {
                std::string list;
                for (const char* a : allowed) list += std::string(list.empty() ? "" : ", ") + a;
                throw CustomErrors(ctx.where(nullptr) + ": unknown member '" + key + "' in " + what + " (allowed: " + list + ")");
            }
        }
    }

    npi::TriggerSpec typedTrigger(const Value& obj, const RuleContext& ctx) {
        const Value* v = findMember(obj, "trigger");
        if (v == nullptr) throw CustomErrors(ctx.where("trigger") + ": missing");
        if (!v->IsObject()) throw CustomErrors(ctx.where("trigger") + ": expected an object, got " + typeName(*v));
        const Value& t = *v;
        std::string type = typedString(t, "type", ctx, true);
        npi::TriggerSpec trig;
        if (type == "dateRange" && (findMember(t, "from") != nullptr || findMember(t, "to") != nullptr)) {
            if (findMember(t, "startDay") != nullptr || findMember(t, "durationDays") != nullptr)
                throw CustomErrors(ctx.where("trigger") + ": give either from/to (dates) or startDay/durationDays (days of the run), not both");
            checkMembers(t, { "type", "from", "to" }, ctx, "trigger");
            trig.type = npi::TriggerType::AfterDays;
            trig.dated = true;
            trig.from = calendar::parse(typedString(t, "from", ctx, true), ctx.where("trigger") + ", 'from'");
            trig.noEnd = findMember(t, "to") == nullptr;
            if (!trig.noEnd) {
                trig.to = calendar::parse(typedString(t, "to", ctx, true), ctx.where("trigger") + ", 'to'");
                if (trig.to < trig.from) throw CustomErrors(ctx.where("trigger") + ": 'to' is before 'from'");
            }
            trig.closeAfter = -1;
            trig.openAfter = 1;
        } else if (type == "dateRange") {
            checkMembers(t, { "type", "startDay", "durationDays" }, ctx, "trigger");
            trig.type = npi::TriggerType::AfterDays;
            trig.threshold = static_cast<double>(typedInteger(t, "startDay", ctx, true));
            trig.threshold2 = trig.threshold;
            trig.closeAfter = -1;
            long long duration = typedInteger(t, "durationDays", ctx, true);
            if (trig.threshold < 0 || duration <= 0 || duration > 2147483647LL)
                throw CustomErrors(ctx.where("trigger") + ": dateRange needs startDay >= 0 and durationDays >= 1");
            trig.openAfter = static_cast<int>(duration);
        } else if (type == "always") {
            checkMembers(t, { "type" }, ctx, "trigger");
            trig.type = npi::TriggerType::AfterDays;
            trig.threshold = 0.0;
            trig.threshold2 = 0.0;
            trig.closeAfter = -1;
            trig.openAfter = 2147483647;
            trig.always = true;
        } else if (type == "hospitalizedFraction" || type == "newDeadFraction") {
            checkMembers(t, { "type", "on", "onAfterDays", "off", "offAfterDays" }, ctx, "trigger");
            trig.type = type == "hospitalizedFraction" ? npi::TriggerType::HospitalizedFraction : npi::TriggerType::NewDeadFraction;
            trig.threshold = typedNumber(t, "on", ctx, true);
            trig.threshold2 = typedNumber(t, "off", ctx, true);
            long long onAfter = typedInteger(t, "onAfterDays", ctx, true);
            long long offAfter = typedInteger(t, "offAfterDays", ctx, true);
            if (onAfter <= 0 || offAfter <= 0 || onAfter > 100000 || offAfter > 100000)
                throw CustomErrors(ctx.where("trigger") + ": onAfterDays and offAfterDays must be at least 1");
            if (trig.threshold2 > trig.threshold)
                throw CustomErrors(ctx.where("trigger") + ": 'off' must not be above 'on'");
            trig.closeAfter = static_cast<int>(onAfter);
            trig.openAfter = static_cast<int>(offAfter);
        } else {
            throw CustomErrors(ctx.where("trigger") + ": unknown trigger type '" + type
                               + "' (known: dateRange, always, hospitalizedFraction, newDeadFraction)");
        }
        return trig;
    }

    npi::InterventionSpec readTypedRule(const Value& obj, const RuleContext& ctxIn) {
        RuleContext ctx = ctxIn;
        npi::InterventionSpec spec;
        spec.legacy = false;
        std::string type = typedString(obj, "type", ctx, true);
        spec.name = typedString(obj, "name", ctx, false, type);
        ctx.setName(spec.name);
        bool found = false;
        for (npi::Kind k : npi::allKinds) {
            if (type == npi::typeName(k)) {
                spec.kind = k;
                found = true;
            }
        }
        // Interventions that PanSim cannot represent: rejected with the reason (docs/INTERVENTIONS.md).
        if (type == "homeVisits")
            throw CustomErrors(ctx.where("type") + ": 'homeVisits' is not supported: PanSim has no household-to-household "
                                                   "visit event (visits are sampled as generic activity types)");
        if (type == "publicTransport")
            throw CustomErrors(ctx.where("type") + ": 'publicTransport' is not supported: PanSim has no transport location "
                                                   "type and no commute leg");
        if (!found) {
            std::string list;
            for (npi::Kind k : npi::allKinds) list += std::string(list.empty() ? "" : ", ") + npi::typeName(k);
            throw CustomErrors(ctx.where("type") + ": unknown intervention type '" + type + "' (known: " + list + ")");
        }
        spec.trigger = typedTrigger(obj, ctx);
        spec.conditionType = spec.trigger.type == npi::TriggerType::AfterDays ? "afterDays"
                             : spec.trigger.type == npi::TriggerType::HospitalizedFraction ? "hospitalizedFraction"
                                                                                            : "newDeadFraction";
        std::vector<const char*> common = { "type", "name", "trigger", "scope", "adherence" };
        if (const Value* scope = findMember(obj, "scope")) {
            if (!npi::acceptsScope(spec.kind))
                throw CustomErrors(ctx.where("scope") + ": not supported for type '" + type
                                   + "' (supported: closeLocations, masks, accessCertificate, capacityLimit, openingHours, stayHome, "
                                     "teleworking, curfew)");
            if (!scope->IsObject()) throw CustomErrors(ctx.where("scope") + ": expected an object {\"regions\": [...]}, got " + typeName(*scope));
            checkMembers(*scope, { "regions" }, ctx, "scope");
            const Value* regions = findMember(*scope, "regions");
            if (regions == nullptr || !regions->IsArray() || regions->Size() == 0)
                throw CustomErrors(ctx.where("scope") + ": 'regions' must be a non-empty array of region codes");
            for (const Value& r : regions->GetArray()) {
                if (!r.IsString() || r.GetStringLength() == 0)
                    throw CustomErrors(ctx.where("scope") + ": region codes must be non-empty strings");
                spec.scopeRegions.push_back(r.GetString());
            }
        }
        if (findMember(obj, "adherence") != nullptr) {
            if (!npi::acceptsAdherence(spec.kind))
                throw CustomErrors(ctx.where("adherence") + ": not supported for type '" + type
                                   + "' (supported: stayHome, curfew, accessCertificate)");
            spec.adherence = inRange(typedNumber(obj, "adherence", ctx, true), 0.0, 1.0, false, ctx, "adherence");
        }
        auto allow = [&](std::vector<const char*> extra) {
            extra.insert(extra.end(), common.begin(), common.end());
            checkMembers(obj, extra, ctx, "rule");
        };
        switch (spec.kind) {
        case npi::Kind::CloseLocations:
            allow({ "locationTypes", "enforceForWorkers" });
            spec.locationTypes = typedLocationTypes(obj, ctx, true);
            spec.enforceForWorkers = typedBool(obj, "enforceForWorkers", ctx, true);
            break;
        case npi::Kind::MasksLegacy:
            allow({ "multiplier" });
            spec.multiplier = inRange(typedNumber(obj, "multiplier", ctx, true), 0.0, 1e6, true, ctx, "multiplier");
            break;
        case npi::Kind::Curfew:
            allow({ "from", "until", "exemptAgentTypes" });
            spec.curfewFrom = typedTime(obj, "from", ctx);
            spec.curfewUntil = typedTime(obj, "until", ctx);
            if (findMember(obj, "exemptAgentTypes") != nullptr) spec.exemptAgentTypes = typedIdList(obj, "exemptAgentTypes", ctx, 1, 64);
            break;
        case npi::Kind::HolidayMode:
        case npi::Kind::QuarantineImmune:
        case npi::Kind::LockdownNonImmune: allow({}); break;
        case npi::Kind::QuarantinePolicy:
            allow({ "level", "revertOnEnd" });
            spec.level = static_cast<int>(typedInteger(obj, "level", ctx, true));
            inRange(spec.level, 0, 4, false, ctx, "level");
            spec.revertOnEnd = typedBool(obj, "revertOnEnd", ctx, true);
            break;
        case npi::Kind::SchoolAgeLimit: {
            allow({ "minAgeExcluded" });
            long long age = typedInteger(obj, "minAgeExcluded", ctx, true);
            inRange(static_cast<double>(age), 0, 255, false, ctx, "minAgeExcluded");
            spec.minAgeExcluded = static_cast<unsigned>(age);
            break;
        }
        case npi::Kind::SeedVariant: {
            allow({ "fraction", "variant" });
            spec.fraction = inRange(typedNumber(obj, "fraction", ctx, true), 0.0, 1.0, false, ctx, "fraction");
            long long variant = typedInteger(obj, "variant", ctx, true);
            inRange(static_cast<double>(variant), 0, 31, false, ctx, "variant");
            spec.variant = static_cast<int>(variant);
            break;
        }
        case npi::Kind::ReduceMovement:
            allow({ "fraction" });
            spec.fraction = inRange(typedNumber(obj, "fraction", ctx, true), 0.0, 1.0, false, ctx, "fraction");
            if (spec.fraction >= 1.0) throw CustomErrors(ctx.where("fraction") + ": must be below 1");
            break;
        case npi::Kind::Masks:
            allow({ "multiplier", "locationTypes" });
            spec.multiplier = inRange(typedNumber(obj, "multiplier", ctx, true), 0.0, 1.0, true, ctx, "multiplier");
            spec.locationTypes = typedLocationTypes(obj, ctx, true);
            break;
        case npi::Kind::Teleworking:
            allow({ "share", "includeEssential" });
            spec.share = inRange(typedNumber(obj, "share", ctx, true), 0.0, 1.0, false, ctx, "share");
            spec.includeEssential = typedBool(obj, "includeEssential", ctx, false);
            break;
        case npi::Kind::StayHome: {
            allow({ "target", "allowLocationTypes" });
            const Value* target = findMember(obj, "target");
            if (target == nullptr) throw CustomErrors(ctx.where("target") + ": missing");
            if (!target->IsObject()) throw CustomErrors(ctx.where("target") + ": expected an object, got " + typeName(*target));
            checkMembers(*target, { "ageMin", "ageMax", "preconditions", "agentTypes", "vaccinated" }, ctx, "target");
            bool hasSelector = findMember(*target, "ageMin") != nullptr || findMember(*target, "ageMax") != nullptr
                               || findMember(*target, "preconditions") != nullptr || findMember(*target, "agentTypes") != nullptr
                               || findMember(*target, "vaccinated") != nullptr;
            if (!hasSelector)
                throw CustomErrors(ctx.where("target") + ": give at least one of ageMin, ageMax, preconditions, agentTypes, vaccinated");
            if (findMember(*target, "vaccinated") != nullptr) spec.targetVaccinated = typedBool(*target, "vaccinated", ctx, false) ? 1 : 0;
            spec.targetAgeMin = static_cast<unsigned>(inRange(static_cast<double>(typedInteger(*target, "ageMin", ctx, false, 0)), 0, 255, false, ctx, "ageMin"));
            spec.targetAgeMax = static_cast<unsigned>(inRange(static_cast<double>(typedInteger(*target, "ageMax", ctx, false, 255)), 0, 255, false, ctx, "ageMax"));
            if (spec.targetAgeMin > spec.targetAgeMax) throw CustomErrors(ctx.where("target") + ": ageMin is above ageMax");
            if (findMember(*target, "preconditions") != nullptr) {
                spec.targetPreconditions = typedIdList(*target, "preconditions", ctx, 0, 31);
                if (spec.targetPreconditions.empty())
                    throw CustomErrors(ctx.where("preconditions") + ": must list at least one precondition");
            }
            if (findMember(*target, "agentTypes") != nullptr) {
                spec.targetAgentTypes = typedIdList(*target, "agentTypes", ctx, 1, 64);
                if (spec.targetAgentTypes.empty())
                    throw CustomErrors(ctx.where("agentTypes") + ": must list at least one agent type");
            }
            if (findMember(obj, "allowLocationTypes") != nullptr) {
                const Value& allowed = obj["allowLocationTypes"];
                if (!allowed.IsArray()) throw CustomErrors(ctx.where("allowLocationTypes") + ": expected an array");
                spec.allowLocationTypes = typedIdList(obj, "allowLocationTypes", ctx, 0, npi::maxLocationTypeId);
            }
            break;
        }
        case npi::Kind::AccessCertificate: {
            allow({ "locationTypes", "requires", "includeEssential" });
            spec.locationTypes = typedLocationTypes(obj, ctx, true);
            std::string req = typedString(obj, "requires", ctx, false, "vaccinated");
            if (req != "vaccinated" && req != "vaccinatedOrRecovered")
                throw CustomErrors(ctx.where("requires") + ": \"" + req + "\" is not supported; use \"vaccinated\" (at least one dose) or "
                                   "\"vaccinatedOrRecovered\". Access by negative test and certificate expiry are not modelled");
            spec.acceptRecovered = req == "vaccinatedOrRecovered";
            spec.includeEssential = typedBool(obj, "includeEssential", ctx, false);
            break;
        }
        case npi::Kind::CapacityLimit:
            if (findMember(obj, "maxPersons") != nullptr || findMember(obj, "m2PerPerson") != nullptr)
                throw CustomErrors(ctx.where(findMember(obj, "maxPersons") != nullptr ? "maxPersons" : "m2PerPerson")
                                   + ": absolute capacity caps are not supported yet: they need a deterministic per-location "
                                     "occupancy count in the movement kernel; use 'share' (share of normal occupancy)");
            allow({ "locationTypes", "share", "includeEssential" });
            spec.locationTypes = typedLocationTypes(obj, ctx, true);
            spec.share = inRange(typedNumber(obj, "share", ctx, true), 0.0, 1.0, true, ctx, "share");
            spec.includeEssential = typedBool(obj, "includeEssential", ctx, false);
            break;
        case npi::Kind::OpeningHours:
            allow({ "locationTypes", "closedFrom", "closedUntil", "includeEssential" });
            spec.locationTypes = typedLocationTypes(obj, ctx, true);
            spec.closedFrom = typedTime(obj, "closedFrom", ctx);
            spec.closedUntil = typedTime(obj, "closedUntil", ctx);
            if (spec.closedFrom == spec.closedUntil) throw CustomErrors(ctx.where("closedUntil") + ": must differ from 'closedFrom'");
            spec.includeEssential = typedBool(obj, "includeEssential", ctx, false);
            break;
        case npi::Kind::WorkContacts: {
            allow({ "contactsPerCase", "tracedShare", "days", "otherWorkplaces" });
            spec.contactsPerCase = inRange(typedNumber(obj, "contactsPerCase", ctx, true), 0.0, 1e6, false, ctx, "contactsPerCase");
            spec.tracedShare = inRange(typedNumber(obj, "tracedShare", ctx, false, 1.0), 0.0, 1.0, false, ctx, "tracedShare");
            const long long days = typedInteger(obj, "days", ctx, false, 10);
            inRange(static_cast<double>(days), 1, 365, false, ctx, "days");
            spec.contactDays = static_cast<unsigned>(days);
            spec.otherWorkplaces = typedBool(obj, "otherWorkplaces", ctx, false);
            break;
        }
        case npi::Kind::TestingProbabilities: {
            const char* fields[] = { "random", "home", "work", "school", "hospital", "nursingHome" };
            allow({ "random", "home", "work", "school", "hospital", "nursingHome", "revertOnEnd" });
            for (const char* f : fields) spec.testingProbabilities.push_back(inRange(typedNumber(obj, f, ctx, true), 0.0, 1.0, false, ctx, f));
            spec.revertOnEnd = typedBool(obj, "revertOnEnd", ctx, true);
            break;
        }
        }
        return spec;
    }

    // Checks that need the whole file.
    void checkRuleSet(const parser::ClosureRules& rules, const std::string& source) {
        // Days of the run and dates cannot be mixed in one file.
        int dayIdx = -1, dateIdx = -1;
        for (std::size_t i = 0; i < rules.rules.size(); i++) {
            const npi::InterventionSpec& r = rules.rules[i];
            if (r.trigger.type != npi::TriggerType::AfterDays || r.trigger.always) continue;
            int& first = r.trigger.dated ? dateIdx : dayIdx;
            if (first < 0) first = static_cast<int>(i);
        }
        if (dayIdx >= 0 && dateIdx >= 0)
            throw CustomErrors("closure rules file '" + source + "': rule #" + std::to_string(dayIdx) + " ('" + rules.rules[dayIdx].name
                               + "') counts days of the run and rule #" + std::to_string(dateIdx) + " ('" + rules.rules[dateIdx].name
                               + "') has dates; write all rules of a file in the same way (tools/days_to_dates.py converts)");
        // A kind is driven either by legacy rules (edge-triggered, as before) or by typed rules (recomputed from all
        // active typed rules every midnight), never by both.
        for (npi::Kind k : npi::allKinds) {
            int legacyIdx = -1, typedIdx = -1;
            for (std::size_t i = 0; i < rules.rules.size(); i++) {
                if (rules.rules[i].kind != k) continue;
                if (rules.rules[i].legacy && legacyIdx < 0) legacyIdx = static_cast<int>(i);
                if (!rules.rules[i].legacy && typedIdx < 0) typedIdx = static_cast<int>(i);
            }
            if (legacyIdx >= 0 && typedIdx >= 0)
                throw CustomErrors("closure rules file '" + source + "': rule #" + std::to_string(legacyIdx) + " ('"
                                   + rules.rules[legacyIdx].name + "') is a legacy rule and rule #" + std::to_string(typedIdx) + " ('"
                                   + rules.rules[typedIdx].name + "') a typed rule of the same kind (" + npi::typeName(k)
                                   + "); write all rules of one kind in the same format");
        }
        for (std::size_t i = 0; i < rules.rules.size(); i++) {
            const npi::InterventionSpec& r = rules.rules[i];
            if (r.legacy) continue;
            RuleContext ctx(source, i);
            ctx.setName(r.name);
            if (r.kind == npi::Kind::Curfew && r.curfewFrom == r.curfewUntil)
                throw CustomErrors(ctx.where("until") + ": must differ from 'from'");
        }
        std::vector<std::string> codes;
        for (const npi::InterventionSpec& r : rules.rules)
            for (const std::string& c : r.scopeRegions)
                if (std::find(codes.begin(), codes.end(), c) == codes.end()) codes.push_back(c);
        if (static_cast<int>(codes.size()) > npi::maxScopeCodes)
            throw CustomErrors("closure rules file '" + source + "': " + std::to_string(codes.size()) + " distinct region codes in 'scope'; at most "
                               + std::to_string(npi::maxScopeCodes) + " are supported");
        // masks and masksLegacy both rescale location infectiousness; they cannot be combined.
        bool anyMasks = false, anyMasksLegacy = false;
        for (const npi::InterventionSpec& r : rules.rules) {
            anyMasks = anyMasks || r.kind == npi::Kind::Masks;
            anyMasksLegacy = anyMasksLegacy || r.kind == npi::Kind::MasksLegacy;
        }
        if (anyMasks && anyMasksLegacy)
            throw CustomErrors("closure rules file '" + source + "': 'masks' rules cannot be combined with legacy 'Masks' / "
                               "'masksLegacy' rules (both rescale location infectiousness)");
        // Kinds without a natural "most restrictive" combination: the active rule listed last wins. Warn when two
        // date-range rules of such a kind overlap, since that is rarely intended.
        for (std::size_t i = 0; i < rules.rules.size(); i++) {
            const npi::InterventionSpec& a = rules.rules[i];
            if (a.legacy || (a.kind != npi::Kind::Curfew && a.kind != npi::Kind::TestingProbabilities && a.kind != npi::Kind::WorkContacts)) continue;
            for (std::size_t j = i + 1; j < rules.rules.size(); j++) {
                const npi::InterventionSpec& b = rules.rules[j];
                if (b.legacy || b.kind != a.kind) continue;
                bool overlap = true;
                // Dates are not days yet (resolveDates); both ends are included. A file cannot mix rules with dates and with days.
                if (a.trigger.dated && b.trigger.dated)
                    overlap = (b.trigger.noEnd || a.trigger.from <= b.trigger.to) && (a.trigger.noEnd || b.trigger.from <= a.trigger.to);
                else if (!a.trigger.always && !b.trigger.always && a.trigger.type == npi::TriggerType::AfterDays && b.trigger.type == npi::TriggerType::AfterDays)
                    overlap = a.trigger.threshold < b.trigger.threshold + b.trigger.openAfter
                              && b.trigger.threshold < a.trigger.threshold + a.trigger.openAfter;
                // Curfews in disjoint regions apply to different agents and do not compete.
                bool sharedScope = a.scopeRegions.empty() || b.scopeRegions.empty();
                for (const std::string& c : a.scopeRegions)
                    sharedScope = sharedScope || std::find(b.scopeRegions.begin(), b.scopeRegions.end(), c) != b.scopeRegions.end();
                overlap = overlap && sharedScope;
                if (overlap)
                    std::cerr << "Warning: closure rules file '" << source << "': rules #" << i << " ('" << a.name << "') and #" << j
                              << " ('" << b.name << "') of type " << npi::typeName(a.kind)
                              << " can be active on the same day for the same agents; the one listed later applies\n";
            }
        }
    }
}// namespace

namespace parser {
    ClosureRules readClosureRulesString(const std::string& json, const std::string& sourceName) {
        rapidjson::Document d;
        rapidjson::ParseResult ok = d.Parse(json.c_str());
        if (!ok) {
            std::cerr << "JSON parse error in closure rules file '" << sourceName << "' at line "
                      << std::count(json.begin(), json.begin() + ok.Offset(), '\n') + 1 << ": "
                      << rapidjson::GetParseError_En(ok.Code()) << '\n';
            exit(EXIT_FAILURE);
        }
        if (!d.IsObject())
            throw CustomErrors("closure rules file '" + sourceName + "': the top level must be an object with a 'rules' array");
        auto rulesIt = d.FindMember("rules");
        if (rulesIt == d.MemberEnd() || !rulesIt->value.IsArray())
            throw CustomErrors("closure rules file '" + sourceName + "': missing 'rules' array");

        // Typed rules are read from a second, full-precision parse, so that their numbers are rounded exactly as
        // std::stod rounds them. Legacy rules keep the default parse used by the generic decoder.
        rapidjson::Document dFull;
        dFull.Parse<rapidjson::kParseFullPrecisionFlag>(json.c_str());
        const Value& rulesFull = dFull["rules"];

        ClosureRules result;
        std::size_t missingThreshold2 = 0;
        for (rapidjson::SizeType index = 0; index < rulesIt->value.Size(); index++) {
            const Value& r = rulesIt->value[index];
            RuleContext ctx(sourceName, index);
            if (!r.IsObject()) throw CustomErrors(ctx.where(nullptr) + ": a rule must be an object, got " + typeName(r));
            if (r.HasMember("type")) {
                result.rules.push_back(readTypedRule(rulesFull[index], ctx));
            } else {
                bool noThreshold2 = false;
                result.rules.push_back(readLegacyRule(r, ctx, noThreshold2));
                if (noThreshold2) missingThreshold2++;
            }
        }
        checkRuleSet(result, sourceName);
        if (missingThreshold2 > 0)
            std::cerr << "Warning: " << missingThreshold2 << " rule(s) in closure rules file '" << sourceName
                      << "' have no 'threshold2'; using 0\n";
        return result;
    }

    void resolveDates(ClosureRules& rules, const calendar::Run& run, const std::string& sourceName) {
        for (npi::InterventionSpec& r : rules.rules) {
            npi::TriggerSpec& t = r.trigger;
            if (!t.dated) continue;
            run.need("closure rules file '" + sourceName + "'");
            // May be negative: a rule that began before the run is in force from day 0 for the rest of its time.
            t.threshold = static_cast<double>(run.day(t.from));
            t.threshold2 = t.threshold;
            t.openAfter = t.noEnd ? 2147483647 : static_cast<int>(t.to - t.from + 1);
        }
    }

    ClosureRules readClosureRulesFile(const std::string& fileName) {
        std::ifstream t(fileName.c_str());
        if (!t.is_open()) { throw init::BadInputFile(fileName); }
        std::string str((std::istreambuf_iterator<char>(t)), std::istreambuf_iterator<char>());
        return readClosureRulesString(str, fileName);
    }
}// namespace parser
