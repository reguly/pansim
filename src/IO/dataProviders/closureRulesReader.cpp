#include "closureRulesReader.h"
#include "customExceptions.h"
#include "rapidjson/document.h"
#include "rapidjson/error/en.h"
#include <algorithm>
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

    // A rule without a "type" member: read the eight legacy members, dispatch on "name".
    npi::InterventionSpec readLegacyRule(const Value& obj, const RuleContext& ctxIn, bool& missingThreshold2) {
        RuleContext ctx = ctxIn;
        npi::InterventionSpec spec;
        spec.legacy = true;
        spec.name = legacyString(requireMember(obj, "name", ctx), ctx, "name");
        ctx.setName(spec.name);
        spec.kind = npi::legacyKindFromName(spec.name);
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
        spec.trigger.closeAfter = legacyNumber<int>(requireMember(obj, "closeAfter", ctx), ctx, "closeAfter");
        spec.trigger.openAfter = legacyNumber<int>(requireMember(obj, "openAfter", ctx), ctx, "openAfter");
        if (const Value* types = findMember(obj, "locationTypesToClose")) {
            if (!types->IsArray())
                throw CustomErrors(ctx.where("locationTypesToClose") + ": expected an array, got " + typeName(*types));
            for (const Value& t : types->GetArray()) spec.locationTypes.push_back(legacyNumber<int>(t, ctx, "locationTypesToClose"));
        }
        return spec;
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

        ClosureRules result;
        std::size_t missingThreshold2 = 0;
        std::size_t index = 0;
        for (const Value& r : rulesIt->value.GetArray()) {
            RuleContext ctx(sourceName, index);
            if (!r.IsObject()) throw CustomErrors(ctx.where(nullptr) + ": a rule must be an object, got " + typeName(r));
            bool noThreshold2 = false;
            result.rules.push_back(readLegacyRule(r, ctx, noThreshold2));
            if (noThreshold2) missingThreshold2++;
            index++;
        }
        if (missingThreshold2 > 0)
            std::cerr << "Warning: " << missingThreshold2 << " rule(s) in closure rules file '" << sourceName
                      << "' have no 'threshold2'; using 0\n";
        return result;
    }

    ClosureRules readClosureRulesFile(const std::string& fileName) {
        std::ifstream t(fileName.c_str());
        if (!t.is_open()) { throw init::BadInputFile(fileName); }
        std::string str((std::istreambuf_iterator<char>(t)), std::istreambuf_iterator<char>());
        return readClosureRulesString(str, fileName);
    }
}// namespace parser
