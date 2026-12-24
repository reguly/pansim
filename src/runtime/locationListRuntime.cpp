#include "locationList.h"

#include "simulation.h"
#include "configTypes.h"

template<typename SimulationType>
void LocationsList<SimulationType>::initLocationTypes(const parser::LocationTypes& inputData) {
    for (auto& type : inputData.types) {
        generalLocationTypes.emplace(std::make_pair(type.ID, std::move(type.name)));
    }
    unsigned cemeteryTypeID = generalLocationTypes.rbegin()->first + 1;
    generalLocationTypes.emplace(std::make_pair(cemeteryTypeID, "cemetery"));
}

template<typename SimulationType>
void LocationsList<SimulationType>::initializeArgs(const cxxopts::ParseResult& result) {
    try {
        tracked = result["trace"].as<unsigned>();
    } catch (std::exception&) {
        tracked = std::numeric_limits<unsigned>::max();
    }
}

template<typename SimulationType>
unsigned LocationsList<SimulationType>::initLocations(const population::Locations& inputData, const parser::LocationTypes& locTypes) {
    const std::size_t n = inputData.size();
    for (const auto& d : inputData.duplicates) {
        if (inputData.type[d.first] != inputData.type[d.second]) {
            printf("Location with ID %s already exists with mismatching type %d and %d\n",
                inputData.names.name(d.first).c_str(),
                inputData.type[d.first],
                inputData.type[d.second]);
        }
    }

    thrust::host_vector<TypeOfLocation> locType_h(inputData.type.begin(), inputData.type.end());
    thrust::host_vector<PositionType> position_h(n);
    thrust::host_vector<float> infectiousness_h(inputData.infectious.begin(), inputData.infectious.end());
    thrust::host_vector<unsigned> areas_h(inputData.area.begin(), inputData.area.end());
    thrust::host_vector<bool> states_h(n);
    thrust::host_vector<unsigned> capacity_h(inputData.capacity.begin(), inputData.capacity.end());
    thrust::host_vector<uint8_t> essential_h(inputData.essential.begin(), inputData.essential.end());
    thrust::host_vector<unsigned> quarantineUntil_h(n, 0u);
    thrust::host_vector<unsigned> schools_h;
    thrust::host_vector<unsigned> classrooms_h;
    thrust::host_vector<unsigned> classroomOffsets_h;

    reserve(n + 1);
    for (unsigned i = 0; i < n; i++) {
        position_h[i] = PositionType{ inputData.lat[i], inputData.lon[i] };
        states_h[i] = inputData.open[i] != 0;
        if (locType_h[i] == locTypes.classroom) { classrooms_h.push_back(i); }
        if (locType_h[i] == locTypes.school) { schools_h.push_back(i); }
    }

    locType_h.push_back(generalLocationTypes.rbegin()->first);
    position_h.push_back(PositionType{ 0, 0 });
    infectiousness_h.push_back(0.0f);
    areas_h.push_back(std::numeric_limits<unsigned>::max());
    states_h.push_back(true);
    capacity_h.push_back(std::numeric_limits<unsigned>::max());
    essential_h.push_back(1);

    thrust::host_vector<unsigned> schoolIdForClassroom(classrooms_h.size());
    for (unsigned i = 0; i < classrooms_h.size(); i++) {
        const std::string s = inputData.names.name(classrooms_h[i]);
        size_t pos = s.find('_');
        if (pos != std::string::npos) {
            std::string schoolid = s.substr(pos + 1);
            const unsigned school = inputData.names.find(schoolid);
            if (school != population::kNone) {
                schoolIdForClassroom[i] = school;
            } else {
                throw CustomErrors(
                    "classroom id does not have class_school structure: " + s + " school ID not found " + schoolid);
            }
        } else {
            throw CustomErrors("classroom id does not have class_school structure " + s);
        }
    }
    thrust::stable_sort_by_key(schoolIdForClassroom.begin(), schoolIdForClassroom.end(), classrooms_h.begin());
    for (unsigned i = 0; i < schools_h.size(); i++) {
        auto it = std::lower_bound(schoolIdForClassroom.begin(), schoolIdForClassroom.end(), schools_h[i]);// sorted just before
        if (it != schoolIdForClassroom.end() && *it == schools_h[i]) {
            classroomOffsets_h.push_back(std::distance(schoolIdForClassroom.begin(), it));
        } else {
            if (classroomOffsets_h.size() == 0) {
                classroomOffsets_h.push_back(0);
            }
            classroomOffsets_h.push_back(classroomOffsets_h[classroomOffsets_h.size() - 1]);
        }
    }
    classroomOffsets_h.push_back(schoolIdForClassroom.size());
    schools = schools_h;
    classrooms = classrooms_h;
    classroomOffsets = classroomOffsets_h;
    locType = locType_h;
    position = position_h;
    infectiousness = infectiousness_h;
    areas = areas_h;
    states = states_h;
    capacity = capacity_h;
    essential = essential_h;
    quarantineUntil = quarantineUntil_h;

    closedUntil.resize(capacity.size());
    thrust::fill(closedUntil.begin(), closedUntil.end(), 0);

    return locType.size() - 1;
}

template<typename SimulationType>
void LocationsList<SimulationType>::initialize() {
    auto agents = SimulationType::AgentListType::getInstance();
    locationAgentList.resize(agents->location.size());
    locationIdsOfAgents.resize(agents->location.size());
    locationListOffsets.resize(position.size() + 1);
    Util::updatePerLocationAgentLists(agents->location, locationIdsOfAgents, locationAgentList, locationListOffsets);
}

template<typename SimulationType>
const std::vector<unsigned>& LocationsList<SimulationType>::refreshAndGetStatistic() {
    return globalStats.refreshandGetAfterMidnight();
}

template class LocationsList<config::Simulation_t>;
