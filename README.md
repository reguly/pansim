# PanSim (v2.0)
PanSim is a pandemic simulation framework of PPCU university, developed as part of the National Lab of Health Security. It uses agent-based modelling to simulate the spread of the disease. Every agent represents a person, which has movement depending on its schedule and locations. Infectiousness is spreading between agents in the same locations in a stochastic way. The main goal and the default parameters are specialized for COVID-19, but with suitable parameters it can be applied to other respiratory epidemics.

> **PanSim v2.0 breaking changes:** v2.0 replaces the legacy disease engine and default parameters with a literature-grounded COVID-19 disease model (odds-scale variant severity, exponential immunity waning, `7×7` cross-protection, breakthrough transmission reduction, overdispersed shedding, 6-class EHIS 2019 comorbidities, and bug fixes). Outputs are intentionally incompatible with PanSim v1.x. See [docs/V2_DISEASE_MODEL.md](docs/V2_DISEASE_MODEL.md) for a summary of what changed and [INPUTS.md](INPUTS.md) for the authoritative CLI reference.

## Technical parameters
The simulation can be run on CPU only using OpenMP to accelerate or it can also use CUDA capable GPU. On a larger 16 GB RAM GPU we can simulate up to 50 million agents, but even on a smaller regular GPU a few million agent can be simulated safely.

## Usage
Don't forget to clone with *--recursive* or run:
> git submodule update --init

### **Input options**
Details about the format and contents in input json files are discussed [here](inputFiles/README.md)
|short|long|details
|--- | --- | ---
|  -w| --weeks                   | Length of simulation in weeks (default: 12); --startDate YYYY-MM-DD with --endDate YYYY-MM-DD instead: see INPUTS.md, "Dates"
|  -t| --deltat                  | Length of timestep in minutes (default: 10)
|  -n| --numagents               | Number of agents (default: -1)
|  -N| --numlocs                 | Number of dummy locations (default: -1)
|  -P| --progression             | Path to the config file for the progression matrices. (default: `inputConfigFiles/progressions_grounded/transition_config.json`)
|  -a| --agents                  | Agents file, for all person in the experiment. (default: inputRealExample/agents.json)
|  -A| --agentTypes              | List and schedule of all type fo agents. (default: inputConfigFiles/agentTypes.json)
|  -l| --locations               | List of all locations in the simulation. (default: inputRealExample/locations.json)
|    | --savePopulation          | Write the agents and locations that were read to this binary file, which loads faster (default: "")
|    | --population              | Binary population file from --savePopulation, read in place of the agents and locations files (default: "")
|  -L| --locationTypes           | List of all type of locations (default: inputConfigFiles/locationTypes.json)
|  -p| --parameters              | List of all general parameters for the simulation except the progression data. (default: `inputConfigFiles/parameters_grounded.json`)
|  -c| --configRandom            | Config file for random initialization. (default: inputConfigFiles/configRandom.json)
|    | --closures                | List of closure rules. (default: inputConfigFiles/closureRules.json)
|  -r| --randomStates            | Change the states from the agents file with the configRandom file's stateDistribution.
|    | --outAgentStat            | name of the agent stat output file, if not set there will be no print (default: "")
|    | --seed                    | Base RNG seed used for deterministic random streams
|    | --threads                 | Override the OpenMP thread count before simulation setup
|    | --diags                   | level of diagnositcs to print (default: 0)
|    | --otherDisease            | Enable (1) or disable (0) hospital stays for causes other than COVID (default: 1)
|    | --otherDiseaseRates       | JSON file with these stays by age and sex (default: inputConfigFiles/otherHospitalStays_HU2019.json)
|    | --infectiousnessMultiplier      | infectiousness multiplier for different strains of tje virus (default: 1.0)
|  -k| --infectionCoefficient    | Infection: >0 :infectiousness coefficient (default: 0.000374395)
|    | --dumpLocationInfections  | Dump per-location statistics every N timestep  (default: 0)
|    | --diseaseProgressionScaling  | Per-strain hospitalization scaling at `I3/I4 -> I5_h/I6_h` (linear default or odds-scale via `--variantSeverityMode odds`; see [INPUTS.md](INPUTS.md) for `--diseaseProgressionSymptScaling`, `--diseaseProgressionICUScaling`, `--diseaseProgressionDeathScaling`, overdispersion, immunity waning, and tracing flags)
|    | --dumpLocationInfectiousList | Dump per-location list of infectious people (default: "")
|    | --trace                   | Trace movements of agent (default: 4294967295)
|    | --quarantinePolicy        | Quarantine policy: 0 - None, 1 - Agent only, 2 - Agent and household, 3 - + classroom/work, 4 - + school (default: 3)
|    | --quarantineLength        | Length of quarantine in days (default: 10)
|    | --workQuarantine          | A case at work: contacts - its contacts are quarantined, the site stays open; site - everybody there is, as before December 2026 (default: contacts)
|    | --workContacts            | Close contacts at work per case; see also --workContactsTraced, --workContactsDays, --workContactsEverywhere (default: 5)
|    | --staffReturnTests        | Days of tests after which staff of care homes, hospitals and wards return early from quarantine, e.g. 4,6,10 (default: none)
|    | --testingProbabilities    | Testing probabilities for random, if someone else was diagnosed at home/work/school, and random for hospital workers: comma-delimited string random,home,work,school,hospital,nurseryHome (default: 0.00005,0.01,0.0005,0.0005,0.005,0.05)
|    | --testingRepeatDelay      | Minimum number of days between taking tests (default: 5)
|    | --testingMethod           | default method for testing. Can be PCR (default) on antigen. Accuracies are provided in progression json input (default: PCR)
|    | --enableClosures          | Enable(1)/disable(0) closure rules defined in closureRules.json (default: 1)
|    | --disableTourists         | enable or disable tourists (default: 1)
|    | --immunizationStart       | first day of immunization: days into the simulation, or a date YYYY-MM-DD (default: 96)
|    | --immunizationsPerDay     | number of immunizations per day (default: 0)
|    | --immunizationOrder       | Order of immunization (starting at 1, 0 to skip) for agents in different categories health workers, nursery home worker/resident, 60+, 18-60 with underlying condition, essential worker, 18+ (default: 1,2,3,4,5,6)
|  -h| --help                    | Print usage
|    | --version| 

### **Using Docker image**
There are many ways to run this simulation. There are ready to use docker images at [khbence/covid_ppcu](https://hub.docker.com/r/khbence/covid_ppcu).

To run on CPU and accelerate it using OpenMP use the following command:
> docker run khbence/covid_ppcu:cpu *args...*

To utilise CUDA capable GPU: *(this version will be available soon, now you have to build from source for GPU)*
> docker run khbence/covid_ppcu:gpu *args...*

The images contain the inputFiles directory with the default config files, but be aware that a docker container not going to see the directories of the host system by default (for example for input and output). For that you need to [mount](https://docs.docker.com/storage/bind-mounts/) the needed directories.

If you want to create your own image from this project, you can use the make commands from the [Makefile](Makefile). Use dbuildCPU/dbuildGPU to build and then use similar docker run commands with the created images names, which is the same as the ones from the Docker Hub links above.
> make dbuildCPU

*or*

> make dbuildGPU

### **Using local source build**
Use the [Makefile](Makefile) to build it for GPU or CPU, run the buildCPU or buildGPU. The compiler need to be C++17 with OpenMP capabilities and the CUDA Toolkit for CUDA-GPU builds. 
> make buildCPU

*or*

> make buildGPU

For deterministic CPU runs, use a fixed seed and a single thread. Example:
> ./build_cpu/panSim --seed 1234 --threads 1 -n 1000 -N 100 -w 1 --outAgentStat stats.json

For deterministic GPU runs, use a fixed seed and build with the deterministic reduction path:
> cmake .. -DUSE_GPU=ON -DGPU_ATOMICS=OFF

The default GPU build keeps `-DGPU_ATOMICS=ON` for throughput. Determinism checks should explicitly configure `-DGPU_ATOMICS=OFF`.

For a reference-based determinism regression test, configure with testing enabled and run:
> cmake .. -DUSE_GPU=OFF -DENABLE_TESTING=ON -DCMAKE_CXX_FLAGS="-I/usr/local/cuda/targets/x86_64-linux/include/cccl/"
> ctest --output-on-failure -R deterministic_cpu_reference

The reference fixture lives in [test/reference](test/reference) and is defined for `--seed 1234 --threads 1`.

### **Parameters for Szeged simulation**
To run a simplified Szeged simulation with a default scenario, use the following arguments:

> ./pansim -w 52 --mutationMultiplier 1.66 --immunizationStart 100 --immunizationsPerDay 360 --mutationProgressionScaling 1.2 -r

## Input files
The inputConfigFiles directory contains good COVID-19 specific defaults and general location and agent types. There are simplified locations and agents example files for the town of Szeged (Southern Hungary), uncompress it before use. If you use local or downloaded Docker image, then it will already contain it or uncompress it automatically during docker build.

If you want to generate random amount of agents and locations use the -n and -N flags described above.

## Matlab interface

If matlab is detected, CMake will build a shared library (mex) that can be used from Matlab. The matlab script in the 'matlab' directory named run_cpp.m shows an example of how to use the mex file. The script will run the simulation with a few non-default parameters, and trigger a set of closures. You have to run this script from the root directory of the project. In order to have matlab find the .m files, you have to add the 'matlab' directory to the matlab path, as well as your build directory, containing mexPanSim.mexa64. For example, if you are using the default build directory, you can run the following commands from the root directory of the project:
> addpath('matlab')
> addpath('build')

# License
Shield: [![CC BY 4.0][cc-by-shield]][cc-by]

This work is licensed under a
[Creative Commons Attribution 4.0 International License][cc-by].

[![CC BY 4.0][cc-by-image]][cc-by]

[cc-by]: http://creativecommons.org/licenses/by/4.0/
[cc-by-image]: https://i.creativecommons.org/l/by/4.0/88x31.png
[cc-by-shield]: https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg

# Acknowledgements
PanSim was developed as part of the National Laboratory for Health Security project, supported by the National Research, Development and Innovation Office, Hungary , grants RRF-2.3.1-21-2022-00006
![Szecsenyi](logo.jpg)
