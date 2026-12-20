#ifndef CONFIG_H
#define CONFIG_H

#include <string>
#include <stdexcept>
#include <yaml-cpp/yaml.h>

#include "PositionSampler.h"

struct Config {

    std::string nucleusName;
    double sourceRadius;
    std::string inputPtHistogramFile;
    std::string inputPtHistogramName;
    std::string outputFile;

    int nEvents = static_cast<int>(1e7);
    int nThreads = 1;
    int randomSeed = 42;

    std::string wignerHistFile{};   // if non-empty, use HistogramWigner instead of GaussianWigner
    std::string wignerHistName{};

    Source::CentralityClass centrality = Source::CentralityClass::AllCentralities;

    void loadFromFile(const std::string& filename) {
        YAML::Node config = YAML::LoadFile(filename);

        if (!config["nucleusName"] || !config["sourceRadius"] || !config["inputPtHistogramFile"] || !config["inputPtHistogramName"] || !config["outputFile"]) {
            throw std::invalid_argument("Config: missing required configuration parameters in " + filename);
        }

        nucleusName = config["nucleusName"].as<std::string>();
        sourceRadius = config["sourceRadius"].as<double>();
        inputPtHistogramFile = config["inputPtHistogramFile"].as<std::string>();
        inputPtHistogramName = config["inputPtHistogramName"].as<std::string>();
        outputFile = config["outputFile"].as<std::string>();
        if (config["nEvents"]) {
            nEvents = config["nEvents"].as<int>();
        }
        if (config["nThreads"]) {
            nThreads = config["nThreads"].as<int>();
        }
        if (config["randomSeed"]) {
            randomSeed = config["randomSeed"].as<int>();
        }
        if (config["wignerHistFile"]) {
            wignerHistFile = config["wignerHistFile"].as<std::string>();
            wignerHistName = config["wignerHistName"].as<std::string>();
        }
        if (config["centrality"]) {
            const int _centrality = config["centrality"].as<int>();
            if (_centrality < 0 || _centrality > static_cast<int>(Source::CentralityClass::AllCentralities)) {
                throw std::invalid_argument("Config: invalid centrality value in " + filename);
            }
            centrality = static_cast<Source::CentralityClass>(_centrality);
        }
    }

};

#endif // CONFIG_H