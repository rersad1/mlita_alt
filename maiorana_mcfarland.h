#ifndef MAIORANA_MCFARLAND_H
#define MAIORANA_MCFARLAND_H

#include <vector>
#include <string>
#include <iostream>
#include <random>
#include "types.h"

class MaioranaMcFarland {
private:
    int m;                    
    int size_m;               
    std::vector<int> permutation;  
    std::vector<bool> g_function;  
    std::mt19937 rng;

    bool hasAnnihilator(const std::vector<bool> &tt, int degree) const;

public:
    MaioranaMcFarland(int m_val);

    void generateRandomPermutation(unsigned int seed = 0);
    void generateRandomGFunction(unsigned int seed = 0);

    void setPermutation(const std::vector<int> &perm);
    void setGFunction(const std::vector<bool> &g);

    int getAlgebraicDegree() const;
    std::vector<bool> getANF() const;
    int computeANFDensity() const;
    int computeAlgebraicImmunity() const;

    void generateHighWeightPermutation(unsigned int seed);
    void generateWeightedANFFunction(int target_k, unsigned int seed);

    double computeFitness(const OptimizationParams &params) const;

    void generateGreedyOptimal(int num_trials, unsigned int seed);
    void hybridOptimization(const OptimizationParams &params);

    MCStatistics monteCarloValidation(int num_samples, double confidence_level, unsigned int seed);

    bool evaluate(int x, int y) const;
    std::vector<bool> getTruthTable() const;
   
    std::vector<long long> walshTransform() const;

    bool isBent() const;
    int getNonlinearity() const;

    void printTruthTable(std::ostream &out) const;
    void printInfo(std::ostream &out) const;
    void printWalshSpectrum(std::ostream &out) const;

    void saveFullReport(const std::string &filename) const;
    void saveTruthTable(const std::string &filename) const;
    void saveWalshSpectrum(const std::string &filename) const;

    int getM() const { return m; }
    int getSizeM() const { return size_m; }
};

#endif