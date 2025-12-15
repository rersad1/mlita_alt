#ifndef TYPES_H
#define TYPES_H

struct OptimizationParams
{
    double w_degree = 1.0;
    double w_immunity = 2.0;
    double w_density = 0.5;
    double T_initial = 100.0;
    double cooling_rate = 0.95;
    int max_iterations = 5000;
    int target_density = -1;
};

struct MCStatistics
{
    double mean_degree = 0;
    double std_degree = 0;
    double mean_immunity = 0;
    double std_immunity = 0;
    double mean_density = 0;
    double std_density = 0;
    int bent_count = 0;
    int total_samples = 0;
};

#endif
