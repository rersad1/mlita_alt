#include "maiorana_mcfarland.h"
#include "boolean_utils.h"
#include <fstream>
#include <random>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ctime>
#include <numeric>
#include <iostream>

using namespace BooleanUtils;

MaioranaMcFarland::MaioranaMcFarland(int m_val) : m(m_val), size_m(1 << m_val), rng(std::random_device{}()) {
    permutation.resize(size_m);
    g_function.resize(size_m);
    for (int i = 0; i < size_m; i++)
        permutation[i] = i;
    std::fill(g_function.begin(), g_function.end(), false);
}

bool MaioranaMcFarland::hasAnnihilator(const std::vector<bool> &tt, int degree) const {
    int n = 2 * m;
    int size = 1 << n;
    std::vector<int> support;
    for (int i = 0; i < size; ++i)
        if (tt[i])
            support.push_back(i);
    if (support.empty())
        return true;

    std::vector<int> monomials;
    for (int i = 0; i < size; ++i)
        if (hammingWeight(i) <= degree)
            monomials.push_back(i);

    int rows = support.size();
    int cols = monomials.size();

    std::vector<std::vector<int>> matrix(rows, std::vector<int>(cols));
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            matrix[r][c] = ((support[r] & monomials[c]) == monomials[c]) ? 1 : 0;
        }
    }
    return computeRank(matrix) < cols;
}

void MaioranaMcFarland::generateRandomPermutation(unsigned int seed) {
    if (seed != 0)
        rng.seed(seed);
    std::shuffle(permutation.begin(), permutation.end(), rng);
}

void MaioranaMcFarland::generateRandomGFunction(unsigned int seed) {
    if (seed != 0)
        rng.seed(seed);
    std::uniform_int_distribution<int> dist(0, 1);
    for (int i = 0; i < size_m; i++)
        g_function[i] = dist(rng);
}

void MaioranaMcFarland::setPermutation(const std::vector<int> &perm) {
    if (perm.size() != static_cast<size_t>(size_m)) {
        std::cerr << "Ошибка: размер перестановки должен быть " << size_m << std::endl;
        return;
    }
    std::vector<bool> check(size_m, false);
    for (int val : perm) {
        if (val < 0 || val >= size_m || check[val]) {
            std::cerr << "Ошибка: вектор не является валидной перестановкой!" << std::endl;
            return;
        }
        check[val] = true;
    }
    permutation = perm;
}

void MaioranaMcFarland::setGFunction(const std::vector<bool> &g) {
    if (g.size() != static_cast<size_t>(size_m)) {
        std::cerr << "Ошибка: размер функции g должен быть " << size_m << std::endl;
        return;
    }
    g_function = g;
}

int MaioranaMcFarland::getAlgebraicDegree() const {
    int deg_g = calculateBooleanDegree(g_function, m);
    int max_deg_pi = 0;
    for (int bit = 0; bit < m; ++bit) {
        std::vector<bool> component(size_m);
        for (int i = 0; i < size_m; ++i) {
            component[i] = (permutation[i] >> bit) & 1;
        }
        int deg_pi_i = calculateBooleanDegree(component, m);
        if (deg_pi_i > max_deg_pi)
            max_deg_pi = deg_pi_i;
    }
    return std::max(deg_g, max_deg_pi + 1);
}

std::vector<bool> MaioranaMcFarland::getANF() const {
    std::vector<bool> anf = getTruthTable();
    int n = 2 * m;
    int size = 1 << n;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < size; ++j) {
            if ((j >> i) & 1)
                anf[j] = anf[j] ^ anf[j ^ (1 << i)];
        }
    }
    return anf;
}

int MaioranaMcFarland::computeANFDensity() const {
    std::vector<bool> anf = getANF();
    int density = 0;
    for (bool bit : anf)
        if (bit)
            density++;
    return density;
}

int MaioranaMcFarland::computeAlgebraicImmunity() const {
    int n = 2 * m;
    if (n > 9) {
        return -1;
    }

    std::vector<bool> tt = getTruthTable();
    int max_ai = (n + 1) / 2;
    int ai_f = max_ai + 1;
    for (int d = 1; d <= max_ai; ++d) {
        if (hasAnnihilator(tt, d)) {
            ai_f = d;
            break;
        }
    }
    std::vector<bool> inv_tt = tt;
    inv_tt.flip();
    int ai_inv_f = max_ai + 1;
    for (int d = 1; d <= max_ai; ++d) {
        if (hasAnnihilator(inv_tt, d)) {
            ai_inv_f = d;
            break;
        }
    }
    return std::min(ai_f, ai_inv_f);
}

void MaioranaMcFarland::generateHighWeightPermutation(unsigned int seed) {
    if (seed != 0)
        rng.seed(seed);
    std::vector<int> best_perm = permutation;
    int max_weight = 0;
    for (int k = 0; k < 20; ++k) {
        std::iota(permutation.begin(), permutation.end(), 0);
        std::shuffle(permutation.begin(), permutation.end(), rng);
        int current_weight = 0;
        for (int val : permutation)
            current_weight += hammingWeight(val);
        if (current_weight > max_weight) {
            max_weight = current_weight;
            best_perm = permutation;
        }
    }
    permutation = best_perm;
}

void MaioranaMcFarland::generateWeightedANFFunction(int target_k, unsigned int seed) {
    if (seed != 0)
        rng.seed(seed);
    std::vector<bool> anf(size_m, false);
    std::vector<int> indices(size_m);
    std::iota(indices.begin(), indices.end(), 0);
    std::shuffle(indices.begin(), indices.end(), rng);
    for (int i = 0; i < target_k && i < size_m; ++i)
        anf[indices[i]] = true;
    g_function = anf;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < size_m; ++j) {
            if ((j >> i) & 1)
                g_function[j] = g_function[j] ^ g_function[j ^ (1 << i)];
        }
    }
}

double MaioranaMcFarland::computeFitness(const OptimizationParams &params) const {
    double fitness = params.w_degree * getAlgebraicDegree();

    int ai = computeAlgebraicImmunity();
    if (ai != -1) {
        fitness += params.w_immunity * ai;
    }

    int density = computeANFDensity();
    if (params.target_density > 0) {
        fitness -= 10.0 * std::abs(density - params.target_density);
    }
    else {
        fitness += params.w_density * density;
    }
    return fitness;
}

void MaioranaMcFarland::generateGreedyOptimal(int num_trials, unsigned int seed) {
    if (seed != 0)
        rng.seed(seed);
    std::vector<int> best_perm = permutation;
    std::vector<bool> best_g = g_function;
    double best_fit = -1e9;
    OptimizationParams p;
    for (int i = 0; i < num_trials; ++i) {
        generateHighWeightPermutation(0);
        generateRandomGFunction(0);
        double fit = computeFitness(p);
        if (fit > best_fit) {
            best_fit = fit;
            best_perm = permutation;
            best_g = g_function;
        }
    }
    permutation = best_perm;
    g_function = best_g;
}

void MaioranaMcFarland::hybridOptimization(const OptimizationParams &params) {
    std::cout << "Запуск гибридной оптимизации..." << std::endl;
    std::uniform_real_distribution<double> dist_real(0.0, 1.0);
    std::uniform_int_distribution<int> dist_idx(0, size_m - 1);
    std::uniform_int_distribution<int> dist_g_idx(0, size_m - 1);

    if (params.target_density > 0) {
        generateWeightedANFFunction(params.target_density, 0);
    } 
    else {
        generateGreedyOptimal(10, 0);
    }

    double current_fitness = computeFitness(params);
    double best_fitness = current_fitness;
    std::vector<int> best_perm = permutation;
    std::vector<bool> best_g = g_function;
    double temperature = params.T_initial;

    for (int i = 0; i < params.max_iterations; ++i) {
        std::vector<int> old_perm = permutation;
        std::vector<bool> old_g = g_function;

        int idx1 = dist_idx(rng);
        int idx2 = dist_idx(rng);
        while (idx1 == idx2)
            idx2 = dist_idx(rng);
        std::swap(permutation[idx1], permutation[idx2]);

        int g_flips = (dist_real(rng) > 0.5) ? 1 : 2;
        for (int k = 0; k < g_flips; ++k) {
            int idx = dist_g_idx(rng);
            g_function[idx] = !g_function[idx];
        }

        double new_fitness = computeFitness(params);
        double delta = new_fitness - current_fitness;

        if (delta >= 0 || std::exp(delta / temperature) > dist_real(rng)) {
            current_fitness = new_fitness;
            if (current_fitness > best_fitness) {
                best_fitness = current_fitness;
                best_perm = permutation;
                best_g = g_function;
            }
        }
        else {
            permutation = old_perm;
            g_function = old_g;
        }
        temperature *= params.cooling_rate;
    }
    permutation = best_perm;
    g_function = best_g;
    std::cout << "Оптимизация завершена, оценка качества: " << best_fitness << std::endl;
}

MCStatistics MaioranaMcFarland::monteCarloValidation(int num_samples, double confidence_level, unsigned int seed) {
    (void)confidence_level;
    if (seed != 0)
        rng.seed(seed);
    MCStatistics stats = {0, 0, 0, 0, 0, 0, 0, 0};
    std::vector<double> degrees, immunities, densities;

    std::ofstream log_file("monte_carlo_log.txt");
    if (log_file.is_open()) {
        log_file << "Sample\tIsBent\tDegree\tAI\tDensity" << std::endl;
    }

    for (int i = 0; i < num_samples; ++i) {
        generateHighWeightPermutation(0);
        generateRandomGFunction(0);

        bool bent = isBent();
        int deg = 0;
        int ai = -1;
        int dens = 0;

        if (bent) {
            stats.bent_count++;
            deg = getAlgebraicDegree();
            degrees.push_back(deg);
            ai = computeAlgebraicImmunity();
            if (ai != -1)
                immunities.push_back(ai);
            dens = computeANFDensity();
            densities.push_back(dens);
        }

        if (log_file.is_open()) {
            log_file << i << "\t" << (bent ? 1 : 0) << "\t" << deg << "\t" << ai << "\t" << dens << std::endl;
        }
    }
    stats.total_samples = num_samples;

    auto calc_stats = [&](const std::vector<double> &v, double &mean, double &std_dev) {
        if (v.empty())
            return;
        double sum = std::accumulate(v.begin(), v.end(), 0.0);
        mean = sum / v.size();
        double sq_sum = std::inner_product(v.begin(), v.end(), v.begin(), 0.0);
        std_dev = std::sqrt(std::max(0.0, sq_sum / v.size() - mean * mean));
    };

    calc_stats(degrees, stats.mean_degree, stats.std_degree);
    calc_stats(immunities, stats.mean_immunity, stats.std_immunity);
    calc_stats(densities, stats.mean_density, stats.std_density);

    if (log_file.is_open()) {
        log_file << "\nСтатистика" << std::endl;
        log_file << "Всего образцов: " << stats.total_samples << std::endl;
        log_file << "Бент-функций: " << stats.bent_count << std::endl;
        log_file << "Средняя степень: " << stats.mean_degree << " (стандартное отклонение: " << stats.std_degree << ")" << std::endl;
        log_file << "Средний AI: " << stats.mean_immunity << " (стандартное отклонение: " << stats.std_immunity << ")" << std::endl;
        log_file << "Средняя плотность: " << stats.mean_density << " (стандартное отклонение: " << stats.std_density << ")" << std::endl;
        log_file.close();
    }

    std::cout << "Выполнение Monte Carlo завершено. Результаты сохранены в monte_carlo_log.txt" << std::endl;

    return stats;
}

bool MaioranaMcFarland::evaluate(int x, int y) const {
    int pi_y = permutation[y];
    bool scalar_prod = dotProduct(x, pi_y);
    bool g_y = g_function[y];
    return scalar_prod ^ g_y;
}

std::vector<bool> MaioranaMcFarland::getTruthTable() const {
    int n = 2 * m;
    int total_size = 1 << n;
    std::vector<bool> truth_table(total_size);
    for (int input = 0; input < total_size; input++) {
        int y = input & ((1 << m) - 1);
        int x = (input >> m) & ((1 << m) - 1);
        truth_table[input] = evaluate(x, y);
    }
    return truth_table;
}

std::vector<long long> MaioranaMcFarland::walshTransform() const {
    std::vector<bool> tt = getTruthTable();
    int n = 2 * m;
    int size = 1 << n;
    std::vector<long long> walsh(size);

    for (int i = 0; i < size; i++)
        walsh[i] = tt[i] ? -1 : 1;

    for (int len = 1; len < size; len <<= 1) {
        for (int i = 0; i < size; i += 2 * len) {
            for (int j = 0; j < len; j++) {
                long long u = walsh[i + j];
                long long v = walsh[i + j + len];
                walsh[i + j] = u + v;
                walsh[i + j + len] = u - v;
            }
        }
    }
    return walsh;
}

bool MaioranaMcFarland::isBent() const {
    std::vector<long long> walsh = walshTransform();
    long long expected = 1LL << m;

    for (long long w : walsh) {
        if (std::abs(w) != expected)
            return false;
    }
    return true;
}

int MaioranaMcFarland::getNonlinearity() const {
    std::vector<long long> walsh = walshTransform();
    long long max_walsh = 0;
    for (long long w : walsh) {
        if (std::abs(w) > max_walsh)
            max_walsh = std::abs(w);
    }
    int n = 2 * m;
    return (1 << (n - 1)) - (static_cast<int>(max_walsh) / 2);
}

void MaioranaMcFarland::printTruthTable(std::ostream &out) const {
    std::vector<bool> tt = getTruthTable();
    int n = 2 * m;

    out << "\nТаблица истинности бент-функции (n=" << n << "):" << std::endl;
    out << "x\ty\tf(x,y)" << std::endl;
    out << "------------------------" << std::endl;

    for (int input = 0; input < (1 << n); input++) {
        int y = input & ((1 << m) - 1);
        int x = (input >> m) & ((1 << m) - 1);

        out << toBinary(x, m) << "\t"
            << toBinary(y, m) << "\t"
            << tt[input] << std::endl;
    }
}

void MaioranaMcFarland::printInfo(std::ostream &out) const {
    out << "\nИнформация о бент-функции M-M" << std::endl;
    out << "Количество переменных: n = " << (2 * m) << " (m = " << m << ")" << std::endl;
    out << "Размер таблицы истинности: 2^" << (2 * m) << " = " << (1 << (2 * m)) << std::endl;
    out << "Алгебраическая степень: " << getAlgebraicDegree() << std::endl;
    out << "\nПерестановка π: ";
    for (int i = 0; i < size_m; i++) {
        out << permutation[i];
        if (i < size_m - 1)
            out << " ";
    }
    out << "\n\nФункция g: ";
    for (int i = 0; i < size_m; i++) {
        out << g_function[i];
        if (i < size_m - 1)
            out << " ";
    }
    out << std::endl;
}

void MaioranaMcFarland::printWalshSpectrum(std::ostream &out) const {
    std::vector<long long> walsh = walshTransform();
    int n = 2 * m;
    out << "\n Спектр Уолша-Адамара " << std::endl;
    for (int w = 0; w < (1 << n); w++) {
        out << toBinary(w, n) << "\t" << walsh[w] << std::endl;
    }
}

void MaioranaMcFarland::saveFullReport(const std::string &filename) const {
    std::ofstream file(filename);

    if (!file.is_open()) {
        std::cerr << "Ошибка открытия файла: " << filename << std::endl;
        return;
    }

    printInfo(file);

    file << "\nПроверка свойств" << std::endl;
    bool is_bent = isBent();
    file << "Является бент-функцией: " << (is_bent ? "ДА" : "НЕТ") << std::endl;

    int nonlinearity = getNonlinearity();
    file << "Нелинейность: " << nonlinearity << std::endl;
    file << "Ожидаемая нелинейность для бент-функции: "
         << ((1 << (2 * m - 1)) - (1 << (m - 1))) << std::endl;

    int n = 2 * m;
    file << "Максимальная нелинейность для n=" << n << ": "
         << ((1 << (n - 1)) - (1 << (m - 1))) << std::endl;

    if (n <= 8) {
        printTruthTable(file);
    }
    else {
        file << "\n[Таблица истинности слишком большая для вывода (n > 8)]" << std::endl;
    }

    if (n <= 12) {
        printWalshSpectrum(file);
    } 
    else {
        file << "\n[Спектр Уолша слишком большой для вывода (n > 12)]" << std::endl;
    }

    file.close();
    std::cout << "Отчет сохранен в файл: " << filename << std::endl;
}

void MaioranaMcFarland::saveTruthTable(const std::string &filename) const {
    std::ofstream file(filename);

    if (!file.is_open()) {
        std::cerr << "Ошибка открытия файла: " << filename << std::endl;
        return;
    }

    std::vector<bool> tt = getTruthTable();
    int n = 2 * m;

    file << "# Таблица истинности бент-функции M-M" << std::endl;
    file << "# n = " << n << " переменных (m = " << m << ")" << std::endl;
    file << "# Формат: x(decimal)\ty(decimal)\tx(binary)\ty(binary)\tf(x,y)" << std::endl;

    for (int input = 0; input < (1 << n); input++) {
        int y = input & ((1 << m) - 1);
        int x = (input >> m) & ((1 << m) - 1);

        file << x << "\t" << y << "\t"
             << toBinary(x, m) << "\t"
             << toBinary(y, m) << "\t"
             << tt[input] << std::endl;
    }

    file.close();
    std::cout << "Таблица истинности сохранена в файл: " << filename << std::endl;
}

void MaioranaMcFarland::saveWalshSpectrum(const std::string &filename) const {
    std::ofstream file(filename);

    if (!file.is_open()) {
        std::cerr << "Ошибка открытия файла: " << filename << std::endl;
        return;
    }

    std::vector<long long> walsh = walshTransform();
    int n = 2 * m;

    file << "# Спектр Уолша-Адамара бент-функции M-M" << std::endl;
    file << "# n = " << n << " переменных" << std::endl;
    file << "# Формат: w(decimal)\tw(binary)\tW_f(w)" << std::endl;

    for (int w = 0; w < (1 << n); w++) {
        file << w << "\t" << toBinary(w, n) << "\t" << walsh[w] << std::endl;
    }

    file.close();
    std::cout << "Спектр Уолша сохранен в файл: " << filename << std::endl;
}
