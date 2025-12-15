#include <iostream>
#include <fstream>
#include "maiorana_mcfarland.h"
#include "types.h"

using namespace std;

int main() {
    int n;
    cout << "Введите количество переменных n (должно быть четным): ";
    if (!(cin >> n)) {
        cerr << "Ошибка ввода." << endl;
        return 1;
    }
    ofstream log_file("execution_log.txt");
    if (n % 2 != 0) {
        cerr << "Ошибка: n должно быть четным для бент-функций." << endl;
        return 1;
    }
    int m = n / 2;

    cout << "Используется m = " << m << " (n = " << n << ")" << endl;

    MaioranaMcFarland mm(m);
    mm.generateHighWeightPermutation(42);
    mm.generateWeightedANFFunction(16, 123);

    OptimizationParams params;
    params.w_immunity = 3.0;
    params.target_density = -1;
    params.max_iterations = 5000;
    mm.hybridOptimization(params);

    log_file << "Алгебраическая степень: " << mm.getAlgebraicDegree() << endl;
    log_file << "Алгебраическая иммунность: " << mm.computeAlgebraicImmunity() << endl;
    log_file << "Плотность ANF: " << mm.computeANFDensity() << endl;
    log_file << "Бент-функция: " << (mm.isBent() ? "ДА" : "НЕТ") << endl;

    cout << "\nЗапуск Monte Carlo валидации..." << endl;
    auto mc_stats = mm.monteCarloValidation(1000, 0.999, 0);
    log_file << "Найдено бент-функций: " << mc_stats.bent_count << " (из " << mc_stats.total_samples << ")" << endl;
    log_file << "Алгебраическая степень: среднее = " << mc_stats.mean_degree << " (стандартное отклонение: " << mc_stats.std_degree << ")" << endl;
    log_file << "Алгебраическая иммунность: среднее = " << mc_stats.mean_immunity << " (стандартное отклонение: " << mc_stats.std_immunity << ")" << endl;
    log_file << "Плотность АНФ: среднее = " << mc_stats.mean_density << " (стандартное отклонение: " << mc_stats.std_density << ")" << endl;

    mm.saveFullReport("hybrid_bent_report.txt");
    cout << "Готово." << endl;

    return 0;
}
