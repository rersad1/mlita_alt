#ifndef BOOLEAN_UTILS_H
#define BOOLEAN_UTILS_H

#include <vector>
#include <string>
#include <bitset>
#include <algorithm>

namespace BooleanUtils {

    inline bool dotProduct(int x, int y) {
        int product = x & y;
#if defined(__GNUC__) || defined(__clang__)
        return __builtin_parity(product);
#else
        bool result = false;
        while (product) {
            result ^= (product & 1);
            product >>= 1;
        }
        return result;
#endif
    }
    inline int hammingWeight(int n) {
#if defined(__GNUC__) || defined(__clang__)
        return __builtin_popcount(n);
#else
        int weight = 0;
        while (n) {
            weight++;
            n &= n - 1;
        }
        return weight;
#endif
    }
    inline std::string toBinary(int num, int width) {
        std::string s = "";
        for (int i = width - 1; i >= 0; i--) {
            s += ((num >> i) & 1) ? "1" : "0";
        }
        return s;
    }

    inline int calculateBooleanDegree(std::vector<bool> tt, int num_vars) {
        int size = 1 << num_vars;
        for (int i = 0; i < num_vars; ++i) {
            for (int j = 0; j < size; ++j) {
                if ((j >> i) & 1) {
                    tt[j] = tt[j] ^ tt[j ^ (1 << i)];
                }
            }
        }

        int max_degree = 0;
        for (int i = 0; i < size; ++i) {
            if (tt[i]) {
                int w = hammingWeight(i);
                if (w > max_degree) {
                    max_degree = w;
                }
            }
        }
        return max_degree;
    }

    inline int computeRank(std::vector<std::vector<int>> &matrix) {
        if (matrix.empty()) return 0;
        size_t rows = matrix.size();
        size_t cols = matrix[0].size();
        size_t rank = 0;

        std::vector<bool> used_row(rows, false);

        for (size_t j = 0; j < cols && rank < rows; ++j) {
            size_t i = 0;
            while (i < rows && (used_row[i] || matrix[i][j] == 0))
                i++;

            if (i < rows) {
                rank++;
                used_row[i] = true;
                for (size_t k = 0; k < rows; ++k) {
                    if (k != i && matrix[k][j] == 1) {
                        for (size_t l = j; l < cols; ++l) {
                            matrix[k][l] ^= matrix[i][l];
                        }
                    }
                }
            }
        }
        return static_cast<int>(rank);
    }
}

#endif