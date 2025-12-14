/**
 * @author     Lensit
 */

#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <gmp.h>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <atomic>
#include <thread>
#include <csignal>
#include <unistd.h>
#include <iomanip>
#include "swing_table.hpp"

// ============================================================================
// 关键修复：OpenMP友好的素数筛
// ============================================================================
std::vector<unsigned long> sieve_primes(unsigned long n)
{
    if (n < 2)
        return {};

    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;

    // 修复：OpenMP要求循环条件为简单比较，预计算sqrt
    unsigned long sqrt_n = static_cast<unsigned long>(std::sqrt(n));

#pragma omp parallel for schedule(dynamic)
    for (unsigned long i = 2; i <= sqrt_n; ++i)
    { // ✅ 符合OpenMP规范
        if (is_prime[i])
        {
            for (unsigned long j = i * i; j <= n; j += i)
            {
                is_prime[j] = false;
            }
        }
    }

    // 收集素数（非并行，内存操作密集）
    std::vector<unsigned long> primes;
    primes.reserve(n / log(n));
    for (unsigned long i = 2; i <= n; ++i)
    {
        if (is_prime[i])
            primes.push_back(i);
    }
    return primes;
}

// ============================================================================
// Swing计算函数（安全并行版）
// ============================================================================
void swing(mpz_t result, unsigned long n, const std::vector<unsigned long> &runtime_primes)
{
    if (n <= 1000 && swing_small[n] != 0)
    {
        mpz_set_ui(result, swing_small[n]);
        return;
    }

    mpz_set_ui(result, 1);

#pragma omp parallel
    {
        mpz_t local_result;
        mpz_init_set_ui(local_result, 1);

#pragma omp for schedule(dynamic)
        for (size_t i = 0; i < runtime_primes.size(); ++i)
        {
            unsigned long p = runtime_primes[i];
            if (p > n)
                continue; // 使用continue替代break

            long exponent = 0;
            unsigned long temp = n;
            while (temp > 0)
            {
                temp /= p;
                exponent += temp;
            }

            temp = n / 2;
            while (temp > 0)
            {
                temp /= p;
                exponent -= 2 * temp;
            }

            // 奇偶性调整
            for (unsigned long q = p; q <= n; q *= p)
            {
                if ((n / q) % 2 == 1)
                    exponent++;
            }

            if (exponent > 0)
            {
                mpz_t pow_val;
                mpz_init(pow_val);
                mpz_ui_pow_ui(pow_val, p, exponent);
                mpz_mul(local_result, local_result, pow_val);
                mpz_clear(pow_val);
            }
        }

#pragma omp critical
        mpz_mul(result, result, local_result);

        mpz_clear(local_result);
    }
}

// ============================================================================
// PrimeSwing主算法
// ============================================================================
class FactorialPrimeSwingOptimized
{
private:
    std::vector<unsigned long> primes;

public:
    FactorialPrimeSwingOptimized(unsigned long max_n)
    {
        primes = sieve_primes(max_n);
        std::cout << "[PrimeSwing] 质数表大小: " << primes.size() << std::endl;
    }

    void factorial(mpz_t result, unsigned long n)
    {
        if (n < 20)
        {
            mpz_set_ui(result, 1);
            for (unsigned long i = 2; i <= n; ++i)
            {
                mpz_mul_ui(result, result, i);
            }
            return;
        }

#pragma omp parallel
        {
#pragma omp single
            {
                rec_factorial(result, n);
            }
        }

        unsigned long shift = n - __builtin_popcountll(n);
        mpz_mul_2exp(result, result, shift);
    }

private:
    void rec_factorial(mpz_t result, unsigned long n)
    {
        if (n < 2)
        {
            mpz_set_ui(result, 1);
            return;
        }

        mpz_t rec_half;
        mpz_init(rec_half);
        rec_factorial(rec_half, n / 2);

        mpz_t swing_val;
        mpz_init(swing_val);
        swing(swing_val, n, primes);

        mpz_mul(result, rec_half, rec_half);
        mpz_mul(result, result, swing_val);

        mpz_clear(rec_half);
        mpz_clear(swing_val);
    }
};

// ============================================================================
// 主程序
// ============================================================================
int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        std::cout << "用法: " << argv[0] << " <n> [threads]" << std::endl;
        return 1;
    }

    unsigned long n = std::strtoul(argv[1], NULL, 10);
    int threads = (argc > 2) ? std::atoi(argv[2]) : (omp_get_num_procs() / 2);
    omp_set_num_threads(threads);

    std::cout << "================================================" << std::endl;
    std::cout << "PrimeSwing阶乘计算器（OpenMP修复版）" << std::endl;
    std::cout << "================================================" << std::endl;
    std::cout << "计算: " << n << "!" << std::endl;
    std::cout << "线程: " << threads << std::endl;

    mpz_t result;
    mpz_init(result);

    FactorialPrimeSwingOptimized calculator(n);

    auto start = std::chrono::steady_clock::now();
    calculator.factorial(result, n);
    auto end = std::chrono::steady_clock::now();

    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end - start).count();

    size_t actual_digits = mpz_sizeinbase(result, 10);
    std::cout << "\n✓ 完成！位数: " << actual_digits
              << " 时间: " << duration / 60 << "m" << duration % 60 << "s" << std::endl;

    // 自动保存
    std::string filename = "factorial_" + std::to_string(n) + ".txt";
    FILE *file = fopen(filename.c_str(), "w");
    if (file)
    {
        mpz_out_str(file, 10, result);
        fclose(file);
        std::cout << "已保存: " << filename << std::endl;
    }

    mpz_clear(result);
    return 0;
}