/**
 * @author     Lensit
 */

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <gmp.h>

// ============================================================================
// 素数筛（生成n以内的所有素数）
// ============================================================================
std::vector<unsigned long> sieve_primes(unsigned long n)
{
    if (n < 2)
        return {};

    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;

    unsigned long sqrt_n = static_cast<unsigned long>(std::sqrt(n));
    for (unsigned long i = 2; i <= sqrt_n; ++i)
    {
        if (is_prime[i])
        {
            for (unsigned long j = i * i; j <= n; j += i)
            {
                is_prime[j] = false;
            }
        }
    }

    std::vector<unsigned long> primes;
    for (unsigned long i = 2; i <= n; ++i)
    {
        if (is_prime[i])
            primes.push_back(i);
    }
    return primes;
}

// ============================================================================
// 计算Swing数（使用GMP精确计算）
// ============================================================================
void swing(mpz_t result, unsigned long n, const std::vector<unsigned long> &primes)
{
    if (n == 0 || n == 1 || n == 2)
    {
        mpz_set_ui(result, 1);
        return;
    }

    mpz_set_ui(result, 1);

    for (unsigned long p : primes)
    {
        if (p > n)
            break;

        // 计算指数 e = v_p(n!) - 2*v_p((n/2)!)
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

        // Swing数调整：奇数项需要额外一次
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
            mpz_mul(result, result, pow_val);
            mpz_clear(pow_val);
        }
    }
}

// ============================================================================
// 主函数：生成swing_small数组
// ============================================================================
int main()
{
    // 生成1000以内的所有素数（约168个）
    std::vector<unsigned long> primes = sieve_primes(1000);

    std::cout << "// Swing数预计算表（n ≤ 1000），由generate_swing_table生成\n";
    std::cout << "const unsigned long swing_small[1001] = {\n";
    std::cout << "    "; // 每行缩进

    for (int n = 0; n <= 1000; ++n)
    {
        mpz_t result;
        mpz_init(result);

        // 计算swing(n)
        swing(result, n, primes);

        // 获取值并输出
        unsigned long val = mpz_get_ui(result);
        std::cout << val << ",";

        // 每行输出10个数，便于阅读
        if ((n + 1) % 10 == 0 && n < 1000)
        {
            std::cout << "\n    ";
        }

        mpz_clear(result);
    }

    std::cout << "\n};\n";
    return 0;
}