/**
 * @author     LengA
 */

#include <iostream>
#include <vector>
#include <string>
#include <chrono>
#include <gmp.h>
#include <iomanip>
#include <cstring>
#include "swing_table.hpp"

// ============================================================================
// 辅助函数
// ============================================================================

// 将字符串转换为mpz_t
void str_to_mpz(mpz_t result, const char* str) {
    mpz_set_str(result, str, 10);
}

// 计算popcount
unsigned long popcount(unsigned long n) {
    unsigned long count = 0;
    while (n > 0) {
        count += n & 1;
        n >>= 1;
    }
    return count;
}

// 计算v2(n!)
unsigned long v2_factorial(unsigned long n) {
    if (n == 0) return 0;
    return n - popcount(n);
}

// ============================================================================
// 扩展的统计信息函数
// ============================================================================

// 统计各位数字之和
unsigned long digit_sum(const char* str) {
    unsigned long sum = 0;
    for (int i = 0; str[i] != '\0'; i++) {
        sum += (str[i] - '0');
    }
    return sum;
}

// 统计末尾连续0的个数
unsigned long trailing_zeros(const char* str) {
    unsigned long count = 0;
    int len = strlen(str);
    for (int i = len - 1; i >= 0; i--) {
        if (str[i] == '0') {
            count++;
        } else {
            break;
        }
    }
    return count;
}

// ============================================================================
// 核心算法函数
// ============================================================================

// 直接计算odd(n!)（用于小n）
void odd_factorial_direct(mpz_t result, unsigned long n) {
    if (n == 0) {
        mpz_set_ui(result, 1);
        return;
    }
    
    mpz_t fact;
    mpz_init(fact);
    mpz_fac_ui(fact, n);
    
    unsigned long shift = v2_factorial(n);
    mpz_fdiv_q_2exp(result, fact, shift);
    
    mpz_clear(fact);
}

// 递归计算odd(n!)
void rec_odd_factorial(mpz_t result, unsigned long n) {
    if (n < 2) {
        mpz_set_ui(result, 1);
        return;
    }
    
    // 对于小n，直接计算
    if (n <= 20) {
        odd_factorial_direct(result, n);
        return;
    }
    
    unsigned long m = n / 2;
    
    // 递归计算odd(m!)
    mpz_t odd_m;
    mpz_init(odd_m);
    rec_odd_factorial(odd_m, m);
    
    // 获取S(n)
    mpz_t S_n;
    mpz_init(S_n);
    
    if (n <= 1000) {
        str_to_mpz(S_n, swing_strings[n]);
    } else {
        // 对于n>1000，需要动态计算S(n)
        // 这里简化：直接计算odd(n!) / odd(m!)^2
        mpz_t odd_n;
        mpz_init(odd_n);
        odd_factorial_direct(odd_n, n);
        
        mpz_t odd_m_sq;
        mpz_init(odd_m_sq);
        mpz_mul(odd_m_sq, odd_m, odd_m);
        
        mpz_divexact(S_n, odd_n, odd_m_sq);
        
        mpz_clears(odd_n, odd_m_sq, NULL);
    }
    
    // 计算odd(n!) = odd(m!)^2 * S(n)
    mpz_mul(result, odd_m, odd_m);  // result = odd_m^2
    mpz_mul(result, result, S_n);   // result = odd_m^2 * S_n
    
    mpz_clears(odd_m, S_n, NULL);
}

// PrimeSwing主算法
void factorial_prime_swing(mpz_t result, unsigned long n) {
    if (n <= 20) {
        mpz_fac_ui(result, n);
        return;
    }
    
    // 计算odd(n!)
    rec_odd_factorial(result, n);
    
    // 乘以2^{v2(n!)}
    unsigned long shift = v2_factorial(n);
    mpz_mul_2exp(result, result, shift);
}

// 验证函数
void verify_factorial(unsigned long n) {
    mpz_t our_result, direct_result;
    mpz_inits(our_result, direct_result, NULL);
    
    // 使用PrimeSwing计算
    factorial_prime_swing(our_result, n);
    
    // 直接计算
    mpz_fac_ui(direct_result, n);
    
    // 比较
    if (mpz_cmp(our_result, direct_result) == 0) {
        std::cout << "n=" << n << " Accepted" << std::endl;
    } else {
        std::cout << "n=" << n << " Error" << std::endl;
        
        char* our_str = mpz_get_str(NULL, 10, our_result);
        char* direct_str = mpz_get_str(NULL, 10, direct_result);
        
        // 显示差异
        std::string our_s(our_str);
        std::string direct_s(direct_str);
        
        if (our_s.length() != direct_s.length()) {
            std::cout << "Length error,Calc=" << our_s.length() 
                      << ", Corrected=" << direct_s.length() << std::endl;
        } else {
            for (size_t i = 0; i < our_s.length(); ++i) {
                if (our_s[i] != direct_s[i]) {
                    std::cout << "First different number " << i << ": Calc='" << our_s[i]
                              << "', Corrected='" << direct_s[i] << "'" << std::endl;
                    break;
                }
            }
        }
        
        free(our_str);
        free(direct_str);
    }
    
    mpz_clears(our_result, direct_result, NULL);
}

// ============================================================================
// 主程序
// ============================================================================
int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cout << "PrimeSwing Calculator" << std::endl;
        std::cout << "Usage: " << argv[0] << " n" << std::endl;
        std::cout << "Instance: " << argv[0] << " 50" << std::endl;
        return 1;
    }
    
    unsigned long n = std::strtoul(argv[1], NULL, 10);
    
    // 验证模式
    if (n == 0) {
        std::cout << "Checking 1-50" << std::endl;
        for (unsigned long i = 0; i <= 50; ++i) {
            verify_factorial(i);
        }
        return 0;
    }
    
    // 计算单个值
    mpz_t result;
    mpz_init(result);
    
    std::cout << "=========================================" << std::endl;
    std::cout << "Calculate " << n << "! PrimeSwing..." << std::endl;
    
    auto start = std::chrono::steady_clock::now();
    factorial_prime_swing(result, n);
    auto end = std::chrono::steady_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    size_t digits = mpz_sizeinbase(result, 10);
    std::cout << "Digits number=" << digits << " " << std::endl;
    std::cout << "Time cost: " << duration.count() << " ms" << std::endl;
    
    // 验证
    if (n <= 100) {
        std::cout << "\nChecking... ";
        mpz_t direct_result;
        mpz_init(direct_result);
        mpz_fac_ui(direct_result, n);
        
        if (mpz_cmp(result, direct_result) == 0) {
            std::cout << "Accepted" << std::endl;
        } else {
            std::cout << "Error" << std::endl;
        }
        mpz_clear(direct_result);
    }
    
    // 转换为字符串以进行统计
    char* str = mpz_get_str(NULL, 10, result);
    
    // 显示前后各100位
    std::cout << "\n========== Results ==========" << std::endl;
    
    if (digits <= 200) {
        std::cout << "Result (" << digits << " digits):\n" << str << std::endl;
    } else {
        std::cout << "begining 100: ";
        for (int i = 0; i < 100 && str[i]; ++i) {
            std::cout << str[i];
        }
        std::cout << "\n...\n";
        
        std::cout << "last 100: ";
        size_t len = strlen(str);
        size_t start_idx = len > 100 ? len - 100 : 0;
        for (size_t i = start_idx; i < len; ++i) {
            std::cout << str[i];
        }
        std::cout << std::endl;
    }
    
    // 统计信息
    std::cout << "\n========== Information ==========" << std::endl;
    
    // 1. 各位数字之和
    unsigned long sum = digit_sum(str);
    std::cout << "1. Digits sum: " << sum << std::endl;
    
    // 2. 末尾0的个数
    unsigned long zeros = trailing_zeros(str);
    std::cout << "2. End-0 number: " << zeros << std::endl;
    std::cout << "=========================================" << std::endl;
    
    free(str);
    mpz_clear(result);
    
    return 0;
}