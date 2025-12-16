/**
 * @author     LengA
 */

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <gmp.h>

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

// 计算odd(n!) = n! / 2^{v2(n!)}
void odd_factorial(mpz_t result, unsigned long n) {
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

// 计算Swing数：S(n) = odd(n!) / odd(floor(n/2)!)^2
void compute_swing(mpz_t result, unsigned long n) {
    if (n < 2) {
        mpz_set_ui(result, 1);
        return;
    }
    
    mpz_t odd_n, odd_half, temp;
    mpz_inits(odd_n, odd_half, temp, NULL);
    
    // 计算odd(n!)
    odd_factorial(odd_n, n);
    
    // 计算odd(floor(n/2)!)
    unsigned long half_n = n / 2;
    odd_factorial(odd_half, half_n);
    
    // 计算odd(floor(n/2)!)^2
    mpz_mul(temp, odd_half, odd_half);
    
    // 计算S(n) = odd(n!) / odd(floor(n/2)!)^2
    mpz_divexact(result, odd_n, temp);
    
    mpz_clears(odd_n, odd_half, temp, NULL);
}

int main() {
    const unsigned long MAX_N = 1000;
    
    std::ofstream header_file("swing_table.hpp");
    if (!header_file) {
        std::cerr << "Cannot create swing_table.hpp" << std::endl;
        return 1;
    }
    
    // 验证前几个值
    std::cout << "Checking Swing:\n";
    std::cout << "n\tS(n)\n";
    
    for (unsigned long n = 0; n <= 20; ++n) {
        mpz_t swing_val;
        mpz_init(swing_val);
        compute_swing(swing_val, n);
        
        unsigned long val = mpz_get_ui(swing_val);
        std::cout << n << "\t" << val << std::endl;
        
        mpz_clear(swing_val);
    }
    
    // 生成表头文件
    header_file << "#ifndef SWING_TABLE_HPP\n";
    header_file << "#define SWING_TABLE_HPP\n\n";
    header_file << "// Swing table S(n) = odd(n!) / odd(floor(n/2)!)^2\n";
    header_file << "// n 从 0 到 " << MAX_N << "\n\n";
    header_file << "#include <string>\n\n";
    header_file << "constexpr const char* swing_strings[" << (MAX_N + 1) << "] = {\n";
    
    for (unsigned long n = 0; n <= MAX_N; ++n) {
        mpz_t swing_val;
        mpz_init(swing_val);
        compute_swing(swing_val, n);
        
        char* str = mpz_get_str(NULL, 10, swing_val);
        header_file << "    \"" << str << "\"";
        if (n < MAX_N) header_file << ",";
        header_file << "  // S(" << n << ")\n";
        
        free(str);
        mpz_clear(swing_val);
    }
    
    header_file << "};\n\n";
    header_file << "#endif // SWING_TABLE_HPP\n";
    header_file.close();
    
    std::cout << "Swing generated: swing_table.hpp\n";
    return 0;
}