/**
 * @author     Lensit
 */

#include <iostream>
#include <vector>
#include <chrono>
#include <gmp.h>
#include <cuda_runtime.h>
#include <cmath> // 用于位数估计

// 只包含一次CGBN头文件
#include "cgbn/cgbn.h"

// CUDA错误检查
#define CUDA_CHECK(err)                                                          \
    {                                                                            \
        if (err != cudaSuccess)                                                  \
        {                                                                        \
            std::cerr << "CUDA Error: " << cudaGetErrorString(err) << std::endl; \
            exit(EXIT_FAILURE);                                                  \
        }                                                                        \
    }

// ============ 辅助函数：估算n!的二进制位数 ============
size_t estimate_factorial_bits(unsigned int n)
{
    // 使用斯特林公式近似：log2(n ≈ n*log2(n) - n*log2(e) + 0.5*log2(2*pi*n)
    if (n <= 1)
        return 64;

    double log2_factorial = n * log2((double)n) - n * log2(M_E) + 0.5 * log2(2 * M_PI * n);
    // 增加50%的安全余量
    return (size_t)(log2_factorial * 1.5) + 64;
}

// ============ 动态参数选择 ============
template <uint32_t tpi, uint32_t bits>
class factorial_params_t
{
public:
    static const uint32_t TPB = 0;
    static const uint32_t MAX_ROTATION = 4;
    static const uint32_t SHM_LIMIT = 0;
    static const bool CONSTANT_TIME = false;
    static const uint32_t TPI = tpi;
    static const uint32_t BITS = bits;
};

// 预定义不同精度的参数
typedef factorial_params_t<8, 1024> params_100;    // 适用于 n ≤ 100
typedef factorial_params_t<8, 2048> params_500;    // 适用于 n ≤ 500
typedef factorial_params_t<8, 4096> params_1000;   // 适用于 n ≤ 1000
typedef factorial_params_t<8, 8192> params_5000;   // 适用于 n ≤ 5000
typedef factorial_params_t<8, 16384> params_10000; // 适用于 n ≤ 10000

// 根据n选择适当的参数
template <unsigned int n>
struct params_selector
{
    // 默认选择，根据n的大小动态选择
    typedef typename std::conditional<
        (n <= 100), params_100,
        typename std::conditional<
            (n <= 500), params_500,
            typename std::conditional<
                (n <= 1000), params_1000,
                typename std::conditional<
                    (n <= 5000), params_5000,
                    params_10000>::type>::type>::type>::type type;
};

// ============ 实例结构 ============
template <class params>
struct instance_t
{
    cgbn_mem_t<params::BITS> prime;
    cgbn_mem_t<params::BITS> exponent;
    cgbn_mem_t<params::BITS> result;
};

// ============ GPU计算类 ============
template <class params>
class factorial_gpu_t
{
public:
    typedef cgbn_context_t<params::TPI, params> context_t;
    typedef cgbn_env_t<context_t, params::BITS> env_t;
    typedef typename env_t::cgbn_t bn_t;

    context_t _context;
    env_t _env;
    int32_t _instance;

    __device__ __forceinline__ factorial_gpu_t(cgbn_monitor_t monitor,
                                               cgbn_error_report_t *report,
                                               int32_t instance)
        : _context(monitor, report, instance), _env(_context), _instance(instance) {}

    __device__ __forceinline__ void compute_power(bn_t &result,
                                                  const bn_t &prime,
                                                  const bn_t &exponent)
    {
        bn_t base, one;
        cgbn_set(_env, base, prime);
        cgbn_set_ui32(_env, one, 1);
        cgbn_set(_env, result, one);

        uint32_t exp_ui = cgbn_get_ui32(_env, exponent);

        while (exp_ui > 0)
        {
            if (exp_ui & 1)
            {
                cgbn_mul(_env, result, result, base);
            }
            cgbn_sqr(_env, base, base);
            exp_ui >>= 1;
        }
    }

    __device__ __forceinline__ void operator()(instance_t<params> *instances)
    {
        bn_t p, e, r;
        cgbn_load(_env, p, &instances[_instance].prime);
        cgbn_load(_env, e, &instances[_instance].exponent);
        compute_power(r, p, e);
        cgbn_store(_env, &instances[_instance].result, r);
    }
};

// ============ GPU内核 ============
template <class params>
__global__ void kernel_factorial(cgbn_error_report_t *report,
                                 instance_t<params> *instances,
                                 uint32_t count)
{
    int32_t instance = (blockIdx.x * blockDim.x + threadIdx.x) / params::TPI;
    if (instance >= count)
        return;

    factorial_gpu_t<params> factorial(cgbn_report_monitor, report, instance);
    factorial(instances);
}

// ============ CPU辅助函数 ============
template <class params>
class factorial_cpu_t
{
public:
    static instance_t<params> *generate_instances(const std::vector<unsigned int> &primes,
                                                  const std::vector<unsigned int> &exponents,
                                                  uint32_t &count)
    {
        count = primes.size();
        instance_t<params> *instances = new instance_t<params>[count];

        for (uint32_t i = 0; i < count; i++)
        {
            memset(&instances[i], 0, sizeof(instance_t<params>));
            instances[i].prime._limbs[0] = primes[i];
            instances[i].exponent._limbs[0] = exponents[i];
            instances[i].result._limbs[0] = 1;
        }
        return instances;
    }

    static void to_mpz(mpz_t result, instance_t<params> *instances, uint32_t count)
    {
        mpz_set_ui(result, 1);
        mpz_t temp;
        mpz_init(temp);

        for (uint32_t i = 0; i < count; i++)
        {
            mpz_import(temp, params::BITS / (8 * sizeof(uint32_t)), -1,
                       sizeof(uint32_t), 0, 0, instances[i].result._limbs);
            mpz_mul(result, result, temp);
        }
        mpz_clear(temp);
    }

    static void free_instances(instance_t<params> *instances)
    {
        delete[] instances;
    }
};

// ============ 数学函数 ============
std::vector<unsigned int> generate_primes(unsigned int n)
{
    if (n < 2)
        return std::vector<unsigned int>();

    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;
    for (unsigned int i = 2; i * i <= n; ++i)
    {
        if (is_prime[i])
        {
            for (unsigned int j = i * i; j <= n; j += i)
            {
                is_prime[j] = false;
            }
        }
    }
    std::vector<unsigned int> primes;
    for (unsigned int i = 2; i <= n; ++i)
    {
        if (is_prime[i])
            primes.push_back(i);
    }
    return primes;
}

unsigned int factorial_exponent(unsigned int n, unsigned int p)
{
    unsigned int exponent = 0;
    unsigned long long power = p;
    while (power <= (unsigned long long)n)
    {
        exponent += n / power;
        if (power > (unsigned long long)n / p)
            break;
        power *= p;
    }
    return exponent;
}

void factorize_factorial(unsigned int n,
                         const std::vector<unsigned int> &primes,
                         std::vector<unsigned int> &exponents)
{
    exponents.resize(primes.size());
    for (size_t i = 0; i < primes.size(); ++i)
    {
        exponents[i] = factorial_exponent(n, primes[i]);
    }
}

// ============ 模板化的计算函数 ============
template <class params>
void calculate_factorial(unsigned int n, mpz_t result)
{
    auto start = std::chrono::high_resolution_clock::now();

    std::cout << "计算 " << n << "! 使用CGBN GPU加速" << std::endl;
    std::cout << "使用参数: TPI=" << params::TPI << ", BITS=" << params::BITS << std::endl;

    // 步骤1: CPU生成质数表
    std::cout << "步骤1: 生成质数表..." << std::endl;
    auto prime_start = std::chrono::high_resolution_clock::now();
    std::vector<unsigned int> primes = generate_primes(n);
    auto prime_end = std::chrono::high_resolution_clock::now();
    std::cout << "  找到 " << primes.size() << " 个质数" << std::endl;
    std::cout << "  耗时: " << std::chrono::duration<double>(prime_end - prime_start).count() << " 秒" << std::endl;

    // 步骤2: CPU质因数分解
    std::cout << "步骤2: 质因数分解..." << std::endl;
    std::vector<unsigned int> exponents;
    auto factor_start = std::chrono::high_resolution_clock::now();
    factorize_factorial(n, primes, exponents);
    auto factor_end = std::chrono::high_resolution_clock::now();
    std::cout << "  耗时: " << std::chrono::duration<double>(factor_end - factor_start).count() << " 秒" << std::endl;

    // 步骤3: 准备GPU数据
    std::cout << "步骤3: 准备GPU数据..." << std::endl;
    uint32_t count;
    instance_t<params> *instances, *gpu_instances;

    instances = factorial_cpu_t<params>::generate_instances(primes, exponents, count);

    CUDA_CHECK(cudaMalloc((void **)&gpu_instances, sizeof(*instances) * count));
    CUDA_CHECK(cudaMemcpy(gpu_instances, instances, sizeof(*instances) * count, cudaMemcpyHostToDevice));

    cgbn_error_report_t *report;
    CUDA_CHECK(cgbn_error_report_alloc(&report));

    // 步骤4: GPU并行计算
    std::cout << "步骤4: GPU并行计算..." << std::endl;
    auto gpu_start = std::chrono::high_resolution_clock::now();

    const int TPB = 128;
    const int IPB = TPB / params::TPI;
    const int blocks = (count + IPB - 1) / IPB;

    std::cout << "  启动配置: " << blocks << " blocks, " << TPB << " threads/block" << std::endl;
    std::cout << "  每个block处理 " << IPB << " 个实例" << std::endl;

    kernel_factorial<params><<<blocks, TPB>>>(report, gpu_instances, count);
    CUDA_CHECK(cudaDeviceSynchronize());

    auto gpu_end = std::chrono::high_resolution_clock::now();
    std::cout << "  GPU耗时: " << std::chrono::duration<double>(gpu_end - gpu_start).count() << " 秒" << std::endl;

    // 步骤5: 取回并合并结果
    std::cout << "步骤5: 合并结果..." << std::endl;
    CUDA_CHECK(cudaMemcpy(instances, gpu_instances, sizeof(*instances) * count, cudaMemcpyDeviceToHost));

    factorial_cpu_t<params>::to_mpz(result, instances, count);

    auto end = std::chrono::high_resolution_clock::now();
    std::cout << "总耗时: " << std::chrono::duration<double>(end - start).count() << " 秒" << std::endl;

    // 清理
    factorial_cpu_t<params>::free_instances(instances);
    CUDA_CHECK(cudaFree(gpu_instances));
    CUDA_CHECK(cgbn_error_report_free(report));
}

// ============ 主函数 ============
void print_usage(const char *program_name)
{
    std::cout << "用法: " << program_name << " [n]" << std::endl;
    std::cout << "计算 n! 使用GPU加速" << std::endl;
    std::cout << "参数:" << std::endl;
    std::cout << "  n         要计算阶乘的正整数 (默认: 100)" << std::endl;
    std::cout << "示例:" << std::endl;
    std::cout << "  " << program_name << " 100     # 计算100!" << std::endl;
    std::cout << "  " << program_name << " 500     # 计算500!" << std::endl;
    std::cout << "  " << program_name << " 1000    # 计算1000!" << std::endl;
}

int main(int argc, char *argv[])
{
    unsigned int n = 100; // 默认值

    // 解析命令行参数
    if (argc > 1)
    {
        try
        {
            n = std::stoi(argv[1]);
            if (n < 0)
            {
                std::cerr << "错误: n 必须是非负整数" << std::endl;
                return 1;
            }
        }
        catch (const std::exception &e)
        {
            std::cerr << "错误: 无效的参数 '" << argv[1] << "'" << std::endl;
            print_usage(argv[0]);
            return 1;
        }
    }

    if (argc > 2)
    {
        std::cout << "警告: 忽略多余的参数" << std::endl;
    }

    // 特殊情况处理
    if (n == 0 || n == 1)
    {
        mpz_t result;
        mpz_init(result);
        mpz_set_ui(result, 1);
        std::cout << n << "! = 1" << std::endl;
        mpz_clear(result);
        return 0;
    }

    // 估算结果位数
    size_t estimated_bits = estimate_factorial_bits(n);
    std::cout << n << "! 的估算二进制位数: " << estimated_bits << std::endl;

    mpz_t result;
    mpz_init(result);

    try
    {
        // 根据n的大小选择合适的参数
        if (n <= 100)
        {
            calculate_factorial<params_100>(n, result);
        }
        else if (n <= 500)
        {
            calculate_factorial<params_500>(n, result);
        }
        else if (n <= 1000)
        {
            calculate_factorial<params_1000>(n, result);
        }
        else if (n <= 5000)
        {
            calculate_factorial<params_5000>(n, result);
        }
        else if (n <= 10000)
        {
            calculate_factorial<params_10000>(n, result);
        }
        else
        {
            std::cerr << "错误: n = " << n << " 太大，当前最大支持 n = 10000" << std::endl;
            mpz_clear(result);
            return 1;
        }

        // 输出结果信息
        std::cout << "\n===== " << n << "! 计算结果 =====" << std::endl;
        std::cout << "十进制位数: " << mpz_sizeinbase(result, 10) << std::endl;
        std::cout << "二进制位数: " << mpz_sizeinbase(result, 2) << std::endl;

        // 验证结果
        std::cout << "验证结果..." << std::endl;
        mpz_t correct;
        mpz_init(correct);
        mpz_fac_ui(correct, n);

        if (mpz_cmp(result, correct) == 0)
        {
            std::cout << "✓ GPU计算结果与GMP一致！" << std::endl;

            // 可选：输出前几位和后几位数字
            if (n <= 100)
            { // 只对小n输出完整结果
                std::cout << "\n完整结果:" << std::endl;
                mpz_out_str(stdout, 10, result);
                std::cout << std::endl;
            }
            else
            {
                // 对大n，输出前50位和后20位
                char *str = mpz_get_str(NULL, 10, result);
                size_t len = strlen(str);
                std::cout << "\n前50位: " << std::string(str, std::min(len, (size_t)50)) << "..." << std::endl;
                if (len > 70)
                {
                    std::cout << "后20位: ..." << std::string(str + len - 20) << std::endl;
                }
                free(str);
            }
        }
        else
        {
            std::cout << "✗ 结果不匹配！" << std::endl;
        }

        mpz_clear(correct);
    }
    catch (const std::exception &e)
    {
        std::cerr << "计算过程中发生错误: " << e.what() << std::endl;
        mpz_clear(result);
        return 1;
    }

    mpz_clear(result);
    return 0;
}