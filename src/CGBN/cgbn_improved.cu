/**
 * @author     Lensit
 * @optimized  融合split的分级加速方法（修复编译错误）
 * @brief      完整版CGBN大数阶乘计算（保持full架构）
 */

#include <iostream>
#include <vector>
#include <chrono>
#include <thread>
#include <mutex>
#include <future>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <queue>
#include <functional> // ✅ 修复1: 添加functional头文件
#include <filesystem> // ✅ 修复2: 添加filesystem头文件
#include <gmp.h>
#include <cuda_runtime.h>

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

// ============ 前向声明和类型定义 ============

// ✅ 修复3: 提前定义ClassifiedGroups结构体
enum class ExpType : uint8_t
{
    UINT8 = 0,
    UINT16 = 1,
    UINT32 = 2
};

struct alignas(8) compressed_instance
{
    uint32_t prime;
    union
    {
        uint8_t e8;
        uint16_t e16;
        uint32_t e32;
    } exponent;
    ExpType exp_type;
    uint8_t _padding[3];

    __host__ __device__ uint32_t get_exponent() const
    {
        switch (exp_type)
        {
        case ExpType::UINT8:
            return exponent.e8;
        case ExpType::UINT16:
            return exponent.e16;
        case ExpType::UINT32:
            return exponent.e32;
        default:
            return 0;
        }
    }
};

struct ClassifiedGroups
{
    std::vector<compressed_instance> small;
    std::vector<compressed_instance> medium;
    std::vector<compressed_instance> large;
};

// ✅ 修复4: 前向声明模板函数
template <class params>
void process_batch_level(const std::vector<compressed_instance> &group, mpz_t level_result);

// ============ 线程池实现 ============
class ThreadPool
{
private:
    std::vector<std::thread> workers;
    std::queue<std::function<void()>> tasks; // ✅ 现在可以正确识别
    std::mutex queue_mutex;
    std::condition_variable condition;
    bool stop;

public:
    ThreadPool(size_t threads) : stop(false)
    {
        for (size_t i = 0; i < threads; ++i)
        {
            workers.emplace_back([this]
                                 {
                while(true) {
                    std::function<void()> task;
                    {
                        std::unique_lock<std::mutex> lock(this->queue_mutex);
                        this->condition.wait(lock, [this] { 
                            return this->stop || !this->tasks.empty(); 
                        });
                        if(this->stop && this->tasks.empty()) return;
                        task = std::move(this->tasks.front());
                        this->tasks.pop();
                    }
                    task();
                } });
        }
    }

    template <class F>
    void enqueue(F &&f)
    {
        {
            std::unique_lock<std::mutex> lock(queue_mutex);
            tasks.emplace(std::forward<F>(f));
        }
        condition.notify_one();
    }

    ~ThreadPool()
    {
        {
            std::unique_lock<std::mutex> lock(queue_mutex);
            stop = true;
        }
        condition.notify_all();
        for (std::thread &worker : workers)
            worker.join();
    }
};

// ============ 辅助函数：估算n!的二进制位数 ============
size_t estimate_factorial_bits(unsigned int n)
{
    if (n <= 1)
        return 64;

    double log2_factorial = n * log2((double)n) - n * log2(M_E) + 0.5 * log2(2 * M_PI * n);
    return (size_t)(log2_factorial * 1.5) + 64;
}

// ============ 动态参数选择（保持full架构）===========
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
    static const uint32_t LIMBS = BITS / 32;
};

// 预定义不同精度的参数
typedef factorial_params_t<16, 4096> params_4096;  // 小队: 4096位
typedef factorial_params_t<8, 16384> params_16384; // 中队: 16384位
typedef factorial_params_t<4, 32768> params_32768; // 大队: 32768位

// 根据n选择适当的参数（保持full架构）
template <unsigned int n>
struct params_selector
{
    typedef typename std::conditional<
        (n <= 1000), params_4096,
        typename std::conditional<
            (n <= 10000), params_16384,
            params_32768>::type>::type type;
};

// ============ 实例结构（保持full架构）===========
template <class params>
struct instance_t
{
    cgbn_mem_t<params::BITS> prime;
    cgbn_mem_t<params::BITS> exponent;
    cgbn_mem_t<params::BITS> result;
};

// ============ GPU计算类（保持full架构）===========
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

// ============ GPU内核（保持full架构）===========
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

// ============ 融合split的分级函数 ============
ClassifiedGroups classify_and_compress(
    const std::vector<unsigned int> &primes,
    const std::vector<unsigned int> &exponents,
    unsigned int n)
{
    ClassifiedGroups groups;
    double log2_n = std::log2(n);

    for (size_t i = 0; i < primes.size(); ++i)
    {
        unsigned int p = primes[i];
        unsigned int e = exponents[i];

        // 使用对数计算p^e的位数，避免溢出
        double bits_needed = e * std::log2(p) + 64; // 64位安全余量

        compressed_instance inst;
        inst.prime = p;

        // 压缩指数存储
        if (e < 256)
        {
            inst.exp_type = ExpType::UINT8;
            inst.exponent.e8 = static_cast<uint8_t>(e);
        }
        else if (e < 65536)
        {
            inst.exp_type = ExpType::UINT16;
            inst.exponent.e16 = static_cast<uint16_t>(e);
        }
        else
        {
            inst.exp_type = ExpType::UINT32;
            inst.exponent.e32 = e;
        }

        // 分级：根据结果所需位数选择参数
        if (bits_needed <= 4096)
            groups.small.push_back(inst);
        else if (bits_needed <= 16384)
            groups.medium.push_back(inst);
        else
            groups.large.push_back(inst);
    }

    std::cout << "  质数分级结果: 小队=" << groups.small.size()
              << ", 中队=" << groups.medium.size()
              << ", 大队=" << groups.large.size() << std::endl;
    return groups;
}

// ============ 数学函数（保持full架构）===========
std::vector<unsigned int> generate_primes_optimized(unsigned int n)
{
    if (n < 2)
        return std::vector<unsigned int>();

    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;

    unsigned int sqrt_n = static_cast<unsigned int>(std::sqrt(n));
    for (unsigned int i = 2; i <= sqrt_n; ++i)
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
    primes.reserve(n / std::log(n));
    for (unsigned int i = 2; i <= n; ++i)
    {
        if (is_prime[i])
        {
            primes.push_back(i);
        }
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

// 多线程版本的质因数分解
void factorize_factorial_multithread(unsigned int n,
                                     const std::vector<unsigned int> &primes,
                                     std::vector<unsigned int> &exponents,
                                     unsigned int num_threads = std::thread::hardware_concurrency())
{
    exponents.resize(primes.size(), 0);
    if (primes.empty())
        return;

    std::vector<std::future<void>> futures;
    std::mutex exponent_mutex;

    size_t primes_per_thread = (primes.size() + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t)
    {
        size_t start = t * primes_per_thread;
        size_t end = std::min(start + primes_per_thread, primes.size());
        if (start >= primes.size())
            break;

        futures.push_back(std::async(std::launch::async, [&, start, end]()
                                     {
            for (size_t i = start; i < end; i++) {
                unsigned int exp = factorial_exponent(n, primes[i]);
                {
                    std::lock_guard<std::mutex> lock(exponent_mutex);
                    exponents[i] = exp;
                }
            } }));
    }

    for (auto &future : futures)
        future.wait();
}

// ============ 性能比较函数（保持full架构）===========
void calculate_factorial_gmp(unsigned int n, mpz_t result, double &duration)
{
    auto start = std::chrono::high_resolution_clock::now();
    mpz_fac_ui(result, n);
    auto end = std::chrono::high_resolution_clock::now();
    duration = std::chrono::duration<double>(end - start).count();
}

// ============ 文件输出函数（保持full架构）===========
void output_factorial_to_file(const mpz_t result, const std::string &filename,
                              unsigned int n, double gpu_time, double gmp_time)
{
    // ✅ 修复5: 使用std::filesystem
    std::filesystem::create_directories("./test/result");

    std::ofstream outfile("./test/result/cgbn_improved.txt");
    if (!outfile)
    {
        std::cerr << "无法打开文件: " << filename << std::endl;
        return;
    }

    char *str = mpz_get_str(NULL, 10, result);
    size_t len = strlen(str);

    const size_t chunk_size = 10000;
    for (size_t i = 0; i < len; i += chunk_size)
    {
        size_t write_size = std::min(chunk_size, len - i);
        outfile.write(str + i, write_size);

        if (i % (chunk_size * 100) == 0)
        {
            double progress = static_cast<double>(i) / len * 100;
            std::cout << "写入文件进度: " << std::fixed << std::setprecision(1)
                      << progress << "%" << std::endl;
        }
    }

    outfile.close();
    free(str);
    std::cout << "结果已保存到: " << filename << std::endl;
}

// ============ 融合split分级思想的批量处理函数 ============
void calculate_factorial_batch(unsigned int n, const std::vector<unsigned int> &primes,
                               const std::vector<unsigned int> &exponents,
                               mpz_t result, double &gpu_duration)
{
    auto gpu_start = std::chrono::high_resolution_clock::now();

    const size_t MAX_BATCH_SIZE = 10000;
    size_t total_primes = primes.size();
    size_t num_batches = (total_primes + MAX_BATCH_SIZE - 1) / MAX_BATCH_SIZE;

    mpz_t batch_result, temp_result;
    mpz_init_set_ui(batch_result, 1);
    mpz_init(temp_result);

    std::cout << "  分批数量: " << num_batches << std::endl;

    for (size_t batch = 0; batch < num_batches; ++batch)
    {
        size_t start_idx = batch * MAX_BATCH_SIZE;
        size_t end_idx = std::min(start_idx + MAX_BATCH_SIZE, total_primes);
        size_t batch_size = end_idx - start_idx;

        // 准备当前批次的质数和指数
        std::vector<unsigned int> batch_primes(primes.begin() + start_idx, primes.begin() + end_idx);
        std::vector<unsigned int> batch_exponents(exponents.begin() + start_idx, exponents.begin() + end_idx);

        // ===== 融合split的分级思想：在批次内部分级处理 =====
        ClassifiedGroups groups = classify_and_compress(batch_primes, batch_exponents, n);

        // 处理每个级别
        if (!groups.small.empty())
        {
            std::cout << "    └─ 小队处理: " << groups.small.size() << " instances" << std::endl;
            process_batch_level<params_4096>(groups.small, temp_result);
            mpz_mul(batch_result, batch_result, temp_result);
        }

        if (!groups.medium.empty())
        {
            std::cout << "    └─ 中队处理: " << groups.medium.size() << " instances" << std::endl;
            process_batch_level<params_16384>(groups.medium, temp_result);
            mpz_mul(batch_result, batch_result, temp_result);
        }

        if (!groups.large.empty())
        {
            std::cout << "    └─ 大队处理: " << groups.large.size() << " instances" << std::endl;
            process_batch_level<params_32768>(groups.large, temp_result);
            mpz_mul(batch_result, batch_result, temp_result);
        }
    }

    auto gpu_end = std::chrono::high_resolution_clock::now();
    gpu_duration = std::chrono::duration<double>(gpu_end - gpu_start).count();

    mpz_set(result, batch_result);
    mpz_clear(batch_result);
    mpz_clear(temp_result);
}

// ============ 处理单个级别的模板函数（定义）===========
template <class params>
void process_batch_level(const std::vector<compressed_instance> &group,
                         mpz_t level_result)
{
    if (group.empty())
    {
        mpz_set_ui(level_result, 1);
        return;
    }

    mpz_set_ui(level_result, 1);

    uint32_t count;
    instance_t<params> *instances, *gpu_instances;

    // 从compressed_instance转换为instance_t
    count = group.size();
    instances = new instance_t<params>[count];
    for (uint32_t i = 0; i < count; i++)
    {
        memset(&instances[i], 0, sizeof(instance_t<params>));
        instances[i].prime._limbs[0] = group[i].prime;
        instances[i].exponent._limbs[0] = group[i].get_exponent();
        instances[i].result._limbs[0] = 1;
    }

    CUDA_CHECK(cudaMalloc((void **)&gpu_instances, sizeof(*instances) * count));
    CUDA_CHECK(cudaMemcpy(gpu_instances, instances, sizeof(*instances) * count, cudaMemcpyHostToDevice));

    cgbn_error_report_t *report;
    CUDA_CHECK(cgbn_error_report_alloc(&report));

    const int TPB = 128;
    const int IPB = TPB / params::TPI;
    const int blocks = (count + IPB - 1) / IPB;

    kernel_factorial<params><<<blocks, TPB>>>(report, gpu_instances, count);
    CUDA_CHECK(cudaDeviceSynchronize());

    CUDA_CHECK(cudaMemcpy(instances, gpu_instances, sizeof(*instances) * count, cudaMemcpyDeviceToHost));

    // 合并当前批次结果
    mpz_t temp;
    mpz_init(temp);
    for (uint32_t i = 0; i < count; i++)
    {
        mpz_set_ui(temp, 1);
        mpz_import(temp, params::BITS / 32, -1, sizeof(uint32_t), 0, 0, instances[i].result._limbs);
        mpz_mul(level_result, level_result, temp);
    }
    mpz_clear(temp);

    delete[] instances;
    CUDA_CHECK(cudaFree(gpu_instances));
    CUDA_CHECK(cgbn_error_report_free(report));
}

// ============ 性能比较的主函数（改为模板函数）===========
template <class params>
void calculate_factorial_with_comparison(unsigned int n, mpz_t result)
{
    auto total_start = std::chrono::high_resolution_clock::now();

    double gpu_duration = 0, gmp_duration = 0;

    // GPU计算（融合split分级思想的批量处理）
    std::cout << "===== GPU加速计算（融合分级优化）=====" << std::endl;

    // 步骤1: CPU生成质数表
    std::cout << "步骤1: 生成质数表..." << std::endl;
    auto prime_start = std::chrono::high_resolution_clock::now();
    std::vector<unsigned int> primes = generate_primes_optimized(n);
    auto prime_end = std::chrono::high_resolution_clock::now();
    std::cout << "  找到 " << primes.size() << " 个质数, 耗时: "
              << std::chrono::duration<double>(prime_end - prime_start).count() << " 秒" << std::endl;

    // 步骤2: CPU质因数分解（多线程优化）
    std::cout << "步骤2: 多线程质因数分解..." << std::endl;
    std::vector<unsigned int> exponents;
    auto factor_start = std::chrono::high_resolution_clock::now();
    unsigned int num_threads = std::thread::hardware_concurrency();
    std::cout << "  使用 " << num_threads << " 个线程进行质因数分解" << std::endl;
    factorize_factorial_multithread(n, primes, exponents, num_threads);
    auto factor_end = std::chrono::high_resolution_clock::now();
    std::cout << "  耗时: " << std::chrono::duration<double>(factor_end - factor_start).count() << " 秒" << std::endl;

    // 步骤3: 融合分级的GPU批量计算
    std::cout << "步骤3: 融合分级的GPU批量计算..." << std::endl;
    calculate_factorial_batch(n, primes, exponents, result, gpu_duration);
    std::cout << "GPU计算耗时: " << gpu_duration << " 秒" << std::endl;

    // GMP计算
    std::cout << "\n===== GMP传统算法计算 =====" << std::endl;
    mpz_t gmp_result;
    mpz_init(gmp_result);
    calculate_factorial_gmp(n, gmp_result, gmp_duration);
    std::cout << "GMP传统算法耗时: " << gmp_duration << " 秒" << std::endl;

    // 验证结果一致性
    std::cout << "\n===== 结果验证 =====" << std::endl;
    if (mpz_cmp(result, gmp_result) == 0)
    {
        std::cout << "✓ GPU与GMP结果一致" << std::endl;
    }
    else
    {
        std::cout << "✗ 结果不一致！" << std::endl;
    }

    // 性能比较
    std::cout << "\n===== 性能比较 =====" << std::endl;
    std::cout << "GPU计算耗时: " << gpu_duration << " 秒" << std::endl;
    std::cout << "GMP计算耗时: " << gmp_duration << " 秒" << std::endl;
    if (gpu_duration > 0 && gmp_duration > 0)
    {
        std::cout << "加速比: " << (gmp_duration / gpu_duration) << "x" << std::endl;
    }

    mpz_clear(gmp_result);

    auto total_end = std::chrono::high_resolution_clock::now();
    std::cout << "总耗时: " << std::chrono::duration<double>(total_end - total_start).count() << " 秒" << std::endl;
}

// ============ 主函数（保持full架构）===========
void print_usage(const char *program_name)
{
    std::cout << "用法: " << program_name << " [n] [输出文件]" << std::endl;
    std::cout << "计算 n! 使用GPU加速（融合分级优化）" << std::endl;
    std::cout << "参数:" << std::endl;
    std::cout << "  n         要计算阶乘的正整数 (1 - 50,000)" << std::endl;
    std::cout << "  输出文件  结果输出文件名" << std::endl;
    std::cout << "示例:" << std::endl;
    std::cout << "  " << program_name << " 10000 factorial_10000.txt" << std::endl;
}

int main(int argc, char *argv[])
{
    unsigned int n = 1000; // 默认值
    std::string output_filename = "factorial_result.txt";

    if (argc > 1)
    {
        try
        {
            n = std::stoi(argv[1]);
            if (n == 0 && argc > 1)
            {
                // 允许0和正整数
            }
            if (n > 50000)
            {
                std::cerr << "错误: n 最大支持 50,000" << std::endl;
                return 1;
            }
        }
        catch (...)
        {
            std::cerr << "错误: 无效的参数 '" << argv[1] << "'" << std::endl;
            print_usage(argv[0]);
            return 1;
        }
    }

    if (argc > 2)
    {
        output_filename = argv[2];
    }

    std::cout << "========================================" << std::endl;
    std::cout << "计算 " << n << "! 使用CGBN GPU加速（融合分级优化）" << std::endl;
    std::cout << "========================================" << std::endl;

    // 估算内存需求
    size_t estimated_bits = estimate_factorial_bits(n);
    size_t estimated_mb = (estimated_bits / 8) / (1024 * 1024);
    std::cout << n << "! 的估算大小: " << estimated_mb << " MB" << std::endl;

    mpz_t result;
    mpz_init(result);

    try
    {
        // 根据n的大小选择计算方法（保持full架构）
        // ✅ 修复6: 使用模板函数调用方式
        if (n <= 1000)
        {
            calculate_factorial_with_comparison<params_4096>(n, result);
        }
        else if (n <= 10000)
        {
            calculate_factorial_with_comparison<params_16384>(n, result);
        }
        else if (n <= 50000)
        {
            calculate_factorial_with_comparison<params_32768>(n, result);
        }
        else
        {
            std::cerr << "错误: n = " << n << " 太大，当前最大支持 n = 50,000" << std::endl;
            mpz_clear(result);
            return 1;
        }

        // 输出结果信息
        std::cout << "\n===== " << n << "! 计算结果 =====" << std::endl;
        std::cout << "十进制位数: " << mpz_sizeinbase(result, 10) << std::endl;
        std::cout << "二进制位数: " << mpz_sizeinbase(result, 2) << std::endl;

        // 输出到文件
        std::cout << "\n===== 输出结果到文件 =====" << std::endl;
        output_factorial_to_file(result, output_filename, n, 0, 0);
    }
    catch (const std::exception &e)
    {
        std::cerr << "计算过程中发生错误: " << e.what() << std::endl;
        mpz_clear(result);
        return 1;
    }

    mpz_clear(result);
    std::cout << "\n计算完成！" << std::endl;
    return 0;
}