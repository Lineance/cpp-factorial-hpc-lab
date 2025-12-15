/**
 * @author     Lensit
 */

#include <iostream>
#include <vector>
#include <chrono>
#include <thread>
#include <atomic>
#include <mutex>
#include <condition_variable>
#include <queue>
#include <future>
#include <fstream>
#include <iomanip>
#include <gmp.h>
#include <cuda_runtime.h>
#include <cmath>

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

// ============ 线程池实现 ============
class ThreadPool
{
private:
    std::vector<std::thread> workers;
    std::queue<std::function<void()>> tasks;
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
    // 使用斯特林公式近似：log2(n!) ≈ n*log2(n) - n*log2(e) + 0.5*log2(2*pi*n)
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

// 预定义不同精度的参数，支持到10^6级别
typedef factorial_params_t<8, 1024> params_100;       // 适用于 n ≤ 100
typedef factorial_params_t<8, 2048> params_500;       // 适用于 n ≤ 500
typedef factorial_params_t<8, 4096> params_1000;      // 适用于 n ≤ 1000
typedef factorial_params_t<8, 8192> params_5000;      // 适用于 n ≤ 5000
typedef factorial_params_t<8, 16384> params_10000;    // 适用于 n ≤ 10000
typedef factorial_params_t<8, 32768> params_50000;    // 适用于 n ≤ 50000
typedef factorial_params_t<8, 65536> params_100000;   // 适用于 n ≤ 100000
typedef factorial_params_t<8, 131072> params_500000;  // 适用于 n ≤ 500000
typedef factorial_params_t<8, 262144> params_1000000; // 适用于 n ≤ 1,000,000

// 根据n选择适当的参数
template <unsigned int n>
struct params_selector
{
    typedef typename std::conditional<
        (n <= 100), params_100,
        typename std::conditional<
            (n <= 500), params_500,
            typename std::conditional<
                (n <= 1000), params_1000,
                typename std::conditional<
                    (n <= 5000), params_5000,
                    typename std::conditional<
                        (n <= 10000), params_10000,
                        typename std::conditional<
                            (n <= 50000), params_50000,
                            typename std::conditional<
                                (n <= 100000), params_100000,
                                typename std::conditional<
                                    (n <= 500000), params_500000,
                                    params_1000000>::type>::type>::type>::type>::type>::type>::type>::type type;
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
std::vector<unsigned int> generate_primes_optimized(unsigned int n)
{
    if (n < 2)
        return std::vector<unsigned int>();

    // 使用分段筛法提高大数质数生成效率[1,2](@ref)
    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;

    unsigned int sqrt_n = static_cast<unsigned int>(std::sqrt(n));

    // 优化的筛法实现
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
    primes.reserve(n / std::log(n)); // 预分配空间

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
            for (size_t i = start; i < end; ++i) {
                unsigned int exp = factorial_exponent(n, primes[i]);
                {
                    std::lock_guard<std::mutex> lock(exponent_mutex);
                    exponents[i] = exp;
                }
            } }));
    }

    // 等待所有任务完成
    for (auto &future : futures)
    {
        future.wait();
    }
}

// ============ 性能比较函数 ============
void calculate_factorial_gmp(unsigned int n, mpz_t result, double &duration)
{
    auto start = std::chrono::high_resolution_clock::now();

    mpz_fac_ui(result, n);

    auto end = std::chrono::high_resolution_clock::now();
    duration = std::chrono::duration<double>(end - start).count();
}

// ============ 文件输出函数 ============
void output_factorial_to_file(const mpz_t result, const std::string &filename,
                              unsigned int n, double gpu_time, double gmp_time)
{
    std::ofstream outfile(filename);
    if (!outfile)
    {
        std::cerr << "无法打开文件: " << filename << std::endl;
        return;
    }

    auto now = std::chrono::system_clock::now();
    std::time_t time = std::chrono::system_clock::to_time_t(now);

    outfile << "大数阶乘计算结果" << std::endl;
    outfile << "==================" << std::endl;
    outfile << "计算时间: " << std::ctime(&time);
    outfile << "n = " << n << std::endl;
    outfile << "十进制位数: " << mpz_sizeinbase(result, 10) << std::endl;
    outfile << "二进制位数: " << mpz_sizeinbase(result, 2) << std::endl;
    outfile << "GPU计算耗时: " << std::fixed << std::setprecision(3) << gpu_time << " 秒" << std::endl;
    outfile << "GMP计算耗时: " << gmp_time << " 秒" << std::endl;

    if (gpu_time > 0 && gmp_time > 0)
    {
        outfile << "加速比: " << (gmp_time / gpu_time) << "x" << std::endl;
    }

    outfile << "\n阶乘结果:" << std::endl;
    outfile << "==========" << std::endl;

    // 对于大数，分段输出避免内存问题[1](@ref)
    char *str = mpz_get_str(NULL, 10, result);
    size_t len = strlen(str);

    const size_t chunk_size = 10000; // 每次写入10000字符
    for (size_t i = 0; i < len; i += chunk_size)
    {
        size_t write_size = std::min(chunk_size, len - i);
        outfile.write(str + i, write_size);

        // 显示进度
        if (i % (chunk_size * 100) == 0)
        {
            double progress = static_cast<double>(i) / len * 100;
            std::cout << "写入文件进度: " << std::fixed << std::setprecision(1)
                      << progress << "%" << std::endl;
        }
    }

    outfile << std::endl;
    outfile.close();
    free(str);

    std::cout << "结果已保存到: " << filename << std::endl;
}

// ============ 分批处理GPU计算 ============
template <class params>
void calculate_factorial_batch(unsigned int n, mpz_t result, double &gpu_duration)
{
    auto start = std::chrono::high_resolution_clock::now();

    std::cout << "计算 " << n << "! 使用CGBN GPU加速（分批处理）" << std::endl;
    std::cout << "使用参数: TPI=" << params::TPI << ", BITS=" << params::BITS << std::endl;

    // 步骤1: CPU生成质数表
    std::cout << "步骤1: 生成质数表..." << std::endl;
    auto prime_start = std::chrono::high_resolution_clock::now();
    std::vector<unsigned int> primes = generate_primes_optimized(n);
    auto prime_end = std::chrono::high_resolution_clock::now();
    std::cout << "  找到 " << primes.size() << " 个质数" << std::endl;
    std::cout << "  耗时: " << std::chrono::duration<double>(prime_end - prime_start).count() << " 秒" << std::endl;

    // 步骤2: CPU质因数分解（多线程优化）
    std::cout << "步骤2: 多线程质因数分解..." << std::endl;
    std::vector<unsigned int> exponents;
    auto factor_start = std::chrono::high_resolution_clock::now();

    unsigned int num_threads = std::thread::hardware_concurrency();
    std::cout << "  使用 " << num_threads << " 个线程进行质因数分解" << std::endl;
    factorize_factorial_multithread(n, primes, exponents, num_threads);

    auto factor_end = std::chrono::high_resolution_clock::now();
    std::cout << "  耗时: " << std::chrono::duration<double>(factor_end - factor_start).count() << " 秒" << std::endl;

    // 步骤3: 分批处理GPU计算
    std::cout << "步骤3: 分批GPU计算..." << std::endl;

    // 估算GPU内存限制，根据实际情况调整
    const size_t MAX_BATCH_SIZE = 10000; // 每批最多处理10000个质数
    size_t total_primes = primes.size();
    size_t num_batches = (total_primes + MAX_BATCH_SIZE - 1) / MAX_BATCH_SIZE;

    std::cout << "  总质数数量: " << total_primes << ", 分批数量: " << num_batches << std::endl;

    mpz_t batch_result, temp_result;
    mpz_init_set_ui(batch_result, 1);
    mpz_init(temp_result);

    auto gpu_start = std::chrono::high_resolution_clock::now();

    for (size_t batch = 0; batch < num_batches; ++batch)
    {
        size_t start_idx = batch * MAX_BATCH_SIZE;
        size_t end_idx = std::min(start_idx + MAX_BATCH_SIZE, total_primes);
        size_t batch_size = end_idx - start_idx;

        std::cout << "  处理批次 " << batch + 1 << "/" << num_batches
                  << " (质数 " << start_idx << "-" << end_idx - 1 << ")" << std::endl;

        // 准备当前批次的质数和指数
        std::vector<unsigned int> batch_primes(primes.begin() + start_idx, primes.begin() + end_idx);
        std::vector<unsigned int> batch_exponents(exponents.begin() + start_idx, exponents.begin() + end_idx);

        // GPU计算当前批次
        uint32_t count;
        instance_t<params> *instances, *gpu_instances;

        instances = factorial_cpu_t<params>::generate_instances(batch_primes, batch_exponents, count);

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

        // 合并当前批次结果到总结果
        factorial_cpu_t<params>::to_mpz(temp_result, instances, count);
        mpz_mul(batch_result, batch_result, temp_result);

        // 清理当前批次资源
        factorial_cpu_t<params>::free_instances(instances);
        CUDA_CHECK(cudaFree(gpu_instances));
        CUDA_CHECK(cgbn_error_report_free(report));
    }

    auto gpu_end = std::chrono::high_resolution_clock::now();
    gpu_duration = std::chrono::duration<double>(gpu_end - gpu_start).count();

    mpz_set(result, batch_result);
    mpz_clear(batch_result);
    mpz_clear(temp_result);

    auto end = std::chrono::high_resolution_clock::now();
    std::cout << "总耗时: " << std::chrono::duration<double>(end - start).count() << " 秒" << std::endl;
    std::cout << "GPU计算耗时: " << gpu_duration << " 秒" << std::endl;
}

// ============ 性能比较的主函数 ============
template <class params>
void calculate_factorial_with_comparison(unsigned int n, mpz_t result)
{
    auto total_start = std::chrono::high_resolution_clock::now();

    double gpu_duration = 0, gmp_duration = 0;

    // GPU计算（使用分批处理）
    std::cout << "===== GPU加速计算（分批处理）=====" << std::endl;
    calculate_factorial_batch<params>(n, result, gpu_duration);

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

// ============ 主函数 ============
void print_usage(const char *program_name)
{
    std::cout << "用法: " << program_name << " [n] [输出文件]" << std::endl;
    std::cout << "计算 n! 使用GPU加速" << std::endl;
    std::cout << "参数:" << std::endl;
    std::cout << "  n         要计算阶乘的正整数 (1 - 1,000,000)" << std::endl;
    std::cout << "  输出文件  结果输出文件名 (默认: factorial_n.txt)" << std::endl;
    std::cout << "示例:" << std::endl;
    std::cout << "  " << program_name << " 100     # 计算100!" << std::endl;
    std::cout << "  " << program_name << " 50000 result.txt # 计算50000!并输出到result.txt" << std::endl;
}

int main(int argc, char *argv[])
{
    unsigned int n = 100; // 默认值
    std::string output_filename = "";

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
            if (n > 1000000)
            {
                std::cerr << "错误: n 最大支持 1,000,000" << std::endl;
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
        output_filename = argv[2];
    }
    else
    {
        output_filename = "factorial_" + std::to_string(n) + ".txt";
    }

    if (argc > 3)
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

        // 输出到文件
        output_factorial_to_file(result, output_filename, n, 0, 0);

        mpz_clear(result);
        return 0;
    }

    // 估算内存需求
    size_t estimated_bits = estimate_factorial_bits(n);
    size_t estimated_mb = (estimated_bits / 8) / (1024 * 1024);
    std::cout << n << "! 的估算大小: " << estimated_mb << " MB" << std::endl;

    if (estimated_mb > 1000)
    { // 超过1GB时警告
        std::cout << "警告: 计算结果可能占用大量内存 (" << estimated_mb << " MB)" << std::endl;
        std::cout << "是否继续? (y/n): ";
        char response;
        std::cin >> response;
        if (response != 'y' && response != 'Y')
        {
            return 0;
        }
    }

    mpz_t result;
    mpz_init(result);

    try
    {
        double gpu_time = 0, gmp_time = 0;

        // 根据n的大小选择计算方法
        if (n <= 100)
        {
            calculate_factorial_with_comparison<params_100>(n, result);
        }
        else if (n <= 500)
        {
            calculate_factorial_with_comparison<params_500>(n, result);
        }
        else if (n <= 1000)
        {
            calculate_factorial_with_comparison<params_1000>(n, result);
        }
        else if (n <= 5000)
        {
            calculate_factorial_with_comparison<params_5000>(n, result);
        }
        else if (n <= 10000)
        {
            calculate_factorial_with_comparison<params_10000>(n, result);
        }
        else if (n <= 50000)
        {
            calculate_factorial_with_comparison<params_50000>(n, result);
        }
        else if (n <= 100000)
        {
            calculate_factorial_with_comparison<params_100000>(n, result);
        }
        else if (n <= 500000)
        {
            calculate_factorial_with_comparison<params_500000>(n, result);
        }
        else if (n <= 1000000)
        {
            calculate_factorial_with_comparison<params_1000000>(n, result);
        }
        else
        {
            std::cerr << "错误: n = " << n << " 太大，当前最大支持 n = 1,000,000" << std::endl;
            mpz_clear(result);
            return 1;
        }

        // 输出结果信息
        std::cout << "\n===== " << n << "! 计算结果 =====" << std::endl;
        std::cout << "十进制位数: " << mpz_sizeinbase(result, 10) << std::endl;
        std::cout << "二进制位数: " << mpz_sizeinbase(result, 2) << std::endl;

        // 输出到文件
        std::cout << "\n===== 输出结果到文件 =====" << std::endl;
        output_factorial_to_file(result, output_filename, n, gpu_time, gmp_time);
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