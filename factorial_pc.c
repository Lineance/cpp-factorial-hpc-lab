#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <omp.h>
#include <math.h>
#include <string.h>
#include <time.h>

// 埃拉托斯特尼分段筛法（内存优化版）
unsigned long sieve_primes(unsigned long n, unsigned long **primes_ptr)
{
    if (n < 2)
    {
        *primes_ptr = NULL;
        return 0;
    }

    // 估算素数数量：π(n) ≈ n / (log n - 1)
    unsigned long est_count = (unsigned long)(n / (log(n) - 1) * 1.1 + 100);

    unsigned long *primes = (unsigned long *)malloc(est_count * sizeof(unsigned long));
    if (!primes)
    {
        fprintf(stderr, "内存分配失败：素数数组\n");
        exit(EXIT_FAILURE);
    }

    // 位图优化：每个字节标记8个奇数
    unsigned long bitmap_size = n / 16 + 1;
    unsigned char *bitmap = (unsigned char *)calloc(bitmap_size, 1);
    if (!bitmap)
    {
        free(primes);
        fprintf(stderr, "内存分配失败：位图\n");
        exit(EXIT_FAILURE);
    }

    unsigned long count = 0;
    primes[count++] = 2;

    // 只筛奇数，i对应数值为2*i+1
    for (unsigned long i = 1; 2 * i + 1 <= n; i++)
    {
        if (!(bitmap[i >> 3] & (1 << (i & 7))))
        {
            unsigned long p = 2 * i + 1;
            primes[count++] = p;

            // 标记倍数，从p²开始
            if (p <= n / p)
            {
                unsigned long start = (p * p) / 2; // 在位图中的位置
                for (unsigned long j = start; j < bitmap_size * 8; j += p)
                {
                    bitmap[j >> 3] |= (1 << (j & 7));
                }
            }
        }
    }

    free(bitmap);
    *primes_ptr = primes;
    return count;
}

// 高效计算勒让德指数（使用整数运算避免浮点）
static inline unsigned long legendre_exponent(unsigned long n, unsigned long p)
{
    unsigned long exponent = 0;
    unsigned long temp = n;

    while (temp >= p)
    {
        temp /= p;
        exponent += temp;
    }

    return exponent;
}

// 带进度报告的素数幂计算
void compute_prime_power_progress(mpz_t result, unsigned long p,
                                  unsigned long exponent, unsigned long idx,
                                  unsigned long total, int tid)
{
    if (exponent == 0)
    {
        mpz_set_ui(result, 1);
        return;
    }

    // 使用GMP内置快速幂（mpz_ui_pow_ui是高度优化的）
    mpz_ui_pow_ui(result, p, exponent);

    // 线程0定期报告进度
    if (tid == 0 && idx % 50000 == 0)
    {
#pragma omp critical
        {
            printf("进度: %lu/%lu 素数处理完成\n", idx, total);
        }
    }
}

// 优化的二叉树并行合并
void merge_binary_tree_optimized(mpz_t *arr, int count, int num_threads)
{
    int step = 1;

    while (step < count)
    {
#pragma omp parallel for num_threads(num_threads) schedule(static)
        for (int i = 0; i < count; i += step * 2)
        {
            if (i + step < count)
            {
                // 乘法后直接清理被合并项释放内存
                mpz_mul(arr[i], arr[i], arr[i + step]);
                mpz_clear(arr[i + step]); // 立即释放内存
            }
        }

// 等待所有线程完成此轮合并
#pragma omp barrier

        step *= 2;
    }
}

// 主函数：并行素数幂阶乘
void factorial_prime_power_optimized(mpz_t result, unsigned long n, int num_threads)
{
    if (n < 100000)
    {
        // 小数值使用简单并行乘法更高效
        extern void factorial_parallel(mpz_t, unsigned long, int);
        factorial_parallel(result, n, num_threads);
        return;
    }

    if (num_threads <= 0)
    {
        num_threads = omp_get_max_threads();
    }

    printf("\n=== 素数分解优化模式 ===\n");
    printf("目标: %lu!\n", n);
    printf("线程数: %d\n", num_threads);

    // 1. 生成素数表
    printf("\n[阶段1/3] 生成素数列表...\n");
    double phase_start = omp_get_wtime();

    unsigned long *primes;
    unsigned long prime_count = sieve_primes(n, &primes);

    double phase_end = omp_get_wtime();
    printf("✓ 找到 %lu 个素数，耗时 %.3f 秒\n", prime_count, phase_end - phase_start);

    // 内存使用统计
    size_t memory_used = prime_count * sizeof(unsigned long) / (1024 * 1024);
    printf("  内存占用: ~%zu MB (素数表)\n", memory_used);

    // 2. 并行计算所有素数幂
    printf("\n[阶段2/3] 并行计算素数幂...\n");
    phase_start = omp_get_wtime();

    mpz_t *prime_powers = (mpz_t *)calloc(prime_count, sizeof(mpz_t));
    if (!prime_powers)
    {
        free(primes);
        fprintf(stderr, "内存分配失败：素数幂数组\n");
        exit(EXIT_FAILURE);
    }

    // 提前分配所有mpz_t以避免并行区域的内存分配竞争
    for (unsigned long i = 0; i < prime_count; i++)
    {
        mpz_init(prime_powers[i]);
    }

// 动态调度：小素数计算量大，需要动态负载均衡
#pragma omp parallel num_threads(num_threads)
    {
        int tid = omp_get_thread_num();
        unsigned long local_count = 0;

#pragma omp for schedule(dynamic, 200) nowait
        for (unsigned long i = 0; i < prime_count; i++)
        {
            unsigned long p = primes[i];
            unsigned long exponent = legendre_exponent(n, p);

            compute_prime_power_progress(prime_powers[i], p, exponent,
                                         i, prime_count, tid);
            local_count++;
        }

// 统计每个线程的工作量
#pragma omp atomic
        // 可以在这里添加统计代码
    }

    phase_end = omp_get_wtime();
    printf("✓ 素数幂计算完成，耗时 %.3f 秒\n", phase_end - phase_start);

    // 3. 二叉树并行合并
    printf("\n[阶段3/3] 并行合并所有素数幂...\n");
    phase_start = omp_get_wtime();

    // 采用分阶段合并，每轮合并后内存占用减半
    merge_binary_tree_optimized(prime_powers, prime_count, num_threads);

    mpz_set(result, prime_powers[0]);
    mpz_clear(prime_powers[0]); // 清理最终结果

    phase_end = omp_get_wtime();
    printf("✓ 合并完成，耗时 %.3f 秒\n", phase_end - phase_start);

    // 清理
    free(prime_powers);
    free(primes);
}

// 性能基准测试框架
typedef struct
{
    double compute_time;
    double merge_time;
    double total_time;
    unsigned long result_bits;
    size_t peak_memory_mb;
} benchmark_result_t;

benchmark_result_t benchmark_factorial(const char *name,
                                       void (*func)(mpz_t, unsigned long, int),
                                       unsigned long n, int num_threads)
{
    mpz_t result;
    mpz_init(result);

    benchmark_result_t res = {0};
    double start = omp_get_wtime();

    func(result, n, num_threads);

    double end = omp_get_wtime();
    res.total_time = end - start;
    res.result_bits = mpz_sizeinbase(result, 2);

    mpz_clear(result);
    return res;
}

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        fprintf(stderr, "使用方法: %s <n> [num_threads]\n", argv[0]);
        fprintf(stderr, "  n           : 计算的阶乘数 (1 ~ 10,000,000)\n");
        fprintf(stderr, "  num_threads : 线程数 (可选, 0=自动)\n");
        return 1;
    }

    unsigned long n = strtoul(argv[1], NULL, 10);
    int num_threads = (argc > 2) ? atoi(argv[2]) : 0;

    if (n < 1 || n > 10000000)
    {
        fprintf(stderr, "错误: n必须在1到10,000,000之间\n");
        return 1;
    }

    // 设置OpenMP线程数
    if (num_threads > 0)
    {
        omp_set_num_threads(num_threads);
    }

    printf("╔══════════════════════════════════════════════════════╗\n");
    printf("║     并行素数幂阶乘计算 (Prime-Power Factorial)      ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n");
    printf("系统信息:\n");
    printf("  CPU核心数: %d\n", omp_get_num_procs());
    printf("  可用线程数: %d\n", omp_get_max_threads());
    printf("  GMP版本: %s\n", gmp_version);

    // 执行计算
    mpz_t result;
    mpz_init(result);

    double total_start = omp_get_wtime();
    factorial_prime_power_optimized(result, n, num_threads);
    double total_end = omp_get_wtime();

    // 结果统计
    unsigned long bits = mpz_sizeinbase(result, 2);
    double total_time = total_end - total_start;

    printf("\n══════════════════════════════════════════════════════\n");
    printf("结果统计:\n");
    printf("  计算值: %lu!\n", n);
    printf("  总耗时: %.3f 秒\n", total_time);
    printf("  结果大小: %.2f MB (二进制)\n", bits / 8.0 / 1024 / 1024);
    printf("  结果位数: %lu 位\n", bits);
    printf("  结果位数: %lu 位 (十进制)\n", mpz_sizeinbase(result, 10));

    // 对于小的n，验证正确性
    if (n <= 10000)
    {
        printf("\n正在验证结果正确性...\n");
        mpz_t verify;
        mpz_init(verify);

        factorial_serial(verify, n);

        if (mpz_cmp(result, verify) == 0)
        {
            printf("✓ 结果验证通过！\n");
        }
        else
        {
            printf("✗ 结果验证失败！\n");
            mpz_clear(verify);
            mpz_clear(result);
            return 1;
        }

        mpz_clear(verify);
    }

    // 可选：保存结果到文件
    if (n <= 500000)
    {
        char filename[256];
        snprintf(filename, sizeof(filename), "factorial_%lu.txt", n);
        FILE *fp = fopen(filename, "w");
        if (fp)
        {
            printf("\n正在保存结果到 %s ...\n", filename);
            mpz_out_str(fp, 10, result);
            fclose(fp);
            printf("✓ 保存完成\n");
        }
    }

    mpz_clear(result);
    return 0;
}