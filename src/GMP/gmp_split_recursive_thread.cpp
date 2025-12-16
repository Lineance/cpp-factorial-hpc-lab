/**
 * @author     Lensit
 */

#include <iostream>
#include <fstream> // 修复：添加fstream头文件用于文件操作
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

// ============================================================================
// 修复后的进度跟踪器
// ============================================================================
class ProgressTracker
{
private:
    std::atomic<unsigned long> completed_base_cases{0};
    std::atomic<unsigned long> current_depth{0};
    std::chrono::time_point<std::chrono::steady_clock> start_time;
    std::thread reporter_thread;
    std::atomic<bool> stop_reporting{false};

public:
    ProgressTracker()
    {
        start_time = std::chrono::steady_clock::now();
    }

    ~ProgressTracker()
    {
        stop_reporting = true;
        if (reporter_thread.joinable())
        {
            reporter_thread.join();
        }
    }

    void start_reporting()
    {
        reporter_thread = std::thread([this]()
                                      {
            while (!stop_reporting) {
                std::this_thread::sleep_for(std::chrono::seconds(5));
                print_progress();
            } });
    }

    void record_base_case()
    {
        completed_base_cases++;
    }

    void update_depth(int depth)
    {
        current_depth = std::max(current_depth.load(), static_cast<unsigned long>(depth));
    }

    void print_progress()
    {
        auto now = std::chrono::steady_clock::now();
        auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - start_time).count();

        std::cout << "\r[进度] 已用: " << elapsed / 60 << "m" << elapsed % 60 << "s"
                  << " | 基础计算: " << completed_base_cases
                  << " | 深度: " << current_depth
                  << std::flush;
    }
};

// ============================================================================
// 信号处理
// ============================================================================
std::atomic<bool> g_interrupted(false);

void signal_handler(int signal)
{
    if (signal == SIGINT || signal == SIGTERM)
    {
        g_interrupted.store(true);
        std::cout << "\n⚠️  收到中断信号，正在停止..." << std::endl;
    }
}

// ============================================================================
// 增强的二进制分割算法（修复版）
// ============================================================================
void factorial_binary_splitting_enhanced(
    mpz_t result,
    unsigned long n,
    unsigned long m,
    ProgressTracker *progress,
    int depth = 0)
{
    if (g_interrupted)
    {
        mpz_set_ui(result, 1);
        return;
    }

    unsigned long diff = n - m;

    // 扩展基础情况
    if (diff <= 1000)
    {
        mpz_set_ui(result, 1);
        for (unsigned long i = m + 1; i <= n; ++i)
        {
            mpz_mul_ui(result, result, i);
        }
        if (progress)
            progress->record_base_case();
        return;
    }

    // 更新深度
    if (progress)
        progress->update_depth(depth);

    unsigned long mid = m + diff / 2;

    mpz_t high, low;
    mpz_init(high);
    mpz_init(low);

// 并行递归
#pragma omp task shared(high) firstprivate(n, mid, depth) if (diff > 500000)
    {
        factorial_binary_splitting_enhanced(high, n, mid, progress, depth + 1);
    }

#pragma omp task shared(low) firstprivate(mid, m, depth) if (diff > 500000)
    {
        factorial_binary_splitting_enhanced(low, mid, m, progress, depth + 1);
    }

#pragma omp taskwait

    mpz_mul(result, high, low);

    mpz_clear(high);
    mpz_clear(low);
}

// ============================================================================
// 主计算函数
// ============================================================================
void factorial_enhanced(mpz_t result, unsigned long n)
{
    ProgressTracker progress;

    std::cout << "[计算] 启动多线程二进制分割算法..." << std::endl;
    std::cout << "[进度] 每5秒更新一次" << std::endl;

    progress.start_reporting();

#pragma omp parallel
    {
#pragma omp single
        {
            factorial_binary_splitting_enhanced(result, n, 0, &progress, 0);
        }
    }
}

// ============================================================================
// 辅助函数
// ============================================================================
std::string format_number_with_commas(unsigned long num)
{
    std::string str = std::to_string(num);
    for (int i = str.length() - 3; i > 0; i -= 3)
    {
        str.insert(i, ",");
    }
    return str;
}

// ============================================================================
// 主函数
// ============================================================================
int main(int argc, char *argv[])
{
    signal(SIGINT, signal_handler);
    signal(SIGTERM, signal_handler);

    std::cout << "================================================" << std::endl;
    std::cout << "高性能高精度阶乘计算器 v2.1" << std::endl;
    std::cout << "特性: 多线程 + 深度控制 + 自动保存" << std::endl;
    std::cout << "================================================" << std::endl;

    if (argc < 2)
    {
        std::cout << "用法: " << argv[0] << " <n> [--full] [--threads=N]" << std::endl;
        return 1;
    }

    unsigned long n = std::strtoul(argv[1], NULL, 10);
    bool show_full_result = false;
    int threads = omp_get_num_procs();

    for (int i = 2; i < argc; ++i)
    {
        if (std::string(argv[i]) == "--full")
        {
            show_full_result = true;
        }
        else if (strncmp(argv[i], "--threads=", 10) == 0)
        {
            threads = std::atoi(argv[i] + 10);
        }
    }

    omp_set_num_threads(threads);
    std::cout << "计算目标: " << format_number_with_commas(n) << "!" << std::endl;
    std::cout << "线程数: " << threads << std::endl;

    // 估算位数
    double log10_n = log10(static_cast<double>(n));
    double digits_estimated = n * (log10_n - log10(M_E)) + log10(2 * M_PI * n) / 2.0;
    digits_estimated = floor(digits_estimated) + 1;
    std::cout << "估算结果位数: ~" << format_number_with_commas(static_cast<unsigned long>(digits_estimated)) << " 位" << std::endl;

    // 初始化
    mpz_t result;
    mpz_init(result);

    // 记录时间
    auto start = std::chrono::steady_clock::now();

    // 执行计算
    factorial_enhanced(result, n);

    auto end = std::chrono::steady_clock::now();
    auto duration_s = std::chrono::duration_cast<std::chrono::seconds>(end - start).count();

    // 输出结果
    size_t actual_digits = mpz_sizeinbase(result, 10);
    std::cout << "\n✓ 计算完成！" << std::endl;
    std::cout << "================================================" << std::endl;
    std::cout << "实际结果位数: " << format_number_with_commas(actual_digits) << " 位" << std::endl;
    std::cout << "计算耗时: " << duration_s / 60 << " 分 " << duration_s % 60 << " 秒" << std::endl;

    // 显示结果预览
    if (show_full_result)
    {
        std::cout << "\n完整结果:" << std::endl;
        mpz_out_str(stdout, 10, result);
        std::cout << std::endl;
    }
    else
    {
        char *result_str = mpz_get_str(NULL, 10, result);
        std::string str(result_str);
        free(result_str);

        std::cout << "\n结果预览（前50位和后50位）:" << std::endl;
        if (str.length() <= 100)
        {
            std::cout << str << std::endl;
        }
        else
        {
            std::cout << str.substr(0, 50) << "...";
            std::cout << str.substr(str.length() - 50) << std::endl;
        }
    }

    // =======================================================================
    // 自动保存功能（新增）
    // =======================================================================
    std::cout << "\n[自动保存] 正在保存结果..." << std::endl;

    std::string filename = "./test/result/gmp_split_recursive_thread.txt";
    FILE *file = fopen(filename.c_str(), "wb");
    if (file)
    {
        mpz_out_str(file, 10, result);
        fclose(file);

        // 获取文件大小（需要fstream）
        std::ifstream infile(filename, std::ios::binary | std::ios::ate);
        size_t file_size = infile.tellg();

        std::cout << "[自动保存] 成功！文件: " << filename
                  << " (" << std::fixed << std::setprecision(2)
                  << file_size / 1024.0 / 1024.0 << " MB)" << std::endl;
    }
    else
    {
        std::cerr << "[自动保存] 错误: 无法创建文件 " << filename << std::endl;
    }
    // =======================================================================

    mpz_clear(result);
    return 0;
}