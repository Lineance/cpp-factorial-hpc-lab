/**
 * @author     pieceofcorn
 */

#include <gmp.h>
#include <iostream>
#include <fstream>
#include <chrono>
#include <unistd.h> // for getpid()
#include <cstring>  // for strtok

/* 读取 /proc/[pid]/status 中的 VmRSS 峰值（单位：KB） */
static long get_peak_rss_kb()
{
    long rss = 0;
    char line[256];
    char path[32];
    snprintf(path, sizeof(path), "/proc/%d/status", getpid());
    FILE *f = fopen(path, "r");
    if (!f)
        return -1;
    while (fgets(line, sizeof(line), f))
        if (strncmp(line, "VmRSS:", 6) == 0)
        {
            char *p = line + 6;
            rss = atol(p); // 第一个数字就是 KB
            break;
        }
    fclose(f);
    return rss;
}

int main(int argc, char *argv[])
{
    if (argc != 2)
    {
        std::cerr << "用法: " << argv[0] << " n\n";
        return 1;
    }
    unsigned long n = std::stoul(argv[1]);

    /* 开始计时 */
    auto t0 = std::chrono::steady_clock::now();

    /* 计算阶乘 */
    mpz_t fact;
    mpz_init(fact);
    mpz_fac_ui(fact, n); // 核心，其余只是辅助

    /* 结束计时 */
    auto t1 = std::chrono::steady_clock::now();
    auto us = std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();

    /* 取内存 */
    long mem_kb = get_peak_rss_kb();

    /* 输出到屏幕 */
    gmp_printf("阶乘结果（前 200 字符）: %.200s%s\n",
               mpz_get_str(nullptr, 10, fact),
               mpz_sizeinbase(fact, 10) > 200 ? "...(截断)" : "");
    std::cout << "耗时: " << us << " μs\n";
    std::cout << "峰值内存: " << mem_kb << " KB\n";

    /* 写文件：结果 + 耗时 + 内存 */
    std::ofstream fout("./test/result/gmp_mpz_fac_ui.txt");
    fout << mpz_get_str(nullptr, 10, fact) << '\n';
    fout << "# 耗时(us): " << us << '\n';
    fout << "# 峰值内存(KB): " << mem_kb << '\n';
    fout.close();

    mpz_clear(fact);
    return 0;
}
