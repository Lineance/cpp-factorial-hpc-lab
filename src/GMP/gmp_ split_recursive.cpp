/**
 * @author     Lensit
 */

#include <iostream>
#include <gmp.h>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>

// 计算阶乘的二进制分割算法
// 计算范围 (n, m]，即 n! / m!
void factorial_binary_splitting(mpz_t result, unsigned long n, unsigned long m)
{
    // 基础情况处理
    switch (n - m)
    {
    case 0:
        mpz_set_ui(result, 1);
        return;
    case 1:
        mpz_set_ui(result, n);
        return;
    case 2:
        mpz_set_ui(result, n);
        mpz_mul_ui(result, result, n - 1);
        return;
    case 3:
        mpz_set_ui(result, n);
        mpz_mul_ui(result, result, n - 1);
        mpz_mul_ui(result, result, n - 2);
        return;
    }

    // 递归分割
    unsigned long mid = m + (n - m) / 2;

    mpz_t high, low;
    mpz_init(high);
    mpz_init(low);

    // 递归计算两半
    factorial_binary_splitting(high, n, mid);
    factorial_binary_splitting(low, mid, m);

    // 合并结果
    mpz_mul(result, high, low);

    // 清理
    mpz_clear(high);
    mpz_clear(low);
}

// 包装函数：计算 n!
void factorial(mpz_t result, unsigned long n)
{
    if (n <= 1)
    {
        mpz_set_ui(result, 1);
        return;
    }
    factorial_binary_splitting(result, n, 0);
}

// 获取当前时间（毫秒）
long long current_time_ms()
{
    return std::chrono::duration_cast<std::chrono::milliseconds>(
               std::chrono::system_clock::now().time_since_epoch())
        .count();
}

// 格式化数字，添加千位分隔符
std::string format_number_with_commas(unsigned long num)
{
    std::string str = std::to_string(num);
    for (int i = str.length() - 3; i > 0; i -= 3)
    {
        str.insert(i, ",");
    }
    return str;
}

// 将大数转换为带逗号的字符串
std::string mpz_to_string_with_commas(mpz_t num)
{
    char *num_str = mpz_get_str(NULL, 10, num);
    std::string str(num_str);
    free(num_str);

    // 添加千位分隔符
    int insert_pos = str.length() - 3;
    while (insert_pos > 0)
    {
        // 跳过负号
        if (str[insert_pos - 1] == '-')
            break;
        str.insert(insert_pos, ",");
        insert_pos -= 3;
    }
    return str;
}

int main(int argc, char *argv[])
{
    std::cout << "高性能高精度阶乘计算器 (二进制分割算法)" << std::endl;
    std::cout << "================================================" << std::endl;

    // 解析命令行参数
    unsigned long n = 0;
    bool show_full_result = false;

    if (argc < 2)
    {
        std::cout << "用法: " << argv[0] << " <n> [--full]" << std::endl;
        std::cout << "示例: " << argv[0] << " 1000000" << std::endl;
        std::cout << "      " << argv[0] << " 1000000000 --full" << std::endl;
        std::cout << "\n警告: 10^9! 约有 856,570,552 位数字，计算需要大量内存和时间！" << std::endl;
        return 1;
    }

    n = std::strtoul(argv[1], NULL, 10);

    if (argc > 2 && strcmp(argv[2], "--full") == 0)
    {
        show_full_result = true;
    }

    std::cout << "计算目标: " << format_number_with_commas(n) << "!" << std::endl;

    // 估算结果位数（斯特林公式）
    // log10(n!) ≈ n*log10(n/e) + log10(2πn)/2
    double log10_n = log10(static_cast<double>(n));
    double log10_e = log10(M_E);
    double digits_estimated = n * (log10_n - log10_e) + log10(2 * M_PI * n) / 2.0;
    digits_estimated = floor(digits_estimated) + 1;

    std::cout << "估算结果位数: ~" << format_number_with_commas(static_cast<unsigned long>(digits_estimated)) << " 位" << std::endl;

    // 检查内存警告
    if (n >= 100000000)
    { // 1亿以上
        std::cout << "\n⚠️  警告: 计算 " << n << "! 需要大量内存（预计 > 500MB）" << std::endl;
        std::cout << "请确保系统有足够内存，继续计算？(y/N): ";
        char confirm;
        std::cin >> confirm;
        if (confirm != 'y' && confirm != 'Y')
        {
            std::cout << "计算已取消。" << std::endl;
            return 0;
        }
    }

    std::cout << "\n开始计算..." << std::endl;

    // 初始化GMP大数
    mpz_t result;
    mpz_init(result);

    // 记录开始时间
    long long start_time = current_time_ms();

    // 执行计算
    factorial(result, n);

    // 记录结束时间
    long long end_time = current_time_ms();
    long long duration_ms = end_time - start_time;

    // 计算实际位数
    size_t actual_digits = mpz_sizeinbase(result, 10);

    std::cout << "\n✓ 计算完成！" << std::endl;
    std::cout << "================================================" << std::endl;
    std::cout << "实际结果位数: " << format_number_with_commas(actual_digits) << " 位" << std::endl;
    std::cout << "计算耗时: " << duration_ms / 1000.0 << " 秒" << std::endl;

    // 显示内存使用估算（GMP内部使用）
    size_t result_size_bytes = mpz_size(result) * sizeof(mp_limb_t);
    std::cout << "结果内存占用: ~" << format_number_with_commas(result_size_bytes) << " 字节" << std::endl;

    // 根据参数决定输出内容
    if (show_full_result)
    {
        std::cout << "\n完整结果:" << std::endl;
        char *result_str = mpz_get_str(NULL, 10, result);
        std::cout << result_str << std::endl;
        free(result_str);
    }
    else
    {
        std::cout << "\n结果预览（前50位和后50位）:" << std::endl;

        // 获取完整字符串
        char *result_str = mpz_get_str(NULL, 10, result);
        std::string result_string(result_str);
        free(result_str);

        if (result_string.length() <= 100)
        {
            std::cout << result_string << std::endl;
        }
        else
        {
            std::cout << result_string.substr(0, 50) << "...";
            std::cout << result_string.substr(result_string.length() - 50) << std::endl;
        }

        std::cout << "\n提示: 使用 --full 参数显示完整结果" << std::endl;
    }

    // 保存到文件（可选）
    std::cout << "\n是否保存结果到文件？(y/N): ";
    char save_confirm;
    std::cin >> save_confirm;
    if (save_confirm == 'y' || save_confirm == 'Y')
    {
        std::string filename = "factorial_" + std::to_string(n) + ".txt";
        FILE *file = fopen(filename.c_str(), "w");
        if (file)
        {
            mpz_out_str(file, 10, result);
            fclose(file);
            std::cout << "结果已保存到: " << filename << std::endl;
        }
        else
        {
            std::cerr << "错误: 无法创建文件！" << std::endl;
        }
    }

    // 清理
    mpz_clear(result);

    return 0;
}