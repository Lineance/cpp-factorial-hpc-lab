/**
 * @author     Lensit
 */

#include <iostream>
#include <fstream>
#include <string>
#include <filesystem>
#include <vector>
#include <algorithm>
#include <sstream> // 用于更快的读取
#include <iomanip> // 用于格式化输出

namespace fs = std::filesystem;

// 计算大整数的校验值
struct ValidationResult
{
    std::string filename;
    size_t totalDigits;
    size_t trailingZeros;
    long long digitSum; // 改为 long long 防止溢出
};

// 计算末尾0的个数
size_t countTrailingZeros(const std::string &number)
{
    size_t count = 0;
    for (auto it = number.rbegin(); it != number.rend(); ++it)
    {
        if (*it == '0')
        {
            count++;
        }
        else
        {
            break;
        }
    }
    return count;
}

// 计算数位之和 (使用 long long)
long long calculateDigitSum(const std::string &number)
{
    long long sum = 0; // 改为 long long
    for (char c : number)
    {
        if (c >= '0' && c <= '9')
        {
            sum += c - '0';
        }
    }
    return sum;
}

// 验证单个文件 (优化读取速度)
ValidationResult validateFile(const fs::path &filePath)
{
    // 更快的方式：一次性读取整个文件
    std::ifstream file(filePath, std::ios::binary);
    if (!file.is_open())
    {
        throw std::runtime_error("无法打开文件: " + filePath.string());
    }

    // 使用 stringstream 快速读取全部内容
    std::ostringstream oss;
    oss << file.rdbuf();
    std::string number = oss.str();
    file.close();

    // 移除所有空白字符（换行符、空格等）
    number.erase(
        std::remove_if(number.begin(), number.end(),
                       [](unsigned char c)
                       { return std::isspace(c); }),
        number.end());

    // 计算校验值
    ValidationResult result;
    result.filename = filePath.filename().string();
    result.totalDigits = number.length();
    result.trailingZeros = countTrailingZeros(number);
    result.digitSum = calculateDigitSum(number);

    return result;
}

// 获取目录下所有文件并排序
std::vector<fs::path> getSortedFiles(const fs::path &directory)
{
    std::vector<fs::path> files;
    for (const auto &entry : fs::directory_iterator(directory))
    {
        if (entry.is_regular_file())
        {
            files.push_back(entry.path());
        }
    }
    std::sort(files.begin(), files.end());
    return files;
}

int main()
{
    const std::string inputDir = "./test/result";
    const std::string outputFile = "./test/report.txt";

    try
    {
        // 检查输入目录是否存在
        if (!fs::exists(inputDir) || !fs::is_directory(inputDir))
        {
            std::cerr << "错误: 目录 " << inputDir << " 不存在或不是有效目录" << std::endl;
            return 1;
        }

        // 获取所有文件并排序
        std::vector<fs::path> files = getSortedFiles(inputDir);

        if (files.empty())
        {
            std::cerr << "警告: 目录 " << inputDir << " 中没有找到文件" << std::endl;
            return 0;
        }

        // 打开输出文件
        std::ofstream report(outputFile);
        if (!report.is_open())
        {
            std::cerr << "错误: 无法创建报告文件 " << outputFile << std::endl;
            return 1;
        }

        // 处理每个文件并显示进度
        std::vector<ValidationResult> results;
        const size_t totalFiles = files.size();

        for (size_t i = 0; i < totalFiles; ++i)
        {
            const auto &filePath = files[i];

            // 显示进度（在同一行更新）
            std::cout << "\r处理进度: " << std::setw(3) << (i + 1) << "/" << totalFiles
                      << " [" << std::setw(3) << (i + 1) * 100 / totalFiles << "%] "
                      << "当前文件: " << filePath.filename().string()
                      << std::flush;

            try
            {
                ValidationResult result = validateFile(filePath);
                results.push_back(result);

                // 输出到控制台（新行）
                std::cout << std::endl; // 换行，避免覆盖进度信息
                std::cout << "  总位数: " << result.totalDigits << std::endl;
                std::cout << "  末尾0个数: " << result.trailingZeros << std::endl;
                std::cout << "  数位之和: " << result.digitSum << std::endl;
                std::cout << std::string(40, '-') << std::endl;

                // 写入报告文件
                report << "文件: " << result.filename << "\n";
                report << "总位数: " << result.totalDigits << "\n";
                report << "末尾0个数: " << result.trailingZeros << "\n";
                report << "数位之和: " << result.digitSum << "\n\n";
            }
            catch (const std::exception &e)
            {
                std::cout << std::endl; // 换行，避免覆盖进度信息
                std::cerr << "处理文件 " << filePath.filename() << " 时出错: " << e.what() << std::endl;
                report << "文件: " << filePath.filename() << "\n";
                report << "错误: 无法处理该文件\n\n";
            }
        }

        report.close();

        std::cout << "\n\n验证完成！报告已保存到 " << outputFile << std::endl;
        std::cout << "共处理了 " << results.size() << " 个文件" << std::endl;

        return 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << "发生错误: " << e.what() << std::endl;
        return 1;
    }
}