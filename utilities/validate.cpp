#include <iostream>
#include <fstream>
#include <string>
#include <filesystem>
#include <vector>
#include <algorithm>
#include <numeric>

namespace fs = std::filesystem;

// 计算大整数的校验值
struct ValidationResult
{
    std::string filename;
    size_t totalDigits;
    size_t trailingZeros;
    int digitSum;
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

// 计算数位之和
int calculateDigitSum(const std::string &number)
{
    int sum = 0;
    for (char c : number)
    {
        if (c >= '0' && c <= '9')
        {
            sum += c - '0';
        }
    }
    return sum;
}

// 验证单个文件
ValidationResult validateFile(const fs::path &filePath)
{
    // 读取文件内容
    std::ifstream file(filePath);
    if (!file.is_open())
    {
        throw std::runtime_error("无法打开文件: " + filePath.string());
    }

    std::string number;
    file >> number; // 假设文件只包含数字，没有空格
    file.close();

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

        // 处理每个文件
        std::vector<ValidationResult> results;
        for (const auto &filePath : files)
        {
            try
            {
                ValidationResult result = validateFile(filePath);
                results.push_back(result);

                // 输出到控制台
                std::cout << "处理完成: " << result.filename << std::endl;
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
                std::cerr << "处理文件 " << filePath.filename() << " 时出错: " << e.what() << std::endl;
                report << "文件: " << filePath.filename() << "\n";
                report << "错误: 无法处理该文件\n\n";
            }
        }

        report.close();
        std::cout << "\n验证完成！报告已保存到 " << outputFile << std::endl;
        std::cout << "共处理了 " << results.size() << " 个文件" << std::endl;

        return 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << "发生错误: " << e.what() << std::endl;
        return 1;
    }
}