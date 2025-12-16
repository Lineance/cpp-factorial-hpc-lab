/**
 * @author     xcx114514
 */

#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <complex>
#include <chrono>
#include <iomanip>
#include <sstream>
using namespace std;
using namespace chrono;

const long long BASE = 100; // 压位基数 10^2
const int BASE_DIGITS = 2;  // 每个元素2位十进制数

using Complex = complex<long double>;
const double PI = acos(-1.0);

// 反转数组计算（缓存优化）
vector<int> getRevArray(int limit)
{
    vector<int> rev(limit);
    rev[0] = 0;
    for (int i = 1; i < limit; i++)
    {
        rev[i] = (rev[i >> 1] >> 1) | ((i & 1) ? (limit >> 1) : 0);
    }
    return rev;
}

void fft(vector<Complex> &a, int limit, int type)
{
    vector<int> rev = getRevArray(limit);
    for (int i = 0; i < limit; i++)
    {
        if (i < rev[i])
        {
            swap(a[i], a[rev[i]]);
        }
    }

    for (int mid = 1; mid < limit; mid <<= 1)
    {
        // 修复：旋转因子角度计算
        Complex wn(cos(PI / mid), type * sin(PI / mid));

        for (int left = 0; left < limit; left += (mid << 1))
        {
            Complex w(1, 0);

            for (int k = 0; k < mid; k++)
            {
                Complex x = a[left + k];
                Complex y = w * a[left + k + mid];

                a[left + k] = x + y;
                a[left + k + mid] = x - y;
                w *= wn;
            }
        }
    }

    if (type == -1)
    {
        for (int i = 0; i < limit; i++)
        {
            a[i] /= limit;
        }
    }
}

class HugeInteger
{
    friend ostream &operator<<(ostream &, const HugeInteger &);

private:
    vector<long long> digits; // 每个元素存储0~BASE-1

    // 移除前导零
    void trim()
    {
        while (digits.size() > 1 && digits.back() == 0)
        {
            digits.pop_back();
        }
    }

    // 批量处理进位，减少除法操作
    void normalize()
    {
        long long carry = 0;
        for (size_t i = 0; i < digits.size(); i++)
        {
            digits[i] += carry;
            carry = digits[i] / BASE;
            digits[i] %= BASE;
        }
        while (carry > 0)
        {
            digits.push_back(carry % BASE);
            carry /= BASE;
        }
        trim();
    }

public:
    HugeInteger(long long num = 0)
    {
        if (num == 0)
        {
            digits.push_back(0);
        }
        else
        {
            while (num > 0)
            {
                digits.push_back(num % BASE);
                num /= BASE;
            }
        }
    }

    HugeInteger(const string &num)
    {
        int len = num.length();
        for (int i = len; i > 0; i -= BASE_DIGITS)
        {
            int start = max(0, i - BASE_DIGITS);
            string chunk = num.substr(start, i - start);
            long long value = stoll(chunk);
            digits.push_back(value);
        }
        trim();
    }

    // 获取压位单元数量
    size_t getNumChunks() const
    {
        return digits.size();
    }

    // 获取十进制位数
    size_t getDecimalDigits() const
    {
        if (digits.empty() || (digits.size() == 1 && digits[0] == 0))
        {
            return 1; // 数字0有1位
        }

        // 计算总位数 = (n-1)*9 + 最高位的位数
        size_t totalDigits = (digits.size() - 1) * BASE_DIGITS;
        long long highest = digits.back();

        // 计算最高位的位数
        while (highest > 0)
        {
            totalDigits++;
            highest /= 10;
        }

        return totalDigits;
    }

    HugeInteger operator*(const HugeInteger &next) const
    {
        if ((digits.size() == 1 && digits[0] == 0) ||
            (next.digits.size() == 1 && next.digits[0] == 0))
        {
            return HugeInteger(0);
        }

        int limit = 1;
        while (limit < (int)(digits.size() + next.digits.size()))
        {
            limit *= 2;
        }

        // 三次变两次：将两个实数序列编码到一个复数序列中
        // 实部存储第一个数，虚部存储第二个数
        vector<Complex> P(limit, Complex(0, 0));

        for (size_t i = 0; i < digits.size(); i++)
        {
            P[i].real(digits[i]);
        }
        for (size_t i = 0; i < next.digits.size(); i++)
        {
            P[i].imag(next.digits[i]);
        }

        // 一次正向FFT
        fft(P, limit, 1);

        // 计算乘积：P[i] = P[i] * P[i]
        for (int i = 0; i < limit; i++)
        {
            long double a = P[i].real();
            long double b = P[i].imag();
            // (a+bi)^2 = (a^2-b^2) + 2abi
            P[i] = Complex(a * a - b * b, 2.0 * a * b);
        }

        // 执行逆向FFT
        fft(P, limit, -1);

        HugeInteger result;
        result.digits.resize(limit + 1);

        // 收集结果：取虚部的一半
        for (int i = 0; i < limit; i++)
        {
            // 我们需要的卷积结果，对应虚部的一半
            result.digits[i] = (long long)(round(P[i].imag() / 2.0));
        }

        // 批量处理进位
        result.normalize();

        return result;
    }
    // 分治法计算阶乘
    static HugeInteger factorialDivideConquer(int left, int right)
    {
        if (left == right)
        {
            return HugeInteger(left);
        }
        int mid = (left + right) / 2;
        HugeInteger leftResult = factorialDivideConquer(left, mid);
        HugeInteger rightResult = factorialDivideConquer(mid + 1, right);
        return leftResult * rightResult;
    }
    // 获取当前对象的大小估算（字节数）（新增方法）
    size_t estimateMemoryUsage() const
    {
        return digits.size() * sizeof(long long) + sizeof(*this);
    }
};
// 分治法合并块
static HugeInteger mergeBlocksDivideConquer(const vector<HugeInteger> &blocks, int left, int right)
{
    if (left == right)
    {
        return blocks[left]; // 只有一个块，直接返回
    }
    if (left + 1 == right)
    {
        return blocks[left] * blocks[right]; // 两个块，直接相乘
    }

    int mid = (left + right) / 2;
    // 递归合并左半部分和右半部分
    HugeInteger left_merged = mergeBlocksDivideConquer(blocks, left, mid);
    HugeInteger right_merged = mergeBlocksDivideConquer(blocks, mid + 1, right);

    return left_merged * right_merged; // 合并左右结果
}
// 分块计算阶乘函数
HugeInteger factorialWithBlocks(int n, int block_size = 500000)
{
    if (n <= 1)
    {
        return HugeInteger(1);
    }

    // 计算块数（向上取整）
    int num_blocks = (n + block_size - 1) / block_size;

    cout << "开始分块计算 " << n << "! (" << num_blocks << " 个块，每块 "
         << block_size << " 个数，使用流式合并)" << endl;

    auto start_total = high_resolution_clock::now();

    // 使用流式合并：边计算边合并，减少内存占用
    HugeInteger result(1);
    vector<HugeInteger> blocks;
    blocks.reserve(num_blocks + 1);

    // 计算并合并每个块
    for (int i = 0; i < num_blocks; ++i)
    {
        int start = i * block_size + 1;
        int end = min((i + 1) * block_size, n);

        auto block_start = high_resolution_clock::now();

        // 计算当前块的乘积
        blocks[i] = HugeInteger::factorialDivideConquer(start, end);

        auto block_end = high_resolution_clock::now();
        auto block_duration = duration_cast<milliseconds>(block_end - block_start).count();
        cout << fixed << setprecision(1)
             << "块 " << (i + 1) << "/" << num_blocks
             << " [计算:" << block_duration << "ms]" << endl;
    }

    cout << "所有块计算完成，开始合并块..." << endl;
    auto merge_start = high_resolution_clock::now();
    result = mergeBlocksDivideConquer(blocks, 0, num_blocks - 1);
    auto merge_end = high_resolution_clock::now();

    auto merge_duration = duration_cast<milliseconds>(merge_end - merge_start).count();
    cout << fixed << setprecision(1)
         << "合并块 "
         << " [计算:" << merge_duration << "ms]" << endl;

    // 显示进度和耗时

    // 可以在这里检查内存使用情况
    // size_t mem_usage = result.estimateMemoryUsage();
    // cout << "当前内存使用: " << mem_usage / 1024 << "KB" << endl;

    auto end_total = high_resolution_clock::now();
    auto total_time = duration_cast<milliseconds>(end_total - start_total).count();

    cout << "\n分块计算完成，总耗时: " << total_time << " ms ("
         << fixed << setprecision(3) << total_time / 1000.0 << " 秒)" << endl;

    return result;
}

ostream &operator<<(ostream &os, const HugeInteger &a)
{
    if (a.digits.empty())
    {
        os << '0';
        return os;
    }

    // 最高位不需要前导零
    os << a.digits.back();

    // 其余位需要填充前导零
    for (int i = (int)a.digits.size() - 2; i >= 0; i--)
    {
        os << setw(BASE_DIGITS) << setfill('0') << a.digits[i];
    }
    return os;
}

int main(int argc, char *argv[])
{
    // 支持可选的分块参数
    if (argc != 2 && argc != 3)
    {
        cerr << "用法: " << argv[0] << " <n> [块大小]" << endl;
        cerr << "示例: " << argv[0] << " 1000" << endl;
        cerr << "示例: " << argv[0] << " 10000000 5000000 (使用分块，每块5百万个数)" << endl;
        cerr << "注意: 如果指定块大小，将使用分块计算和流式合并" << endl;
        return 1;
    }

    int n;
    try
    {
        n = stoi(argv[1]);
    }
    catch (const exception &e)
    {
        cerr << "错误: 参数必须是整数" << endl;
        return 1;
    }

    if (n < 0)
    {
        cerr << "错误: 阶乘仅支持非负整数" << endl;
        return 1;
    }

    try
    {
        auto start = high_resolution_clock::now();
        HugeInteger fact;

        // 根据参数选择计算方式
        if (argc == 2)
        {

            fact = factorialWithBlocks(n);
        }
        else
        {
            int block_size;
            try
            {
                block_size = stoi(argv[2]);
                if (block_size <= 0)
                {
                    cerr << "错误: 块大小必须是正整数" << endl;
                    return 1;
                }

                // 自动调整块大小：如果块大小大于n，则使用n
                if (block_size > n)
                {
                    block_size = n;
                    cout << "注意: 块大小调整为 " << block_size << "（等于n）" << endl;
                }

                fact = factorialWithBlocks(n, block_size);
            }
            catch (const exception &e)
            {
                cerr << "错误: 块大小必须是整数" << endl;
                return 1;
            }
        }

        auto end = high_resolution_clock::now();

        auto duration_ms = duration_cast<milliseconds>(end - start).count();
        auto duration_s = duration_ms / 1000.0;

        // 输出结果（保持原有格式）
        cout << "\n"
             << n << "! = " << endl;
        stringstream ss;
        ss << fact;
        string resultStr = ss.str();

        if (resultStr.length() <= 100)
        {
            cout << resultStr << endl;
        }
        else
        {
            // 只显示前50位和后50位
            cout << resultStr.substr(0, 50) << "..."
                 << resultStr.substr(resultStr.length() - 50) << endl;
        }

        cout << "\n计算耗时: " << duration_ms << " 毫秒 ("
             << fixed << setprecision(3) << duration_s << " 秒)" << endl;

        size_t numChunks = fact.getNumChunks();
        size_t decimalDigits = fact.getDecimalDigits();

        cout << "压位单元: " << numChunks << " 个 (每个" << BASE_DIGITS << "位)" << endl;
        cout << "十进制位数: " << decimalDigits << " 位" << endl;

        if (numChunks > 0)
        {
            double avgUsage = decimalDigits * 100.0 / (numChunks * BASE_DIGITS);
            cout << "存储效率: " << fixed << setprecision(1) << avgUsage << "%" << endl;
        }

        // 估算最终结果的内存使用
        size_t estimated_memory = fact.estimateMemoryUsage();
        cout << "结果内存: " << estimated_memory / 1024 << " KB" << endl;

        // 将完整结果保存到文件
        ofstream resultFile("./test/result/fft_v1.txt");
        if (resultFile.is_open())
        {
            resultFile << resultStr;
            resultFile.close();
            cout << "\n完整结果已保存到文件" << endl;
        }
        else
        {
            cerr << "无法打开文件进行写入" << endl;
        }
    }
    catch (const exception &e)
    {
        cerr << "错误: " << e.what() << endl;
        return 1;
    }

    return 0;
}