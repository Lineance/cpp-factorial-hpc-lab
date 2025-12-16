// fft实现阶乘（带文件保存功能）.cpp : 此文件包含 "main" 函数。程序执行将在此处开始并结束。
//

#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <complex>
#include <chrono>
#include <iomanip>
#include <sstream>
#include <fstream> // 添加文件流支持
using namespace std;
using namespace chrono;

int N = 30005;
using Complex = complex<double>;
const double PI = acos(-1.0);

vector<int> getRevArray(int limit)
{
    int k = 0;
    while ((1 << k) < limit)
        k++;
    vector<int> rev(limit);
    rev[0] = 0;
    for (int i = 1; i < limit; i++)
    {
        rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << (k - 1));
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
    vector<int> digits;

public:
    HugeInteger(long num = 0)
    {
        if (num == 0)
        {
            digits.push_back(0);
        }
        else
        {
            while (num > 0)
            {
                digits.push_back(num % 10);
                num /= 10;
            }
        }
    }

    HugeInteger(const string &num)
    {
        for (int i = num.length() - 1; i >= 0; i--)
        {
            if (isdigit(num[i]))
            {
                digits.push_back(num[i] - '0');
            }
        }
        while (digits.size() > 1 && digits.back() == 0)
        {
            digits.pop_back();
        }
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

        vector<Complex> A(limit, Complex(0, 0));
        vector<Complex> B(limit, Complex(0, 0));

        for (size_t i = 0; i < digits.size(); i++)
        {
            A[i] = Complex(digits[i], 0);
        }
        for (size_t i = 0; i < next.digits.size(); i++)
        {
            B[i] = Complex(next.digits[i], 0);
        }

        fft(A, limit, 1);
        fft(B, limit, 1);

        for (int i = 0; i < limit; i++)
        {
            A[i] = A[i] * B[i];
        }

        fft(A, limit, -1);

        HugeInteger result;
        result.digits.resize(limit + 1);

        for (int i = 0; i < limit; i++)
        {
            result.digits[i] = int(A[i].real() + 0.5);
        }

        for (int i = 0; i < limit; i++)
        {
            if (result.digits[i] >= 10)
            {
                result.digits[i + 1] += result.digits[i] / 10;
                result.digits[i] %= 10;
            }
        }

        while (result.digits.size() > 1 && result.digits.back() == 0)
        {
            result.digits.pop_back();
        }

        return result;
    }

    // 添加获取数字字符串的方法，便于保存到文件
    string toString() const
    {
        if (digits.empty())
        {
            return "0";
        }
        stringstream ss;
        for (int i = digits.size() - 1; i >= 0; i--)
        {
            ss << digits[i];
        }
        return ss.str();
    }
};

ostream &operator<<(ostream &os, const HugeInteger &a)
{
    if (a.digits.empty())
    {
        os << '0';
        return os;
    }
    for (int i = a.digits.size() - 1; i >= 0; i--)
    {
        os << a.digits[i];
    }
    return os;
}

// 计算n的阶乘，返回HugeInteger类型结果（基于FFT乘法）
HugeInteger factorial(int n)
{
    if (n < 0)
    {
        throw invalid_argument("阶乘仅支持非负整数");
    }

    HugeInteger result(1);
    for (int i = 2; i <= n; ++i)
    {
        result = result * HugeInteger(i);
    }
    return result;
}

// 添加保存结果到文件的函数
void saveResultToFile(const string &filename, int n, const HugeInteger &fact, long long duration_ms)
{
    ofstream outfile(filename);
    if (!outfile)
    {
        cerr << "错误: 无法创建文件 " << filename << endl;
        return;
    }

    outfile << fact.toString();
    outfile.close();

    cout << "结果已保存到文件: " << filename << endl;
}

int main(int argc, char *argv[])
{
    // 修改参数检查，支持可选的输出文件名
    if (argc < 2 || argc > 3)
    {
        cerr << "用法: " << argv[0] << " <n> [输出文件名]" << endl;
        cerr << "示例: " << argv[0] << " 1000" << endl;
        cerr << "示例: " << argv[0] << " 1000 result.txt" << endl;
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

        HugeInteger fact = factorial(n);

        auto end = high_resolution_clock::now();
        auto duration_ms = duration_cast<milliseconds>(end - start).count();

        // 控制台输出
        cout << n << "!" << endl;
        cout << "计算耗时: " << duration_ms << " 毫秒" << endl;

        // 如果提供了文件名，则保存到文件
        string filename = "./test/result/fft_basic.txt";
        saveResultToFile(filename, n, fact, duration_ms);
    }
    catch (const invalid_argument &e)
    {
        cout << "错误: " << e.what() << endl;
    }

    return 0;
}