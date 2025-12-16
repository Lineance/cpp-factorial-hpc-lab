// （添加并行）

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

const long long BASE = 1000000000; // 压位基数 10^9
const int BASE_DIGITS = 9;         // 每个元素9位十进制数

using Complex = complex<double>;
const double PI = acos(-1.0);

// 反转数组计算（可缓存优化）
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

        // 收集FFT结果
        for (int i = 0; i < limit; i++)
        {
            result.digits[i] = (long long)(A[i].real() + 0.5);
        }

        // 批量处理进位（比逐位处理更快）
        result.normalize();

        return result;
    }

    // 分治法计算阶乘（可选优化）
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
};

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

// 计算n的阶乘，支持分治优化
HugeInteger factorial(int n)
{
    if (n < 0)
    {
        throw invalid_argument("阶乘仅支持非负整数");
    }

    if (n <= 1)
    {
        return HugeInteger(1);
    }

     return HugeInteger::factorialDivideConquer(1, n);
    
    
}

int main(int argc, char* argv[]) {
    if (argc != 2) {
        cerr << "用法: " << argv[0] << " <n>" << endl;
        cerr << "示例: " << argv[0] << " 1000" << endl;
        return 1;
    }
    
    int n;
    try {
        n = stoi(argv[1]);
    } catch (const exception& e) {
        cerr << "错误: 参数必须是整数" << endl;
        return 1;
    }
    
    if (n < 0) {
        cerr << "错误: 阶乘仅支持非负整数" << endl;
        return 1;
    }

    try {
        auto start = high_resolution_clock::now();
        HugeInteger fact = factorial(n);
        auto end = high_resolution_clock::now();

        auto duration_ms = duration_cast<milliseconds>(end - start).count();
        auto duration_s = duration_ms / 1000.0;

        cout << n << "! = " << endl;
        stringstream ss;
        ss << fact;
        string resultStr = ss.str();

        if (resultStr.length() <= 100) {
            cout << resultStr << endl;
        } else {
            cout << resultStr.substr(0, 50) << "..." 
                 << resultStr.substr(resultStr.length() - 50) << endl;
        }

        cout << "\n计算耗时: " << duration_ms << " 毫秒 (" 
             << fixed << setprecision(3) << duration_s << " 秒)" << endl;

        size_t numChunks = fact.getNumChunks();
        size_t decimalDigits = fact.getDecimalDigits();

        cout << "压位单元: " << numChunks << " 个 (每个" << BASE_DIGITS << "位)" << endl;
        cout << "十进制位数: " << decimalDigits << " 位" << endl;

        if (numChunks > 0) {
            double avgUsage = decimalDigits * 100.0 / (numChunks * BASE_DIGITS);
            cout << "存储效率: " << fixed << setprecision(1) << avgUsage << "%" << endl;
        }
    } catch (const exception& e) {
        cerr << "错误: " << e.what() << endl;
        return 1;
    }

    return 0;
}