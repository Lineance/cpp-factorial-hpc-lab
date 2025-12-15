---
author: LengA, Lensit
---

## 阶乘计算算法分析

## 单线程/多线程二进制分割算法
---
二进制分割法属于**分治**算法，用于计算大整数乘积.对于阶乘，将连续整数序列递归地分成两个大致相等的部分，分别计算后再相乘.

### 数学原理
---
对于阶乘的定义，将其简单分解
$$
n!=\left(\prod_{k=1}^{\left\lfloor n/2 \right\rfloor}{k}\right)\left(\prod_{k=\left\lfloor n/2 \right\rfloor+1}^{n}{k}\right)
$$


为进一步分治，可以定义**部分连积**
$$
P(a,b)=\prod_{k=a}^b k=a\times (a+1)\times (a+2)\times\cdots\times b,(a\leq b)
$$

可以给出递归算法

$$
P(n,m)=
\begin{cases}
n \space,\space\operatorname{if}\space n=m
\\
P(m,\left\lfloor\frac{n+m}{2}\right\rfloor)\times
P(\left\lfloor\frac{n+m}{2}\right\rfloor+1,m)\space,\operatorname{if}\space n\neq m
\end{cases}
$$

### 算法流程
---
#### **单线程（`factorial.cpp`）** ：
核心递归函数
```C++
// 计算范围 (n, m]，即 n! / m!
void factorial_binary_splitting(mpz_t result, unsigned long n, unsigned long m)
```
对应的就是
$$
F(n,m)=\frac{n!}{m!}=P(m+1,n)\space(=\prod_{k=m+1}^n k)
$$
算法流程中，通过`switch`处理了如下的基本情况  
1. $n-m=0$  
返回$1$，$F(n,m)=1$；
1. $n-m=1$  
返回$n$，$F(n,n-1)=n$；  
1. $n-m=2$  
返回$n(n-1)$，$F(n,n-2)=n(n-1)$  
1. $n-m=3$  
返回$n(n-1)(n-2)$，$F(n,n-3)=n(n-1)(n-2)$  

下面的递归分割，计算中点
$$
\operatorname{mid}=m+\left\lfloor\frac{n-m}{2}\right\rfloor
$$
递归计算
$$
H=F(n,\operatorname{mid})=\prod_{k=\operatorname{mid}+1}^n k
$$
$$
L=F(\operatorname{mid},m)=\prod_{k=m+1}^{\operatorname{mid}}k
$$
$$
F(n,m)=H\times L
$$
这一操作在
```C++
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
```
中处理.

#### 多线程优化
---
在多线程版本`factorial_thread.cpp`中，首先作了**并行优化**
```C++
#pragma omp task shared(high) firstprivate(n, mid, depth) if (diff > 500000)
{
    factorial_binary_splitting_enhanced(high, n, mid, progress, depth + 1);
}
```
这一优化将$H$和$L$的计算分配给$\operatorname{Thread 1}$和$\operatorname{Thread 2}$双线程进行.长度$\leq 1000$时，**直接循环计算**
```C++
if (diff <= 1000) {
    mpz_set_ui(result, 1);
    for (unsigned long i = m + 1; i <= n; ++i) {
        mpz_mul_ui(result, result, i);
    }
    return;
}
```
同时通过
```C++
if (diff > 500000)
```
进行**动态阈值控制**，避免创建过多进程造成的额外开销堆积.

### 复杂度分析
---
计算$P(1,n)$的复杂度为$T(n)$，则显然地
$$
T(n)=2T\left(\frac{n}{2}\right)+O(\operatorname{Mul}(n))
$$
其中$\operatorname{Mul}(n)$对应两大小为$n/2$位数的整数乘法复杂度.
譬如如果使用$\text{Karatsuba}$乘法，递推得到复杂度为
$$
T(n)=O(n^{\log_2 3}\log n)
$$
如果使用$\text{FFT}$乘法，则复杂度为
$$
T(n)=O(n\log^2 n)
$$
显著地小于常规乘法$O(n^2)$.该分割算法通过分治策略，利用大数乘法的高效实现，显著提高了大数阶乘的计算效率.多线程版本进一步利用现代多核处理器的并行能力，可以处理极大的阶乘计算.


## $\text{PrimeSwing}$算法
---
阶乘的$\text{PrimeSwing}$算法是目前工程中速度最快的算法之一.由$\text{Peter Luschny}$于$2008$年提出.核心思想在于阶乘$n!$的**递归分解**，按幂次降低复杂度.基于$\text{FFT}$（快速傅里叶变换）或$\text{NTT}$（数论变换）的大整数乘法，可以有效加速阶乘运算，在$\text{OpenMP}$并行等优化下，效率超过了传统的单线程/多线程二进制分治法.核心递归的复杂度为$O(n\log^2 n)$，而分治法约为$O(n^{1.59})$.  

算法对应`.cpp`文件为`primeswing_fixed.cpp`，预生成小数的$\text{Swing}$表文件为`generate_swing_table.cpp`.   
核心框架结构如下：    

1. **执行质数筛(`sieve_primes`)**:`OpenMP`并行埃拉托斯特尼筛法  ；
2. **$\text{Swing}$计算(`swing`)**：并行质数幂次计算  ；
3. **递归阶乘(`rec_factorial`)**：按照分治策略  ；
4. **主算法类(`FactorialPrimeSwingOptimized`)**
  
### 数学原理——引理
---
首先给出三个引理.  
**引理一（$\text{Legendre}$公式）**：  

对于正整数$n!$的质因数分解，质数$p$的指数$v_p(n!)$可以写为
$$
v_p(n!)=\sum_{k\geq 1}\left\lfloor\frac{n}{p^k}\right\rfloor
$$
此定理为数论中重要结论，此处**不作证明**.
  
**引理二（$2$-指数公式）**：  
$$
v_2(n!)=n-\operatorname{Popcount}(n)
$$
其中$\operatorname{Popcount}(n)$为$n$在二进制下各位中$1$的个数.  

<details>

**证明**：
由$\text{Legendre}$公式  
$$
v_2(n!)=\sum_{k\geq 1}\left\lfloor\frac{n}{2^k}\right\rfloor
$$
不妨设$a_i$表示$n$在二进制下第$i$位的数值，即
$$
n=\sum_{j=0}^{N}a_j 2^j
$$
则代入$\text{Legendre}$公式得
$$
v_2(n!)=\sum_{k\in N^*}{\frac{n}{p^k}}=
\sum_{i=1}^N\sum_{j=i}^N a_j 2^{j-i}=\sum_{i=1}^N a_j\sum_{j=i}^N 2^{j-i}
$$
$$
=\sum_{j=1}^N{a_j(2^j-1)}=n-\operatorname{Popcount}(n)
$$
引理得证.  

</details>

**引理三(奇素数的指数递归关系)** ：
$$
v_p(n!)-2v_p(m!)=\sum_k{\left[
\left\lfloor
\frac{n}{p^k}
\right\rfloor
\in \mathrm{Odd}
\right]}
$$
其中$m=\lfloor n/2\rfloor$，$[p]$为$\text{Lverson}$括号，$p=\text{True}$时为$1$，反之为$0$.  
 

<details>

**证明**：
由$\text{Legendre}$公式得 
$$
v_p(n!)-2v_p(m!)=\sum_k{\left(
\left\lfloor\frac{n}{p^k}\right\rfloor
-2\left\lfloor\frac{m}{p^k}\right\rfloor\right)}
$$
对于所有$k$，令$\varepsilon_k=\lfloor n/p^k\rfloor$.因为$p$为奇数，所以简单讨论易得$\lfloor m/p^k\rfloor=\lfloor \varepsilon_k/2\rfloor$，代回上式得
$$
\left\lfloor\frac{n}{p^k}\right\rfloor
-2\left\lfloor\frac{m}{p^k}\right\rfloor=\varepsilon_k-2\left\lfloor \frac{\varepsilon_k}{2} \right\rfloor=\left[\varepsilon_k \in\operatorname{Odd}\right]
$$
$[\cdot]$是$\text{Lverson}$括号.所以原式化为
$$
v_p(n!)-2v_p(m!)=\sum_k{\left[
\varepsilon_k
\in \mathrm{Odd}
\right]}
$$
$$=\sum_k{\left[
\left\lfloor
\frac{n}{p^k}
\right\rfloor
\in \mathrm{Odd}
\right]}
$$
引理得证.  

</details>

### 数学原理
---
首先给出算法的核心函数
**$\text{Swing}$数**
的定义.  
**$\text{Swing}$数定义**：  
对于正整数$n$，其$\text{Swing}$数定义为
$$
S(n)=\prod_{3\leq p\leq n
}p^{\operatorname{e}(p,n)};\operatorname{e}(p,n)=v_p(n!)-2v_p(m!)
$$
其中$p$为质数. 此处应当声明的是，$p=2$不算在乘积内，即$S(n)$是奇数，所以$v_2(S(n))=0$.

下面给出算法的中心定理.

**主定理（$\text{PrimeSwing}$递归分解公式）**：  
$$
\operatorname{odd}(n!)=\operatorname{odd}(m!)^2\cdot S(n)
$$
其中$\operatorname{odd}(a)$表示$a$的奇数部分，即
$$
\operatorname{odd}(a)=\frac{a}{2^{v_2(a)}}
$$

<details>

**证明** ：

尝试比较两边的质因数次数.考虑任意奇质数$p$，  
左侧$v_p(\operatorname{odd}(n!))=v_p(n!)$，右侧
$$
v_p(\operatorname{odd}(m!)^2\cdot S(n))=2v_p(\operatorname{odd}(m!))+\operatorname{e}(p,n)=2v_p(m!)+\operatorname{e}(p,n)
$$
由引理三，$\operatorname{e}(p,n)=v_p(n!)-2v_p(m!)$，所以
$$
v_p(\operatorname{odd}(m!)^2\cdot S(n))=2v_p(m!)+v_p(n!)-2v_p(m!)=v_p(n!)
$$
而若$p=2$，左边$e_2(\operatorname{odd}(n!))=0$，右边的$\operatorname{odd}(m!)$和$S(n)$都是奇数，所以$e_2(\operatorname{odd}(m!)^2\cdot S(n))=0$.  
左右指数始终相同，因此定理得证.  

</details>

**定理推论（阶乘公式）**：  
$$
n!=\operatorname{odd}(m!)^2\cdot S(n) \cdot 2^{n-\operatorname{Popcount}(n)}
$$


<details>

 **证明** ：

显然地，有
$$
n!=\operatorname{odd}(n!)\cdot 2^{e_2(n!)}
$$
分别代入主定理和引理二
$$
\operatorname{odd}(n!)=\operatorname{odd}(m!)^2\cdot S(n)\space,\space v_2(n!)=n-\operatorname{Popcount}(n)
$$
得到
$$
n!=\operatorname{odd}(m!)^2\cdot S(n) \cdot 2^{n-\operatorname{Popcount}(n)}
$$
推论得证.

</details>

### 算法流程
---
首先当$n$较小时，可以直接计算$n!$.若$n$较大，则按照$\text{PrimeSwing}$递归计算.流程如下  
1. 递归地计算$A=\operatorname{odd}(m!)$
2. 计算$S(n)$
3. 计算$\operatorname{odd}(n!)=A^2\cdot S(n)$
4. 给出结果$n!=\operatorname{odd}(n)\cdot 2^{n-\operatorname{Popcount}(n)}$

关于$S(n)$的计算，也需要进行讨论.对于任意的奇质数$p(\leq n)$，要计算指数$\operatorname{e}(p,n)$.根据引理三，可以作两种等价  
1. $\operatorname{e}(p,n)=v_p(n!)-2v_p(m!)$，通过两次循环计算；
2. $\operatorname{e}(p,n)=\sum_k{\left[
\left\lfloor
n/p^k
\right\rfloor
\in \mathrm{Odd}
\right]}$
，通过一次循环计算.  

需要注意的是，$p=2$不应参加计算.  

### 算法细节
---
首先是质数表的生成，按照埃氏筛法进行.在`generate_swing_table.cpp`中进行
```C++
std::vector<unsigned long> sieve_primes(unsigned long n)
{
    if (n < 2)
        return {};
    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;
    unsigned long sqrt_n = static_cast<unsigned long>(std::sqrt(n));
    for (unsigned long i = 2; i <= sqrt_n; ++i)
    {
        if (is_prime[i])
        {
            for (unsigned long j = i * i; j <= n; j += i)
            {
                is_prime[j] = false;
            }
        }
    }
    //下为质数的收集与存储
    std::vector<unsigned long> primes;
    for (unsigned long i = 2; i <= n; ++i)
    {
        if (is_prime[i])
            primes.push_back(i);
    }
    return primes;
}
```
同时在`primeswing_fixed.cpp`中以类似方式实现.
```C++
std::vector<unsigned long> sieve_primes(unsigned long n)
{
    if (n < 2)
        return {};
    std::vector<bool> is_prime(n + 1, true);
    is_prime[0] = is_prime[1] = false;
    // 修复：OpenMP要求循环条件为简单比较，预计算sqrt
    unsigned long sqrt_n = static_cast<unsigned long>(std::sqrt(n));
#pragma omp parallel for schedule(dynamic)
    for (unsigned long i = 2; i <= sqrt_n; ++i)
    { //符合OpenMP规范
        if (is_prime[i])
        {
            for (unsigned long j = i * i; j <= n; j += i)
            {
                is_prime[j] = false;
            }
        }
    }
    // 收集素数（非并行，内存操作密集）
    std::vector<unsigned long> primes;
    primes.reserve(n / log(n));
    for (unsigned long i = 2; i <= n; ++i)
    {
        if (is_prime[i])
            primes.push_back(i);
    }
    return primes;
}
```
关键差异在于，`primeswing_fixed.cpp`中，为提升效率使用$\text{OpenMP}$并行标记合数.  
下面是核心之一$\text{Swing}$数的生成.在`primeswing_fixed.cpp`与预制表中采取了类似的算法，这里截取后者的代码，前者只需在此基础上进行并行优化.
```C++
void swing(mpz_t result, unsigned long n, const std::vector<unsigned long> &primes){
    if (n == 0 || n == 1 || n == 2){
        mpz_set_ui(result, 1);
        return;
    }
    mpz_set_ui(result, 1);
    for (unsigned long p : primes){
        if (p > n)
            break;
        // 计算指数 e = v_p(n!) - 2*v_p((n/2)!)
        long exponent = 0;
        unsigned long temp = n;
        while (temp > 0){
            temp /= p;
            exponent += temp;
        }
        temp = n / 2;
        while (temp > 0){
            temp /= p;
            exponent -= 2 * temp;
        }
        // Swing数调整：奇数项需要额外一次
        for (unsigned long q = p; q <= n; q *= p){
            if ((n / q) % 2 == 1)
                exponent++;
        }
        if (exponent > 0){
            mpz_t pow_val;
            mpz_init(pow_val);
            mpz_ui_pow_ui(pow_val, p, exponent);
            mpz_mul(result, result, pow_val);
            mpz_clear(pow_val);
        }
    }
}
```
此处通过
```C++
exponent += temp;
```
实现了$\text{Legendre}$公式的计算
$$v_p(n!) = \sum_{k=1}^\infty \lfloor n/p^k \rfloor$$
```C++
if ((n / q) % 2 == 1)
                exponent++;
```
的判断则实现了
$$
\begin{align*}
 &\text{If} \space \left\lfloor \frac{n}{p^k} \right\rfloor
\space \operatorname{mod} \space 2\space =1 \\
&\text{Then} \space \operatorname{e(p,n)}\rightarrow \operatorname{{e}(p,n)}+1
\end{align*}
$$
的奇偶性检查.  
随后是递归框架的实现，体现在`primeswing_fixed.cpp`中：
```C++
void rec_factorial(mpz_t result, unsigned long n)
    {
        if (n < 2)
        {
            mpz_set_ui(result, 1);
            return;
        }

        mpz_t rec_half;
        mpz_init(rec_half);
        rec_factorial(rec_half, n / 2);

        mpz_t swing_val;
        mpz_init(swing_val);
        swing(swing_val, n, primes);

        mpz_mul(result, rec_half, rec_half);
        mpz_mul(result, result, swing_val);

        mpz_clear(rec_half);
        mpz_clear(swing_val);
    }
```
这是核心的递归架构，作为主算法类的`private`成员函数.采取了
```C++
rec_factorial(rec_half, n / 2);
swing(swing_val, n, primes);
```
的分治策略反复获取$\text{Swing}$数，将复杂度下降.通过乘法合并实现了
$$
S(n)(\left\lfloor \frac{n}{2} \right\rfloor!)^2 (\rightarrow \times 2^{n-\operatorname{Popcount}(n)}\rightarrow n!)
$$
最后是主算法类，见于`primeswing_fixed.cpp`
```C++
class FactorialPrimeSwingOptimized
{
private:
    std::vector<unsigned long> primes;

public:
    FactorialPrimeSwingOptimized(unsigned long max_n)
    {
        primes = sieve_primes(max_n);
        std::cout << "[PrimeSwing] 质数表大小: " << primes.size() << std::endl;
    }

    void factorial(mpz_t result, unsigned long n)
    {
        if (n < 20)
        {
            mpz_set_ui(result, 1);
            for (unsigned long i = 2; i <= n; ++i)
            {
                mpz_mul_ui(result, result, i);
            }
            return;
        }   
    #pragma omp parallel
            {
    #pragma omp single
                {
                    rec_factorial(result, n);
                }
            }

            unsigned long shift = n - __builtin_popcountll(n);
            mpz_mul_2exp(result, result, shift);
        }
};
```
进行最后的$n!$计算，即
$$
n!=S(n)\operatorname{odd}\left(\left\lfloor\frac{n}{2}\right\rfloor!\right)^2\cdot 2^{n-\operatorname{Popcount}(n)}
$$
并给出了最终的`factorial`入口，做了并行递归计算和最终幂次调整.  

### 复杂度分析
---
埃氏筛：$O(n \log \log n)$  
$\text{Swing}$数计算：$O(\pi(n)\log n)$  
递归结构（复杂度仅计算深度）：$O(\log n)$  
因此在最坏情况下，总复杂度为
$$
O(n \log^2 n \log \log n)
$$

### Appendix

使用从零开始实现的版本:


使用GMP乘法:
+ [split_recursive](../src/GMP/factorial_split_recursive.cpp)
+ [split_recursive_thread](../src/GMP/factorial_split_recursive_thread.cpp)
+ [prime_swing](../src/GMP/factorial_prime_swing.cpp)

#### Misc
+ 来看看2004年的比赛，http://www.luschny.de/math/factorial/conclusions.html
+ 同样的，本篇主要思路来源 http://www.luschny.de/math/factorial/FastFactorialFunctions.htm 里面也有一些其他方法
+ 参考 https://www.hvks.com/Numerical/Downloads/HVE%20Fast%20Factorial%20in%20arbitrary%20precision.pdf