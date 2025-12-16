---
author: [作者姓名]
date: [报告日期]
title: 基于FFT的大整数阶乘计算算法报告
---

## 摘要
本文档详细阐述了基于快速傅里叶变换（FFT）的大整数阶乘计算算法。通过将大整数乘法转化为卷积运算并利用FFT加速，结合分块策略和并行优化，实现了高效的阶乘计算。算法采用压位表示法存储大整数，结合分治合并策略，在保持内存效率的同时显著提升计算性能。

## 1. 算法概述

### 1.1 核心思想
利用FFT将大整数乘法的时间复杂度从$O(n^2)$降低到$O(n \log n)$，通过分块策略控制内存使用，结合并行计算充分利用现代多核处理器。

### 1.2 算法优势
1. **高效乘法**: FFT将大整数乘法转化为卷积运算
2. **内存优化**: 分块策略控制内存峰值
3. **并行友好**: 独立块计算天然适合并行化
4. **进度可控**: 分块提供清晰的进度跟踪

## 2. 数学原理

### 2.1 FFT与大整数乘法
大整数乘法本质是多项式卷积。设有两个大整数：
$$
A = \sum_{i=0}^{n-1} a_i \cdot B^i, \quad B = \sum_{i=0}^{m-1} b_i \cdot B^i
$$
其中$B$是基（本实现中$B=10^9$）。

乘积$C = A \times B$可表示为：
$$
C_k = \sum_{i+j=k} a_i b_j
$$

通过FFT将卷积运算从时域转换到频域：
1. 计算$a_i$和$b_i$的FFT：$A(\omega) = \text{FFT}(a)$, $B(\omega) = \text{FFT}(b)$
2. 频域相乘：$C(\omega) = A(\omega) \times B(\omega)$
3. 逆FFT得到卷积结果：$c = \text{IFFT}(C(\omega))$

### 2.2 三次变两次优化
标准FFT乘法需要两次FFT和一次IFFT（三次变换）。采用"三次变两次"优化：
1. 将两个实数序列编码到一个复数序列：$P_i = a_i + i \cdot b_i$
2. 计算$P$的FFT：$P(\omega) = \text{FFT}(P)$
3. 计算$P(\omega)^2$，其虚部包含卷积结果：
   $$(a+bi)^2 = (a^2-b^2) + 2ab \cdot i$$
4. 对结果进行IFFT并提取虚部的一半

复杂度从$3n\log n$降低到$2n\log n$。

### 2.3 阶乘的递归分解
阶乘计算采用分治策略：
$$
n! = P(1, n) = P(1, \lfloor n/2 \rfloor) \times P(\lfloor n/2 \rfloor + 1, n)
$$
其中$P(a,b) = a \times (a+1) \times \cdots \times b$。

递归深度为$O(\log n)$，每层需要大整数乘法。

## 3. 算法实现

### 3.1 数据结构设计

#### 3.1.1 压位表示法
```cpp
class HugeInteger {
private:
    vector<long long> digits;  // 每个元素存储0~BASE-1
    static const long long BASE = 1000000000;  // 10^9
    static const int BASE_DIGITS = 9;
};