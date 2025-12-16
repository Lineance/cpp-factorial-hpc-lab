---
author: pieceofcorn, Lensit
---

## GMP直接实现

### 简要

使用GMP自带函数mpz_fac_ui进行阶乘计算。

mpz - Multi-Precision Integer，fac - Factorial，ui - Unsigned Integer

主要参考GMP6.3.0源代码和官方Document

+ 源码：factor.cpp（UTF-8）
+ 依赖：g++ + libgmp-dev(linux)
+ 编译：`g++ factorial.cpp -o factorial -lgmp`
+ 运行：`./factorial <n>`
+ 结果：屏幕简版 + 同级 factorial_result.txt 全文
+ 内存/耗时：代码里已插 get_peak_rss_kb() 与 chrono，直接看输出。


### mpz_fac_ui分析

#### 1 总体流程
| 步骤 | 描述 |
|---|---|
| ① 奇偶分离 | 只计算 **奇部**（odd part），2 的幂次单独用移位处理 |
| ② 规模判断 | `n < 阈值` ⇒ “小 n 算法”；否则 ⇒ “大 n 算法” |
| ③ 二进制分割 | 两条路径最终都把“大量小因子”做成 **二进制分割** 乘积 |
| ④ 补偿 2 的幂 | 根据 `popcount(n//2)` 算出缺失的 2ᵏ，一次性左移补回 |


#### 2 小 n 算法（fac_small）
- **源码**：`mpz/fac_ui.c` → `fac_small()`
- **阈值**：编译期可调，默认约 30～128（随 limb 尺寸变化）
- **公式**：
  ```
  oddPart(n!) = ∏_{i=1..n, i odd} i  ×  oddPart((n//2)!)
  ```
- **实现技巧**：
  - 非递归，用循环把“奇数列表”一次性攒到栈数组
  - 列表长度 ≤ n/2，元素都 < 2^BITS_PER_LONG
  - 调用 `fac_prod()` 做二进制分割乘积


#### 3 大 n 算法（fac_large）
- **源码**：`mpz/fac_ui.c` → `fac_large()` → `msf()`
- **关键公式**（Peter Luschny）：
  ```
  msf(n) = n! / [ (n//2)!^2 · 2^k ]   （奇数）
  ```
  其中 `k = popcount(n//2)`，保证分母把 2 的因子全部抽干。
- **素数筛**：
  - 筛到 n，只对 **奇素数 p** 计算指数
  - 指数公式：
    ```
    L(p,n) = Σ_{i≥1} ⌊n/p^i⌋ mod 2
    ```
    即 Legendre 公式取模 2，相当于判断 p 在 msf(n) 里“出现奇数次还是偶数次”。
- **递归流程**：
  ```
  oddPart(n!) = oddPart(n//2)!^2  ×  msf(n)
  ```
  递归深度 ≈ log₂n，叶子落到“小 n 算法”。


#### 4 二进制分割（fac_prod）
- **入口**：`fac_prod(uv_t *vec, long n)`  
  `vec` 里是“机器字长小因子”，`n` 是元素个数。
- **伪代码**：
  ```c
  if (n ≤ MUL_THRESHOLD)          // 很小就直接连乘
      return basecase_mul(vec, n);
  mid = n >> 1;
  left  = fac_prod(vec, mid);
  right = fac_prod(vec + mid, n - mid);
  return left * right;            // 大数乘法，自动选 Karatsuba/Toom/FFT
  ```
- **复杂度**：
  - 乘法次数 O(n) → O(log n)
  - 最大操作数尺寸呈指数下降，**顶层一次超大乘法**占主要工时
  - 允许 GMP 的 **Karatsuba / Toom-3 / FFT** 路径被触发


#### 5 移位补偿
- **2 的幂总数**：
  ```
  v_2(n!) = n - popcount(n)          （Legendre 另一种写法）
  ```
- **当前已含**：
  ```
  v_2([n//2]!^2) = 2·(n//2 - popcount(n//2))
  ```
- **尚缺**：
  ```
  Δ = v_2(n!) - v_2([n//2]!^2) = popcount(n//2)
  ```
  因此只需最后把奇部左移 `popcount(n//2)` 位即可。



### mpz_mul分析

先把操作数切成“ limb ”（通常 64 bit），然后按尺寸区间逐级挑算法。  
整个流程在 `mpn` 层完成，上层 `mpz_mul`、`mpq_mul`、`mpf_mul` 只是封装。

#### 1  limb 层分支顺序 
（数字 =  limb 数，即 `an * bn`）

| 区间 | 算法 | 缩写 | 复杂度 | 备注 |
|---|---|---|---|---|
| 1×1 | 单 limb 汇编 | `mul_1` | $O(1)$ | 在 `mpn/x86_64/mul_1.asm` 等 |
| 2×2 … 8×8 | 朴素竖式 | `basecase` | $O(n²)$ | 手写汇编，循环展开 |
| 9×9 … ~30×30 | 3-way Toom-2.5 | `toom22` | $O(n^2.2)$ | 分 3 段，5 次乘法 |
| ~30 … ~120 | Toom-3 | `toom33` | $O(n^1.46)$ | 分 5 段，9 次乘法 |
| ~120 … ~600 | Toom-4 / Toom-6 | `toom44` / `toom66` | $O(n^1.40)$ | 段数继续增加 |
| ≥ ~600 且满足 FFT 阈值 | Schönhage–Strassen FFT | `fft` | $O(n log n log log n)$ | 模 2^ω+1，位打包 |
| ≥ 超大阈值（万 limb 级） | Nussbauder 分圆卷积 | `crt` | $O(n log n)$ | 纯整数 FFT，避免浮点 |

> 阈值随 CPU、缓存、字长变化，运行时可自动调优（`tuneup`）。


#### 2 具体算法

##### 2.1 Basecase
- 手写汇编，一次外循环乘一行，累加到部分积
- 对于2×2…8×8 有完全展开版本，无循环分支
- 时间复杂度O(n²)，但常数极小，在 limb ≤ 20 时最快
- 有时通过查表获取

##### 2.2 Karatsuba（二分）
- 阈值以下不用，因为 Toom 系列算法常数更小
- 代码仍在，供 `mpn_sqr` 等地方调用

##### 2.3 Toom-Cook 系列
- 通用框架：`mpn_toomMN_mul`（$M, N = 2…8$）
- 切 limb → 插值 → 点乘 → 插值逆变换
- 点乘**递归调用下层算法，形成分治链
- 平衡输入用 `toomNN`，不平衡用 `toomMN`（如 3×5）

##### 2.4 FFT（Schönhage–Strassen）
- 模 $2^ω + 1$（ω 通常 64×2^k）
- 位打包，1 个 limb 存 32~60 bit 数据，防止溢出
- 三层 FFT：
  1. 正变换（位反转 + 蝴蝶）
  2. 分量乘（调用 `mpn_mullo` 或递归 FFT）
  3. 逆变换 + 正规化

##### 2.5 Nussbauder / 分圆卷积（CRT）
- 纯整数，避免复数浮点
- 模链：选多个 64 bit 素数 $p_i$，满足 $p_i ≡ 1 (mod 2L)$
  先做小模乘 FFT，再用中国剩余定理拼回
- 阈值比 FFT 更高，但当数据量足够大时更快

#### 3 分治调用链（示例）
```bash
mpz_mul(n=10000)
└─ mpn_mul(an=10000, bn=10000)
   ├─ 若 an≈bn ≥ FFT_THRESHOLD → mpn_fft_mul
   │   ├─ 位打包
   │   ├─ 三层 FFT（蝴蝶）
   │   └─ 分量乘 → 递归 mpn_mul（小尺寸）
   └─ 否则 → mpn_toom44_mul
       ├─ 5 段插值
       ├─ 9 次点乘 → 递归 mpn_mul（更小）
       └─ 插值逆变换
```
每层“点乘”都可能是 更小的 Toom、Karatsuba 或 Basecase，形成 自适应树。


#### 4 源码示例
```bash
gmp-6.3.0/mpn/
├── generic/mul.c          # 总 dispatcher
├── generic/toom*.c        # Toom-Cook 全家桶
├── generic/mul_fft.c      # Schönhage-Strassen
├── generic/mul_crt.c      # Nussbauder / CRT
└── x86_64/mul_basecase.asm  # 手写竖式
```

### 分析和总结
+ 

### 参考

### MISC
+ Flint 的 fmpz_fac_ui 实在是太智慧了，小质数查表，大质数调用GMP，亏我特意去找源代码
+ GMP理论上存在很多魔改空间，但是笔者能力不足
+ 原来OPENMP在创建线程的时候会自动有一小部分cpu消耗，实则没有真正多线程

