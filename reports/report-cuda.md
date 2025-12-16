---
author: Lensit
---

## Cuda for factorial

### 简要

for survey and background part [^1]，参考有xmp, CAMPARY等大数计算库，经过调研后选选用较新的CGBN[^2]方案。但是其实CGBN也是56年前的支持库，缺乏持续维护。

受制于其32K位固有约束及笔者GPU硬件规格，且CGBN在计算阶乘时有位数限制，当前运行效率尚不及CPU平台的GMP。

然而，得益于其优良的并行化能力，在显存充足的大规模计算场景下，CGBN具备潜在性能优势。该推论获[^1]中表III（4096×4096位乘法对比）数据支持。

基于algorithm part的PrimeSwing算法进行修改，

### 架构

#### 核心计算流程

1. CPU预处理: 质数表生成，质因数分解

```bash
输入: n = 10000
  │
  ├─→ 质数筛法 ──→  primes = [2,3,5,7,...,9973] (1229个)
  │
  └─→ 质因数分解 ─→ exponents = [int exp2, exp3, ...]
                    (例: 10000! 中 2的指数 = 9995)
```

2. GPU并行计算：质因数幂运算

```bash
数据: 1229个(prime, exponent)对
  │
  ├─→ 内存分配 (cudaMalloc) 
  ├─→ H2D传输 (cudaMemcpy) 
  │
  └─→ 启动CUDA核函数
      kernel_factorial<<<blocks, TPB>>>
        ├─ 每个实例处理一个质数
        ├─ 使用CGBN Montgomery乘法
        └─ 计算 p^exponent mod 2^bits
```

3. CPU后处理：合并结果

```bash
输入: GPU返回的 p_i^e_i 结果数组
  │
  └─→ GMP大整数乘法 ──→ result = ∏ p_i^e_i = n!
```

#### GPU核函数架构
```bash
┌──────────────────────────────────────────┐
│  GPU Device (RTX 2050)                   │
│  ┌─────────────────────────────────────┐ │
│  │  Grid: (blocks × threads)           │ │
│  │  ┌───────────────────────────────┐  │ │
│  │  │ Block 0 (128 threads)         │  │ │
│  │  │  ┌─────────────────────────┐  │  │ │
│  │  │  │ Warp 0 (32 threads)     │  │  │ │
│  │  │  │  Thread 0-31            │  │  │ │
│  │  │  └─────────────────────────┘  │  │ │
│  │  │  ┌─────────────────────────┐  │  │ │
│  │  │  │ Warp 1 (32 threads)     │  │  │ │
│  │  │  │  Thread 32-63           │  │  │ │
│  │  │  └─────────────────────────┘  │  │ │
│  │  │                               │  │ │
│  │  │  CGBN特殊调度: TPI = 8         │  │ │
│  │  │  每8个线程协作计算1个大整数     │  │ │
│  │  │  Block实际处理: 128/8 = 16实例 │  │ │
│  │  └───────────────────────────────┘  │ │
│  │                                     │ │
│  │  Block 1  (处理实例16-31)            │ │
│  │  Block 2  (处理实例32-47)            │ │
│  │  ...                                │ │
│  └─────────────────────────────────────┘ │
└──────────────────────────────────────────┘
```

CGBN线程模型：
+ TPI (Threads Per Instance) = 8
+ 8个GPU线程协作模拟1个"大整数运算单元"
+ 每个线程处理大整数的一部分limbs（32-bit字）
+ 通过shuffle指令实现线程间通信

### 分析

#### 优点
1. 算法层面优化：采用质因数分解法，将O(n)次乘法降为O(π(n))次幂运算
2. 高度并行化：每个质数独立计算，无同步开销，适合GPU架构
3. 内存连续访问：instances数组连续存储，符合GPU内存访问模式
4. 模块化清晰：计算、数据管理、验证分离，易于维护和扩展

#### 缺点
1. 数据转换开销：GMP与CGBN格式不匹配，需要mpz_import转换
2. CPU瓶颈：质数生成和最终乘积合并仍是串行，可能限制整体加速比
3. 静态参数选择：编译时确定模板参数，无法运行时动态调整

#### 展望
1. 混合精度：为每个质数动态分配最小BITS
2. GPU合并：使用CGBN的乘法树在GPU上合并结果，减少CPU负载
3. 异步流水线 和 CUDA 流（Streams）优化
4. 批量传输：对n>10000使用pinned memory + async copy
5. 指数压缩：小指数(e<256)用uint8存储，减少带宽

### 参考

[^1]: Y. Hao et al., "Cambricon-P: A Bitflow Architecture for Arbitrary Precision Computing," 2022 55th IEEE/ACM International Symposium on Microarchitecture (MICRO), Chicago, IL, USA, 2022, pp. 57-72, doi: 10.1109/MICRO56248.2022.00016. 

[^2]: Nvidia, “CGBN: CUDA Accelerated Multiple Precision Arithmetic (Big Num) using Cooperative Groups,” https://github.com/NVlabs/CGBN.


### 部署 + 运行

环境: NVIDIA RTX 2050 (Ampere架构), CUDA Toolkit 12.9
注意：
1. cgbn需要下载
2. arch=compute_xx, code=sm_xx参数根据显卡架构需要调整, 可以在cgbn/sample案例makefile中查看
3. 同样需要GMP, 需要安装libgmp-dev

简化版本
```bash
$ nvcc -O3 -gencode arch=compute_80,code=sm_80 \
        -I./lib/cgbn/include -I/usr/include/x86_64-linux-gnu \
        -L/usr/lib/x86_64-linux-gnu \
        -lgmp ./src/CGBN/factorial_simple.cu -o ./build/factorial_simple

$ ./build/factorial_simple 10000
    10000! 的估算二进制位数: 177751
    计算 10000! 使用CGBN GPU加速
    使用参数: TPI=8, BITS=16384
    步骤1: 生成质数表...
    找到 1229 个质数
    耗时: 0.000148285 秒
    步骤2: 质因数分解...
    耗时: 1.8926e-05 秒
    步骤3: 准备GPU数据...
    步骤4: GPU并行计算...
    启动配置: 77 blocks, 128 threads/block
    每个block处理 16 个实例
    GPU耗时: 0.0277803 秒
    步骤5: 合并结果...
    总耗时: 0.514114 秒

    ===== 10000! 计算结果 =====
    十进制位数: 35660
    二进制位数: 118459
    验证结果...
    ✓ GPU计算结果与GMP一致！

    前50位: 28462596809170545189064132121198688901480514017027...
    后20位: ...00000000000000000000
```

full版本提供拓展功能
1. 素因数分解的多线程计算
2. GPU上的分批次运算
3. 与传统GMP计时比较
4. 输出内容到文件

improved 版本在full的基准上加上了不同大小的质数的动态参数选择，可是在可运行范围内性能提升不明显。

BUG: 由于其32K limitation，超过30000(并非准确值)无法计算，固该版本只作为进阶功能实现的参考

```bash
$ ./build/factorial 10000
    ......
    ===== GMP传统算法计算 =====
    GMP传统算法耗时: 0.000434271 秒

    ===== 结果验证 =====
    ✓ GPU与GMP结果一致

    ===== 性能比较 =====
    GPU计算耗时: 0.130986 秒
    GMP计算耗时: 0.000434271 秒
    加速比: 0.00331541x
    总耗时: 0.650993 秒

    ===== 10000! 计算结果 =====
    十进制位数: 35660
    二进制位数: 118459

    ===== 输出结果到文件 =====
    写入文件进度: 0.0%
    结果已保存到: factorial_10000.txt
```

### Appendix

see the codes here [simple_version](../src/CGBN/factorial_simple.cu)、[full_version](../src/CGBN/factorial_full.cu)

#### Misc
1. 关于 **CGBN**? : 不更新已经很久，非常不推荐使用，几乎只能自行查看README和提供的samples。并且在新进cuda更新的过程中又出现了很多问题(详见github issue)，更不要说在官方文档里都承认部分API如cgbn_mul不是最优，故本项目只利用了幂方计算的模块。再者每个 params 实例化都会生成一份独立代码，导致编译非常非常慢，生成二进制可执行文件也不小。
2. 关于 **future**? :  硬件层面真正意义上的创新优化可见[^1]。
3. 关于 **ai**? : 代码基本上是vibe出来的，迭代过多个版本，起初试图使用main.cpp多文件make的方式，可是宏重复定义问题频繁发生，故抛弃。后期代码经过不少人工审阅debug，具体在于时效性问题—CGBN_cpu已经不在被支持，而是强制include GMP，以及网上资料太少，ai写的代码幻觉严重。
4. 关于 **limitation**? : 位数 ≤ 32K 且是 32 倍数是硬伤，注定了不能完成10^8；并且CGBN跨尺寸拷贝性能极差，未来仍然有优化空间
5. 关于 **面向对象**? : 还是算有很多面向对象的应用的吧，例如factorial_params_t官方sample里面推荐写成类，而不是#define，也涉及到GPU计算类等构造，但是承认面向对象纯度低是不争的事实，还是以性能导向使用模板元编程实现零成本抽象了。