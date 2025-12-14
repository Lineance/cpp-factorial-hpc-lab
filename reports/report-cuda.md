## Cuda for factorial

### Abstract
for survey and background part [^1]，参考有xmp, CAMPARY等大数计算库，经过调研后选选用较新的CGBN[^2]方案。但是其实CGBN也是56年前的支持库，缺乏持续维护。

受制于其32K位固有约束及笔者GPU硬件规格，CGBN在计算阶乘时有位数限制，且当前运行效率尚不及CPU平台的GMP。

然而，得益于其优良的并行化能力，在显存充足的大规模计算场景下，CGBN具备潜在性能优势。该推论获[^1]中表III（4096×4096位乘法对比）数据支持。

### 架构

### Reference

[^1]: Y. Hao et al., "Cambricon-P: A Bitflow Architecture for Arbitrary Precision Computing," 2022 55th IEEE/ACM International Symposium on Microarchitecture (MICRO), Chicago, IL, USA, 2022, pp. 57-72, doi: 10.1109/MICRO56248.2022.00016. 

[^2]: Nvidia, “CGBN: CUDA Accelerated Multiple Precision Arithmetic (Big Num) using Cooperative Groups,” https://github.com/NVlabs/CGBN.


### 部署 + 运行

环境: NVIDIA RTX 2050 (Ampere架构, 计算能力8.6), CUDA Toolkit 12.9
注意：
1. cgbn需要自行下载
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

复杂版本提供
1. 素因数分解的多线程计算
2. GPU上的分批次运算
3. 与传统GMP计时比较
4. 输出内容到文件

BUG: 由于其32K limitation，超过50000无法计算，固该版本只作为进阶功能实现的参考

```bash
$ ./build/factorial 10000
    10000! 的估算大小: 0 MB
    ===== GPU加速计算 =====
    计算 10000! 使用CGBN GPU加速
    使用参数: TPI=8, BITS=16384
    步骤1: 生成质数表...
    找到 1229 个质数
    耗时: 9.5148e-05 秒
    步骤2: 多线程质因数分解...
    使用 20 个线程进行质因数分解
    耗时: 0.00273122 秒
    步骤3: 准备GPU数据...
    步骤4: GPU并行计算...
    启动配置: 77 blocks, 128 threads/block
    每个block处理 16 个实例
    GPU耗时: 0.130986 秒
    步骤5: 合并结果...
    总耗时: 0.646009 秒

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
see code here [simple_version](src/CGBN/factorial_simple.cu)、[full_version](src/CGBN/factorial_full.cu)