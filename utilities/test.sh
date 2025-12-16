#!/bin/bash

# 统一默认参数（所有程序都使用这个参数）
DEFAULT_ARGS="1000"

# 创建输出目录（如果不存在）
rm -f -r test/output
rm -f -r test/result
mkdir -p test/output
mkdir -p test/result

# 检查build目录是否存在
if [ ! -d "build" ]; then
    echo "错误：build/ 目录不存在"
    exit 1
fi

# 遍历build目录下的所有可执行文件
for exe in build/*; do
    [ -f "$exe" ] && [ -x "$exe" ] || continue  # 跳过非可执行文件
    
    filename=$(basename "$exe")
    output_file="test/output/${filename}.txt"
    
    echo "运行: $filename（参数: $DEFAULT_ARGS）"
    
    # 执行程序并传递统一参数
    "$exe" $DEFAULT_ARGS 2>&1 | tee "$output_file"
    
    echo "输出已保存到: $output_file"
    echo "---"
done

echo "所有测试完成"
echo "所有结果已保存在 test/output/ 目录中"