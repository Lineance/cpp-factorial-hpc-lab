#!/bin/bash

# /**
#  * @author     Lensit
#  */


# 统一默认参数（所有程序都使用这个参数）
DEFAULT_ARGS="100004000"

# ==================== 黑名单配置 ====================
# 在此列出需要跳过的程序名（用空格分隔）
BLACKLIST=("cgbn_simple" "cgbn_full" "cgbn_improved" "fft_basic" "fft_v1" "gmp_split_recursive" "validate")

# 检查程序是否在黑名单中
in_blacklist() {
    local exe_name="$1"
    for blacklisted in "${BLACKLIST[@]}"; do
        [ "$exe_name" == "$blacklisted" ] && return 0
    done
    return 1
}
# ===================================================

# 创建输出目录
rm -rf test/output test/statistic test/result
mkdir -p test/{output,statistic,result}

# 检查build目录
[ -d "build" ] || { echo "错误：build/ 目录不存在"; exit 1; }

# 检测GNU time
if command -v /usr/bin/time &>/dev/null && /usr/bin/time --version &>/dev/null; then
    TIME_CMD="/usr/bin/time"
    echo "✓ 检测到GNU time，将记录时间和内存消耗"
else
    TIME_CMD=""
    echo "⚠ 警告：未检测到GNU time，只能记录时间信息"
fi

# 主循环
for exe in build/*; do
    [ -f "$exe" ] && [ -x "$exe" ] || continue
    
    filename=$(basename "$exe")
    in_blacklist "$filename" && echo "跳过: $filename（在黑名单中）" && continue
    
    echo "运行: $filename（参数: $DEFAULT_ARGS）"
    
    output_file="test/output/${filename}.txt"
    perf_file="test/statistic/${filename}_perf.txt"
    
    # 执行并测量
    if [ -n "$TIME_CMD" ]; then
        # GNU time方案：性能数据->perf_file，程序输出->终端+output_file
        $TIME_CMD -f "总耗时: %e 秒 | 用户时间: %U 秒 | 系统时间: %S 秒 | 峰值内存: %M KB" \
                  "$exe" $DEFAULT_ARGS 2> "$perf_file" | tee "$output_file"
        
        # 追加性能统计到输出文件，形成完整记录
        {
            echo ""
            echo "===== 性能统计 ====="
            cat "$perf_file"
            echo "===================="
        } >> "$output_file"
        
        # 显示性能摘要
        sed 's/^/  /' "$perf_file"
    else
        # 内置time方案
        start=$(date +%s)
        "$exe" $DEFAULT_ARGS 2>&1 | tee "$output_file"
        end=$(date +%s)
        
        elapsed=$((end - start))
        perf_str="总耗时: ${elapsed} 秒 | 峰值内存: N/A"
        echo "$perf_str" > "$perf_file"
        echo "  $perf_str"
    fi
    
    echo "  输出文件: $output_file"
    echo "  性能文件: $perf_file"
    echo "---"
done

# 生成汇总报告
{
    echo "性能测试汇总报告"
    echo "=================="
    echo "测试时间: $(date)"
    echo "测试参数: $DEFAULT_ARGS"
    echo ""
    echo "程序名称 | 总耗时(秒) | 峰值内存(KB) | 用户时间(秒) | 系统时间(秒)"
    echo "---------|------------|--------------|--------------|--------------"
    
    for pf in test/statistic/*_perf.txt; do
        [ -f "$pf" ] || continue
        prog=$(basename "$pf" _perf.txt)
        # 提取各项指标，处理可能的缺失值
        elapsed=$(grep -oP '总耗时: \K[0-9.]+' "$pf" 2>/dev/null || echo "N/A")
        max_mem=$(grep -oP '峰值内存: \K[0-9]+' "$pf" 2>/dev/null || echo "N/A")
        user_time=$(grep -oP '用户时间: \K[0-9.]+' "$pf" 2>/dev/null || echo "N/A")
        sys_time=$(grep -oP '系统时间: \K[0-9.]+' "$pf" 2>/dev/null || echo "N/A")
        
        printf "%-8s | %10s | %12s | %12s | %12s\n" "$prog" "$elapsed" "$max_mem" "$user_time" "$sys_time"
    done
} > test/statistic/summary_report.txt

echo "所有测试完成"
echo "输出文件: test/output/"
echo "性能文件: test/statistic/"
echo "汇总报告: test/statistic/summary_report.txt"
echo "开始数据检验"
./build/validate