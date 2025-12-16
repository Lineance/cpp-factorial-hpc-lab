BUILD = build
SRC = src

# 检测CPU核心数用于并行编译
NPROC := $(shell nproc)
JOBS := $(shell echo $$(($(NPROC) + 1)))

TARGETS = cgbn_full \
          cgbn_simple \
		  cgbn_improved \
          gmp_split_recursive \
          gmp_mpz_fac_ui \
          gmp_prime_swing \
          generate_swing_table \
          gmp_split_recursive_thread \
          fft_basic \
          fft_v1

# 编译器优化标志
OPTIMIZATION = -O3 -DNDEBUG
ARCH_OPTIMIZATION = -march=native -mtune=native
SECURITY_OPTS = -fstack-protector-strong -D_FORTIFY_SOURCE=2
FAST_MATH = -ffast-math -funsafe-math-optimizations

# C++优化标志（包含LTO，用于纯C++目标）
CXX_OPTIMIZATIONS = $(OPTIMIZATION) $(ARCH_OPTIMIZATION) $(SECURITY_OPTS) \
                    -fomit-frame-pointer -funroll-loops -ftree-vectorize \
                    -flto=auto -pipe -fno-semantic-interposition

# CUDA专用优化标志（移除LTO相关选项）
CUDA_XCOMPILER_OPTIMIZATIONS = $(OPTIMIZATION) $(ARCH_OPTIMIZATION) $(SECURITY_OPTS) \
                    -fomit-frame-pointer -funroll-loops -ftree-vectorize \
                    -pipe -fno-semantic-interposition

# CUDA架构和目标优化
CUDA_ARCH = -gencode arch=compute_80,code=sm_80 \
            -gencode arch=compute_86,code=sm_86

CUDA_OPTIMIZATIONS = -O3 --use_fast_math -ftz=true -prec-div=false -prec-sqrt=false \
                     --fmad=true -maxrregcount=64

# 链接时优化
LDFLAGS_OPTIMIZATIONS = -flto=auto -fuse-ld=gold -Wl,-O3 -Wl,--as-needed

MAKE_TARGETS = gmp_split_recursive \
          gmp_mpz_fac_ui \
          gmp_split_recursive_thread \
          fft_basic \
          fft_v1

all: $(MAKE_TARGETS)

$(BUILD):
	mkdir -p $@

# CGBN (nvcc) - 极致GPU性能优化
$(BUILD)/cgbn_full: $(SRC)/CGBN/cgbn_full.cu | $(BUILD)
	nvcc $(CUDA_ARCH) $(CUDA_OPTIMIZATIONS) -lineinfo \
		-I./lib/cgbn/include -I/usr/include/x86_64-linux-gnu \
		-L/usr/lib/x86_64-linux-gnu -lgmp $< -o $@ \
		-Xcompiler="$(CUDA_XCOMPILER_OPTIMIZATIONS)"

$(BUILD)/cgbn_simple: $(SRC)/CGBN/cgbn_simple.cu | $(BUILD)
	nvcc $(CUDA_ARCH) $(CUDA_OPTIMIZATIONS) -lineinfo \
		-I./lib/cgbn/include -I/usr/include/x86_64-linux-gnu \
		-L/usr/lib/x86_64-linux-gnu -lgmp $< -o $@ \
		-Xcompiler="$(CUDA_XCOMPILER_OPTIMIZATIONS)"

$(BUILD)/cgbn_improved: $(SRC)/CGBN/cgbn_improved.cu | $(BUILD)
	nvcc $(CUDA_ARCH) $(CUDA_OPTIMIZATIONS) -lineinfo \
		-I./lib/cgbn/include -I/usr/include/x86_64-linux-gnu \
		-L/usr/lib/x86_64-linux-gnu -lgmp $< -o $@ \
		-Xcompiler="$(CUDA_XCOMPILER_OPTIMIZATIONS)"

# GMP基础程序 - 极致CPU性能优化
$(BUILD)/gmp_split_recursive: $(SRC)/GMP/gmp_split_recursive.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) $< -lgmp $(LDFLAGS_OPTIMIZATIONS) -o $@

$(BUILD)/gmp_mpz_fac_ui: $(SRC)/GMP/gmp_mpz_fac_ui.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) $< -lgmp $(LDFLAGS_OPTIMIZATIONS) -o $@

$(BUILD)/gmp_prime_swing: $(SRC)/GMP/gmp_prime_swing.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) $< -lgmp $(LDFLAGS_OPTIMIZATIONS) -o $@

$(BUILD)/generate_swing_table: $(SRC)/GMP/generate_swing_table.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) $< -lgmp $(LDFLAGS_OPTIMIZATIONS) -o $@

# GMP + OpenMP - 多线程极致优化
$(BUILD)/gmp_split_recursive_thread: $(SRC)/GMP/gmp_split_recursive_thread.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) -fopenmp -march=native \
		-lgmp -lgmpxx $< $(LDFLAGS_OPTIMIZATIONS) -o $@

# FFT程序 - 数值计算极致优化
$(BUILD)/fft_v1: $(SRC)/FFT/fft_v1.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) -fopenmp \
		$< $(LDFLAGS_OPTIMIZATIONS) -o $@

$(BUILD)/fft_basic: $(SRC)/FFT/fft_basic.cpp | $(BUILD)
	g++ -std=c++17 $(CXX_OPTIMIZATIONS) $(FAST_MATH) \
		$< $(LDFLAGS_OPTIMIZATIONS) -o $@

$(BUILD)/validate: ./utilities/validate.cpp | $(BUILD)
	g++ -O3 -o $(BUILD)/validate ./utilities/validate.cpp

define SINGLE_TARGET_RULE
$(1):
	rm -f $(BUILD)/$(1)
	$(MAKE) $(BUILD)/$(1)
endef

$(foreach target,$(TARGETS),$(eval $(call SINGLE_TARGET_RULE,$(target))))

# 为每个目标添加独立的构建规则
cgbn_full: $(BUILD)/cgbn_full
cgbn_simple: $(BUILD)/cgbn_simple
cgbn_improved: $(BUILD)/cgbn_improved
gmp_split_recursive: $(BUILD)/gmp_split_recursive
gmp_mpz_fac_ui: $(BUILD)/gmp_mpz_fac_ui
gmp_prime_swing: $(BUILD)/gmp_prime_swing
generate_swing_table: $(BUILD)/generate_swing_table
gmp_split_recursive_thread: $(BUILD)/gmp_split_recursive_thread
fft_basic: $(BUILD)/fft_basic
fft_v1: $(BUILD)/fft_v1
validate: $(BUILD)/validate

# 并行编译加速
parallel:
	@echo "使用 $(JOBS) 个并行任务进行编译..."
	$(MAKE) -j$(JOBS) all

# 清理构建
clean_%:
	-rm -f $(BUILD)/$*

# 安装依赖
deps:
	sudo apt-get update && sudo apt-get install -y libgmp-dev

# 下载CGBN库
cgbn:
	git clone https://github.com/NVlabs/CGBN.git lib/cgbn

.PHONY: all clean deps cgbn parallel $(TARGETS)