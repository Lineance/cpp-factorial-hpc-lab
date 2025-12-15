BUILD = build
SRC = src

TARGETS = cgbn_full \
          cgbn_simple \
          gmp_split_recursive \
          gmp_mpz_fac_ui \
          gmp_prime_swing \
          generate_swing_table \
          gmp_split_recursive_thread \
          fft_basic \
          fft_v1

all: $(TARGETS)

$(BUILD):
	mkdir -p $@

# CGBN (nvcc)
cgbn_full: $(BUILD)/cgbn_full
$(BUILD)/cgbn_full: $(SRC)/CGBN/cgbn_full.cu | $(BUILD)
	nvcc -O3 -gencode arch=compute_80,code=sm_80 \
		-I./lib/cgbn/include -I/usr/include/x86_64-linux-gnu \
		-L/usr/lib/x86_64-linux-gnu -lgmp $< -o $@

cgbn_simple: $(BUILD)/cgbn_simple
$(BUILD)/cgbn_simple: $(SRC)/CGBN/cgbn_simple.cu | $(BUILD)
	nvcc -O3 -gencode arch=compute_80,code=sm_80 \
		-I./lib/cgbn/include -I/usr/include/x86_64-linux-gnu \
		-L/usr/lib/x86_64-linux-gnu -lgmp $< -o $@

# GMP基础程序
gmp_split_recursive: $(BUILD)/gmp_split_recursive
$(BUILD)/gmp_split_recursive: $(SRC)/GMP/gmp_split_recursive.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native $< -lgmp -o $@

gmp_mpz_fac_ui: $(BUILD)/gmp_mpz_fac_ui
$(BUILD)/gmp_mpz_fac_ui: $(SRC)/GMP/gmp_mpz_fac_ui.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native $< -lgmp -o $@

gmp_prime_swing: $(BUILD)/gmp_prime_swing
$(BUILD)/gmp_prime_swing: $(SRC)/GMP/gmp_prime_swing.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native $< -lgmp -o $@

generate_swing_table: $(BUILD)/generate_swing_table
$(BUILD)/generate_swing_table: $(SRC)/GMP/generate_swing_table.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native $< -lgmp -o $@

# GMP + OpenMP
gmp_split_recursive_thread: $(BUILD)/gmp_split_recursive_thread
$(BUILD)/gmp_split_recursive_thread: $(SRC)/GMP/gmp_split_recursive_thread.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native -fopenmp -lgmp -lgmpxx $< -o $@

# FFT程序
fft_v1: $(BUILD)/fft_v1
$(BUILD)/fft_v1: $(SRC)/FFT/fft_v1.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native $< -o $@

fft_basic: $(BUILD)/fft_basic
$(BUILD)/fft_basic: $(SRC)/FFT/fft_basic.cpp | $(BUILD)
	g++ -std=c++17 -O3 -march=native $< -o $@

clean:
	rm -rf $(BUILD)

# 安装依赖
deps:
	sudo apt-get update && sudo apt-get install -y libgmp-dev

# 下载CGBN库
cgbn:
	git clone https://github.com/NVlabs/CGBN.git lib/cgbn

.PHONY: all clean deps cgbn $(TARGETS)