CXX ?= g++
FLAGS = -O3 -march=native -ffast-math -std=c++11 -Wall
all: worldline_moments kernel_test
worldline_moments: src/worldline_moments.cpp src/moment_kernel.hpp
	$(CXX) $(FLAGS) -o $@ src/worldline_moments.cpp
kernel_test: src/kernel_test.cpp src/moment_kernel.hpp
	$(CXX) $(FLAGS) -o $@ src/kernel_test.cpp
check: all
	python3 python/check_kernel.py ./kernel_test
	python3 python/check_formula.py
	python3 python/exact.py
	python3 python/certificate.py
