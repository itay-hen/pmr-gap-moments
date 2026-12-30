CXX ?= g++
FLAGS = -O3 -march=native -ffast-math -std=c++11 -Wall
all: worldline_moments cluster_moments kernel_test times_test
worldline_moments: src/worldline_moments.cpp src/moment_kernel.hpp src/event_moments.hpp
	$(CXX) $(FLAGS) -o $@ src/worldline_moments.cpp
cluster_moments: src/worldline_moments.cpp src/moment_kernel.hpp src/event_moments.hpp
	$(CXX) $(FLAGS) -DCLUSTER -o $@ src/worldline_moments.cpp
kernel_test: src/kernel_test.cpp src/moment_kernel.hpp
	$(CXX) $(FLAGS) -o $@ src/kernel_test.cpp
times_test: src/times_test.cpp src/event_moments.hpp src/moment_kernel.hpp
	$(CXX) $(FLAGS) -o $@ src/times_test.cpp
lattice_gap: src/lattice_gap.cpp
	$(CXX) -O3 -march=native -std=c++14 -pthread -Wall -o $@ src/lattice_gap.cpp
check: all
	./times_test
	python3 python/check_domination.py
	python3 python/check_kernel.py ./kernel_test
	python3 python/check_formula.py
	python3 python/exact.py
	python3 python/certificate.py
