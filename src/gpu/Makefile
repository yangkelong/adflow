NVCC ?= nvcc
ARCH ?= sm_120
FLAGS = -O3 -std=c++17 -arch=$(ARCH) --fmad=false -Xcompiler=-fPIC
OBJECTS = $(patsubst %.cu,%.o,$(wildcard *.cu))
all: libadflow_cuda.so
%.o: %.cu $(wildcard *.cuh *.inc)
	$(NVCC) $(FLAGS) -c $< -o $@
libadflow_cuda.so: $(OBJECTS)
	$(NVCC) $(FLAGS) --shared --cudart static $^ -o $@.new
	mv $@.new $@
../tests/probe: ../tests/probe.cu gpu_common.cuh
	$(NVCC) $(FLAGS) -I. $< -o $@
