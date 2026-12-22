## TARGET
TARGET=ptclgrouptest binarytest particlemeshtest particlekdtreetest
GROUP_SWITCH_TESTS=group_switch_test
## the MPFR variant of the group-switch test is built when an mpfrc++ header is found (MPFRC_PATH or a system include directory)
MPFRC_PATH?=../../../mpfrc++
MPFRC_HEADER := $(firstword $(wildcard $(MPFRC_PATH)/mpreal.h /usr/include/mpreal.h /usr/local/include/mpreal.h))
ifneq (x$(MPFRC_HEADER),x)
GROUP_SWITCH_TESTS += group_switch_test.mpfrc
endif
BUILD_DIR=./build

all: $(addprefix $(BUILD_DIR)/, $(TARGET)) $(addprefix $(BUILD_DIR)/, $(GROUP_SWITCH_TESTS))

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

VPATH=../../src 

use_x86=yes
#use_k_computer=yes
#QD_PATH=/opt/qd-2.3.22
#GPERF_PATH = /opt/gperftools-2.6.1


## compiler-------------------------------------------#
ifeq ($(use_x86),yes)
CXX= g++
#CXXFLAGS += -O2 -Wall
CXXFLAGS += -g -fbounds-check -Wall -O0
endif

CXXFLAGS += -D PARTICLE_MESH_DEBUG

ifeq ($(use_k_computer),yes)
CXX = time mpiFCCpx
CXXFLAGS += -Kfast
CXXFLAGS += -x32
CXXFLAGS += -Xg
CXXFLAGS += -Nfjcex
CXXFLAGS += -Krestp=all
# profiling
CXXFLAGS += -Ntl_trt
CXXFLAGS += -DFAPP_PROFILE
endif

## for debug------------------------------------------#

## Flag ----------------------------------------------#
CXXFLAGS += -I../../src -I./
CXXFLAGS += -std=c++11

## OpenMP flag----------------------------------------#
#CXXFLAGS += -fopenmp -D USE_OMP

## gperf----------------------------------------------#
ifneq (x$(GPERF_PATH),x)
CXXLIBS += -L$(GPERF_PATH)/lib -lprofiler -ltcmalloc
endif

## qd-lib---------------------------------------------#
ifneq (x$(QD_PATH),x)
CXXFLAGS += -D USE_QD ${shell ${QD_PATH}/bin/qd-config --cxxflags}
CXXLIBS += ${shell ${QD_PATH}/bin/qd-config --libs}
endif


## Target --------------------------------------------#

$(addprefix $(BUILD_DIR)/, $(TARGET)): $(BUILD_DIR)/%: %.cxx | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@ $(CXXLIBS)


## group-switch test: the feature flags of sample/Hermite/hermite.btlogh plus its include directory;
## the .mpfrc variant guards the MPFR build (std::sqrt / std::abs have no mpfr::mpreal overload)
GROUP_SWITCH_TEST_FLAGS=-D AR_G_FUNC_BTLOGH -D AR_SLOWDOWN_TREE -D AR_TTL -D AR_SLOWDOWN_TIMESCALE -I../Hermite
$(BUILD_DIR)/group_switch_test: group_switch_test.cxx | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(GROUP_SWITCH_TEST_FLAGS) $< -o $@ $(CXXLIBS)
$(BUILD_DIR)/group_switch_test.mpfrc: group_switch_test.cxx | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(GROUP_SWITCH_TEST_FLAGS) -D USE_MPFRC -I $(dir $(MPFRC_HEADER)) $< -o $@ $(CXXLIBS) -lmpfr -lgmp

clean:
	rm -rf $(BUILD_DIR)
