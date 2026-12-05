# Run from the source root via wasm/build.sh.
include Makefile.sources

# Match the source inventory to version control so local experiments cannot
# enter the browser build through the native Makefile's directory wildcards.
TRACKED := $(shell git ls-files '*.cpp' '*.c')
SOURCES_CXX = main.cpp wasm/cli_workers.cpp wasm/session.cpp $(filter $(TRACKED),$(SRCS)) duckdb/reader_sqlite.cpp
SOURCES_C = $(filter $(TRACKED),$(CSRCS))
OBJECTS = $(addprefix $(BUILD)/obj/,$(SOURCES_CXX:.cpp=.o) $(SOURCES_C:.c=.o))

COMMON = -O3 $(SIMD_FLAGS) -MMD -MP -I. -I"$(FFTW)/include"
CXXFLAGS = $(COMMON) -std=gnu++17 -fexceptions -DEIGEN_DONT_VECTORIZE
ifneq ($(LIGHTGBM),)
CXXFLAGS += -I"$(LIGHTGBM)/include" -DHAS_LGBM -DLUNA_LGBM_VERSION='"$(LIGHTGBM_VERSION)"'
LIGHTGBM_LIB = $(LIGHTGBM)/lib_lightgbm.a
endif
CFLAGS = $(COMMON) -DSQLITE_THREADSAFE=0 -DSQLITE_OMIT_LOAD_EXTENSION
# Keep -O3 on each translation unit. The whole-module -O3 pass is
# substantially slower on the CLI's large command registration function.
LINK_FLAGS = -O1 $(SIMD_FLAGS) -fexceptions -sMODULARIZE=1 -sEXPORT_ES6=1 \
             -sENVIRONMENT=worker -sALLOW_MEMORY_GROWTH=1 -sABORTING_MALLOC=0 \
             -sMAXIMUM_MEMORY=4GB \
             -sSTACK_SIZE=2097152 -sSTACK_OVERFLOW_CHECK=1 \
             -sFORCE_FILESYSTEM=1 -sEXIT_RUNTIME=1 -lworkerfs.js \
             -sEXPORTED_RUNTIME_METHODS=FS,WORKERFS,callMain,ccall,HEAPU8,HEAPF64,ENV

.PHONY: all
all: $(BUILD)/luna.js

$(BUILD)/luna.js: $(OBJECTS) $(FFTW)/lib/libfftw3.a $(LIGHTGBM_LIB) wasm/Makefile
	$(CXX) $(LINK_FLAGS) -o "$@" $(OBJECTS) "$(FFTW)/lib/libfftw3.a" $(LIGHTGBM_LIB)

$(BUILD)/obj/%.o: %.cpp wasm/Makefile
	@mkdir -p "$(@D)"
	$(CXX) $(CXXFLAGS) -c "$<" -o "$@"

$(BUILD)/obj/%.o: %.c wasm/Makefile
	@mkdir -p "$(@D)"
	$(CC) $(CFLAGS) -c "$<" -o "$@"

-include $(OBJECTS:.o=.d)
