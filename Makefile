# Top-level build entry point.
#
# Typical invocation:
#   make -j12 CC="ccache gcc" CXX="ccache g++" LGBM=1 LGBM_PATH=/opt/homebrew
#
# User-tunable settings such as ARCH, LGBM, FFTW, ZLIB, PYBIND11_PATH, and
# compiler overrides are defined in or consumed by Makefile.inc.

.DEFAULT_GOAL := all
include Makefile.inc


##############################################################################
# Target Selection
#
# This section controls which binaries/libraries are built by `make all`.
# Safe to change:
# - TARGETS, if you want `all` to build a different default subset.
# Standard/internal:
# - The ARCH / WASM branching reflects platform-specific support choices.
##############################################################################

ifeq ($(ARCH),WINDOWS)
TARGETS = luna destrat destrat-sqlite behead
else
ifdef WASM
TARGETS = luna libluna destrat destrat-sqlite
else
TARGETS = luna libluna destrat destrat-sqlite behead fixrows
endif
endif


##############################################################################
# Source Lists
#
# Standard/internal:
# - These lists define the core source inventory for the main binary and
#   library builds.
# Safe to change:
# - Add or remove source directories here when the codebase layout changes.
##############################################################################

SRCS = globals.cpp eval.cpp param.cpp cmddefs.cpp optdefs.cpp dummy.cpp \
       $(wildcard tests/*.cpp) \
       $(wildcard edf/*.cpp) \
       $(wildcard edfz/*.cpp) \
       $(wildcard defs/*.cpp) \
       $(wildcard tinyxml/*.cpp) \
       $(wildcard helper/*.cpp) \
       $(wildcard timeline/*.cpp) \
       $(wildcard annot/*.cpp) \
       $(wildcard dsp/*.cpp) \
       $(wildcard miscmath/*.cpp) \
       $(wildcard artifacts/*.cpp) \
       $(wildcard spectral/*.cpp) \
       $(wildcard spectral/mtm/*.cpp) \
       $(wildcard spindles/*.cpp) \
       $(wildcard dynamics/*.cpp) \
       $(wildcard intervals/*.cpp) \
       $(wildcard resp/*.cpp) \
       $(wildcard fftw/*.cpp) \
       $(wildcard cwt/*.cpp) \
       $(wildcard stats/*.cpp) \
       $(wildcard stats/catch22/*.cpp) \
       $(wildcard staging/*.cpp) \
       $(wildcard suds/*.cpp) \
       $(wildcard db/*.cpp) \
       $(wildcard ica/*.cpp) \
       $(wildcard clocs/*.cpp) \
       $(wildcard pdc/*.cpp) \
       $(wildcard sstore/*.cpp) \
       $(wildcard dsp/libsamplerate/*.cpp) \
       $(wildcard pops/*.cpp) \
       $(wildcard assoc/*.cpp) \
       $(wildcard dumper/*.cpp) \
       $(wildcard lgbm/*.cpp) \
       $(wildcard web/*.cpp) \
       $(wildcard models/*.cpp) \
       $(wildcard lunapi/*.cpp)

CSRCS = $(wildcard db/*.c) \
        $(wildcard stats/*.c) \
        $(wildcard stats/catch22/*.c) \
        $(wildcard dsp/*.c) \
        $(wildcard zlib-1.3.1/*.c) \
        $(wildcard dsp/libsamplerate/*.c)

OBJS = $(SRCS:.cpp=.o) $(CSRCS:.c=.o) duckdb/reader_sqlite.o
DEPS := $(OBJS:.o=.d) cli_workers.d


##############################################################################
# Aggregate Targets
#
# Standard/internal:
# - `all` is the default entry point and expands through TARGETS above.
##############################################################################

# A DuckDB SDK in ./duckdb-sdk (from scripts/download_duckdb.py) is used
# automatically when DUCKDB_PATH is not given, and then enables DUCKDB=1.
LOCAL_DUCKDB_SDK := $(firstword $(wildcard $(CURDIR)/duckdb-sdk/lib/libduckdb_static.a))
ifneq ($(LOCAL_DUCKDB_SDK),)
ifeq ($(origin DUCKDB_PATH),undefined)
DUCKDB_PATH := $(CURDIR)/duckdb-sdk
DUCKDB ?= 1
endif
endif
DUCKDB ?= 0
# LSF is experimental and hidden unless explicitly built with LSF=1.
LSF ?= 0
# The default reader always supports DuckDB; DUCKDB controls the CLI/library backend.
DUCKDB_PATH ?= /usr/local
DUCKDB_LINK ?= static
DUCK_INCLUDES = -I"$(DUCKDB_PATH)" -I"$(DUCKDB_PATH)/include"
DUCK_LIB_DIRS = $(wildcard $(DUCKDB_PATH) $(DUCKDB_PATH)/lib $(DUCKDB_PATH)/bin)
ifeq ($(DUCKDB_LINK),static)
DUCK_ARCHIVE = $(firstword $(wildcard $(DUCKDB_PATH)/lib/libduckdb_static.a $(DUCKDB_PATH)/libduckdb_static.a))
DUCK_SDK_FOUND := $(DUCK_ARCHIVE)
# Leave a missing archive as a prerequisite so make fails rather than silently
# falling back to a shared library. The legacy reader needs neither SDK.
ifeq ($(strip $(DUCK_ARCHIVE)),)
DUCK_ARCHIVE = $(DUCKDB_PATH)/lib/libduckdb_static.a
endif
DUCK_LIBS = "$(DUCK_ARCHIVE)"
DUCK_DEFINES = -DDUCKDB_STATIC_BUILD
ifneq ($(wildcard $(DUCKDB_PATH)/include/luna_duckdb_static.h),)
DUCK_DEFINES += -DLUNA_DUCKDB_STATIC_EXTENSIONS
endif
ifeq ($(ARCH),WINDOWS)
DUCK_LIBS += -lws2_32 -lrstrtmgr -pthread
else
DUCK_LIBS += -pthread
ifeq ($(ARCH),LINUX)
DUCK_LIBS += -ldl
endif
endif
else ifeq ($(DUCKDB_LINK),shared)
DUCK_SDK_FOUND := $(wildcard $(DUCKDB_PATH)/include/duckdb.h $(DUCKDB_PATH)/duckdb.h)
ifeq ($(ARCH),WINDOWS)
DUCK_LIBS = $(foreach dir,$(DUCK_LIB_DIRS),-L"$(dir)") -l:duckdb.dll
else
DUCK_LIBS = $(foreach dir,$(DUCK_LIB_DIRS),-L"$(dir)" -Wl,-rpath,"$(dir)") -lduckdb
endif
else
$(error DUCKDB_LINK must be static or shared)
endif
duckdb/%.o: override CPPFLAGS += $(DUCK_INCLUDES) $(DUCK_DEFINES)
ifeq ($(DUCKDB),1)
DUCK_LIBRARY_OBJS = duckdb/writer.o duckdb/catalog.o duckdb/reader_source.o duckdb/reader_typed.o
OBJS += $(DUCK_LIBRARY_OBJS)
lunapi/lunapi.o lunapi/result_io.o lunapi/result_query.o: override CPPFLAGS += -DHAS_DUCKDB $(DUCK_INCLUDES) $(DUCK_DEFINES)
main.o: override CPPFLAGS += -DHAS_DUCKDB $(DUCK_INCLUDES) $(DUCK_DEFINES)
endif
ifeq ($(LSF),1)
edf/lsf.o: override CPPFLAGS += -DHAS_LSF $(DUCK_INCLUDES) $(DUCK_DEFINES)
endif
LSF_DUCK_ENABLED = $(filter 1,$(DUCKDB) $(LSF))

ifeq ($(strip $(DUCK_SDK_FOUND)),)
ifneq ($(LSF_DUCK_ENABLED),)
ifeq ($(filter clean,$(MAKECMDGOALS)),)
$(error DUCKDB=1 needs a DuckDB SDK, but none was found at $(DUCKDB_PATH). Run 'python3 scripts/download_duckdb.py' in this directory, or set DUCKDB_PATH)
endif
endif
# Without an SDK, 'destrat' is the original SQLite-only reader (see below),
# so a separate destrat-sqlite would be a duplicate.
TARGETS := $(filter-out destrat-sqlite,$(TARGETS))
endif

all: $(TARGETS)

# Rebuild entry points when the DuckDB feature, SDK or link mode changes.
DUCK_CONFIG_KEY := $(shell printf '%s\n' '$(DUCKDB)|$(LSF)|$(DUCKDB_LINK)|$(DUCKDB_PATH)|$(DUCK_DEFINES)|$(if $(strip $(DUCK_SDK_FOUND)),sdk,nosdk)' | cksum | cut -d ' ' -f 1)
DUCK_MODE_STAMP = duckdb/.build-mode-$(DUCK_CONFIG_KEY)
$(DUCK_MODE_STAMP):
	$(RM) duckdb/.build-mode-*
	touch $@
main.o edf/lsf.o lunapi/lunapi.o lunapi/result_io.o lunapi/result_query.o libluna.a destrat: $(DUCK_MODE_STAMP)
DUCK_READER_OBJS = duckdb/reader.o duckdb/reader_source.o duckdb/reader_sqlite.o duckdb/reader_typed.o duckdb/catalog.o
$(DUCK_READER_OBJS) duckdb/writer.o: $(DUCK_MODE_STAMP)
ifeq ($(DUCKDB_LINK),static)
ifneq ($(strip $(DUCK_SDK_FOUND)),)
destrat destrat-duckdb: $(DUCK_ARCHIVE)
endif
ifneq ($(LSF_DUCK_ENABLED),)
luna $(SHARED_LIB): $(DUCK_ARCHIVE)
endif
endif

# Changing LightGBM link mode/path must relink even when objects are unchanged.
ifneq ($(ARCH),WINDOWS)
LGBM_LINK_KEY := $(shell printf '%s\n' '$(LGBM)|$(LGBM_LINK)|$(LGBM_PATH)|$(LIBOMP)|$(PORTABLE_LINUX)' | cksum | cut -d ' ' -f 1)
LGBM_LINK_STAMP = lgbm/.link-mode-$(LGBM_LINK_KEY)
$(LGBM_LINK_STAMP):
	$(RM) lgbm/.link-mode-*
	touch $@
luna $(SHARED_LIB) destrat destrat-duckdb destrat-sqlite tests/native-result-io-test behead fixrows: $(LGBM_LINK_STAMP)
ifeq ($(LGBM),1)
ifeq ($(LGBM_LINK),static)
luna $(SHARED_LIB) destrat destrat-duckdb destrat-sqlite tests/native-result-io-test: $(LGBM_STATIC_ARCHIVE)
endif
endif
endif

# destrat is the DuckDB-enabled reader when a DuckDB SDK is available, and
# otherwise the original SQLite-only reader; 'destrat -v' says which.
ifneq ($(strip $(DUCK_SDK_FOUND)),)
# Keep the old DuckDB reader name available for existing scripts.
destrat destrat-duckdb: $(DUCK_READER_OBJS) libluna.a
	$(CXX) -o $@ $(DUCK_READER_OBJS) libluna.a $(DEP_LIB) $(LDFLAGS) $(DUCK_LIBS)
else
destrat: utils/reader2.o libluna.a
	$(CXX) -o $@ utils/reader2.o libluna.a -L. $(LDFLAGS) $(DEP_LIB)
destrat-duckdb:
	@echo "destrat-duckdb needs a DuckDB SDK: run 'python3 scripts/download_duckdb.py' or set DUCKDB_PATH"; exit 1
endif

libluna: libluna.a $(SHARED_LIB)


##############################################################################
# Main Program And Libraries
#
# Standard/internal:
# - These rules describe how the primary executable and library artifacts are
#   linked from the shared object list.
# Safe to change:
# - Link lines only when dependency/link-order requirements actually change.
##############################################################################

luna: main.o cli_workers.o $(OBJS)
	$(CXX) -o $@ main.o cli_workers.o $(OBJS) $(DEP_LIB) $(LDFLAGS) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))

# Auto-generated header dependency files produced by `-MMD -MP`.
-include main.d $(DEPS) tests/native-result-io-test.d
-include utils/reader2.d duckdb/writer.d duckdb/reader.d duckdb/reader_source.d duckdb/reader_sqlite.d duckdb/reader_typed.d duckdb/catalog.d

.PHONY: hdstats-pc-schema

hdstats-pc-schema:
	python3 scripts/generate_hdstats_pc_schema.py docs/hdstats/hdstats-pc.spec.json pops/hdstats-pc-schema.h

ifeq ($(ARCH),MAC)
$(SHARED_LIB): $(OBJS)
	$(CXX) -dynamiclib $(LDFLAGS) -o $(SHARED_LIB) $(OBJS) $(DEP_LIB) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))
else ifeq ($(ARCH),LINUX)
$(SHARED_LIB): $(OBJS)
	$(CXX) -shared $(LDFLAGS) -o $(SHARED_LIB) $(OBJS) $(DEP_LIB) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))
endif

libluna.a: $(OBJS)
	$(RM) $@
	$(AR) $(ARFLAGS) $@ $(OBJS)
	$(RANLIB) $@


##############################################################################
# Optional / Utility Targets
#
# Safe to change:
# - Add or remove helper utilities as the project evolves.
# Standard/internal:
# - These are intentionally not all part of TARGETS on every platform.
##############################################################################

static: main.o cli_workers.o $(OBJS) $(FFTW)/lib/libfftw3.a
	$(CXX) -static -static-libgcc -static-libstdc++ -o luna-static $^ $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))

# The original utils/reader.cpp is retained as reference source only.
destrat-sqlite: utils/reader2.o libluna.a
	$(CXX) -o $@ utils/reader2.o libluna.a -L. $(LDFLAGS) $(DEP_LIB) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))

# Standalone consumer checks that the library archive exposes native result I/O.
.PHONY: test-lunapi-io
tests/native-result-io-test: tests/native_result_io.cc libluna.a $(DUCK_MODE_STAMP) $(if $(and $(LSF_DUCK_ENABLED),$(filter static,$(DUCKDB_LINK))),$(DUCK_ARCHIVE))
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(if $(filter 1,$(DUCKDB)),-DHAS_DUCKDB $(DUCK_INCLUDES) $(DUCK_DEFINES)) -o $@ tests/native_result_io.cc libluna.a $(DEP_LIB) $(LDFLAGS) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))
test-lunapi-io: tests/native-result-io-test
	./tests/native-result-io-test

regional: utils/region-annotate.o
	$(CXX) -o $@ $^

tocol: utils/tocol.o
	$(CXX) -o $@ $^ $(LDFLAGS)

fixrows: utils/fixrows.o
	$(CXX) -o $@ utils/fixrows.o $(LDFLAGS)

cgi-mapper: utils/cgi-mapper.o libluna.a
	$(CXX) -o $@ $^ $(LDFLAGS) $(DEP_LIB) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))

behead: utils/behead.o
	$(CXX) -o $@ utils/behead.o $(LDFLAGS)

dmerge: utils/merge.o utils/merge-helpers.o
	$(CXX) -o $@ $^

simassoc: utils/simassoc.o libluna.a
	$(CXX) -o $@ $^ $(LDFLAGS) $(DEP_LIB) $(if $(LSF_DUCK_ENABLED),$(DUCK_LIBS))


##############################################################################
# Test And Housekeeping Targets
#
# Safe to change:
# - The test command arguments, if the project test harness changes.
# Standard/internal:
# - `clean` should continue removing generated build artifacts only.
##############################################################################

.PHONY: all clean libluna static test test-verbose

test: luna
	./luna __LUNA_TESTS__ all

test-verbose: luna
	./luna __LUNA_TESTS__ all verbose

.PHONY: test-lsf
test-lsf: luna
	python3 tests/lsf_roundtrip.py --luna ./luna

.PHONY: test-write-names
test-write-names: luna
	python3 tests/write_names.py --luna ./luna

clean:
	-$(RM) $(TARGETS) destrat2 regional tocol cgi-mapper dmerge simassoc \
		libluna.dylib libluna.so libluna.a luna-static main.o main.d cli_workers.o cli_workers.d tests/native-result-io-test tests/native-result-io-test.d \
		$(OBJS) $(DEPS) $(addsuffix ~,$(SRCS) $(CSRCS))
	-$(RM) utils/*.o utils/*.d utils/*~ duckdb/*.o duckdb/*.d duckdb/.build-mode-* lgbm/.link-mode-* destrat-duckdb destrat-sqlite


##############################################################################
# Install
#
# make install [PREFIX=/usr/local] [DESTDIR=...] copies the built programs to
# $(DESTDIR)$(PREFIX)/bin. DuckDB is linked statically, so nothing else is needed.
##############################################################################

PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin
INSTALL ?= install
ifeq ($(ARCH),WINDOWS)
EXE_SUFFIX = .exe
endif
INSTALL_PROGRAMS = $(filter luna destrat destrat-sqlite behead fixrows,$(TARGETS))

.PHONY: install
install: $(INSTALL_PROGRAMS)
	$(INSTALL) -d "$(DESTDIR)$(BINDIR)"
	$(INSTALL) -m 755 $(addsuffix $(EXE_SUFFIX),$(INSTALL_PROGRAMS)) "$(DESTDIR)$(BINDIR)"
	@echo "Installed $(INSTALL_PROGRAMS) to $(DESTDIR)$(BINDIR)"
