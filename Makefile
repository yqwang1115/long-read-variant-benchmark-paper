CXX ?= g++
CXXFLAGS ?= -O3 -std=c++11
ifdef HTS_PREFIX
HTS_CFLAGS := -I$(HTS_PREFIX)/include
HTS_LIBS := -L$(HTS_PREFIX)/lib -Wl,-rpath,$(HTS_PREFIX)/lib -lhts -lz
else
HTS_CFLAGS := $(shell pkg-config --cflags htslib)
HTS_LIBS := $(shell pkg-config --libs htslib) -lz
endif
.PHONY: all clean
all: bin/empirical_q bin/grch38_counter bin/coverage_counter bin/select_delta
bin:
	mkdir -p bin
bin/empirical_q: src/empirical_q.cpp | bin
	$(CXX) $(CXXFLAGS) $(HTS_CFLAGS) $< $(HTS_LIBS) -o $@
bin/grch38_counter: src/grch38_counter.cpp src/md_to_eqx.hpp | bin
	$(CXX) $(CXXFLAGS) $(HTS_CFLAGS) $< $(HTS_LIBS) -o $@
bin/coverage_counter: src/coverage.cpp | bin
	$(CXX) $(CXXFLAGS) $(HTS_CFLAGS) $< $(HTS_LIBS) -o $@
bin/select_delta: src/select_delta.cpp | bin
	$(CXX) $(CXXFLAGS) $(HTS_CFLAGS) $< -lz -o $@
clean:
	rm -f bin/empirical_q bin/grch38_counter bin/coverage_counter bin/select_delta
