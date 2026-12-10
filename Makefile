CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -pthread
LDLIBS = -ltbb

SRC = src/hisat_3n_table.cpp
HDRS = src/position_3n_table.h src/alignment_3n_table.h src/utility_3n_table.h src/mmap_io.hpp

hisat-3n-table: $(SRC) $(HDRS)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC) $(LDLIBS)

icpx: $(SRC) $(HDRS)
	icpx -O3 -std=c++17 -pthread -o hisat-3n-table-icpx $(SRC) $(LDLIBS)

clean:
	rm -f hisat-3n-table hisat-3n-table-icpx

.PHONY: clean icpx
