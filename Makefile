CXX = g++
CXXFLAGS = -std=c++17 -Iinclude -O3 -Wall -MMD
AS = nasm
ASFLAGS = -f elf64

SRCDIR = src
ASMDIR = asm
BUILDDIR = build
TESTDIR = tests

SOURCES = $(wildcard $(SRCDIR)/*.cpp)
ASMS = $(wildcard $(ASMDIR)/*.asm)
OBJECTS = $(SOURCES:$(SRCDIR)/%.cpp=$(BUILDDIR)/%.o) $(ASMS:$(ASMDIR)/%.asm=$(BUILDDIR)/%_asm.o)
DEPS = $(OBJECTS:.o=.d)

TARGET = libgnfs.a
BIN = gnfs

all: $(TARGET) $(BIN)

-include $(DEPS)

$(BIN): $(BUILDDIR)/main.o $(TARGET)
	$(CXX) $(CXXFLAGS) $< -L. -lgnfs -o $@

$(TARGET): $(OBJECTS)
	ar rcs $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.cpp
	@mkdir -p $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(BUILDDIR)/%_asm.o: $(ASMDIR)/%.asm
	@mkdir -p $(BUILDDIR)
	$(AS) $(ASFLAGS) $< -o $@

test_bigint: $(TESTDIR)/test_bigint.cpp $(TARGET)
	$(CXX) $(CXXFLAGS) $< -L. -lgnfs -o $@
	./$@

test_math: $(TESTDIR)/test_math.cpp $(TARGET)
	$(CXX) $(CXXFLAGS) $< -L. -lgnfs -o $@
	./$@

test_pipeline: $(TESTDIR)/test_gnfs_pipeline.cpp $(TARGET)
	$(CXX) $(CXXFLAGS) $< -L. -lgnfs -o $@
	./$@

clean:
	rm -rf $(BUILDDIR) $(TARGET) $(BIN) test_bigint test_math test_pipeline
