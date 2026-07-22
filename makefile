# ==============================================================================
# Requirements:
# 1. Intel Fortran Compiler (ifort) 2019+
# 2. GNU Make
#
# Compiler flags explanation:
# FC       = ifort              # Intel Fortran compiler
# FFLAGS   = -O3 -g -traceback -fpp
#            -O3: Max optimization
#            -g: Retain debug info
#            -traceback: Print stack trace on runtime crash
#            -fpp: Fortran preprocessor
# OMPFLAGS = -qopenmp           # Enable OpenMP parallel computing
# LDFLAGS  = -qopenmp           # Link OpenMP library
# ==============================================================================

# --- Compiler and flags ---
FC       = ifort
FFLAGS   = -O3 -g -traceback -fpp
OMPFLAGS = -qopenmp
LDFLAGS  = -qopenmp

# Free format, standard check, warnings
FFLAGS  += -free -stand f08 -warn all

# --- Directories ---
SRC_DIR  = src
OBJ_DIR  = obj
BIN_DIR  = bin

# --- Executable name ---
TARGET   = $(BIN_DIR)/euDist_filter

# --- Source files in CORRECT compilation order ---
# xyz.f90 MUST be first (provides modules used by all others)
SRCS = $(SRC_DIR)/xyz.f90 \
       $(SRC_DIR)/feat.f90 \
       $(SRC_DIR)/fi.f90 \
       $(SRC_DIR)/filter_hash.f90 \
	   $(SRC_DIR)/pre.f90 \
       $(SRC_DIR)/main.f90

# --- Generate object file names ---
OBJS = $(patsubst $(SRC_DIR)/%.f90, $(OBJ_DIR)/%.o, $(SRCS))

# --- Module directory flags ---
# Place .mod files in OBJ_DIR and tell compiler to look there
MOD_FLAG  = -module $(OBJ_DIR) -I$(OBJ_DIR)

# --- Final compilation flags ---
FFLAGS += $(OMPFLAGS) $(MOD_FLAG)

# ============================================================
# Targets
# ============================================================

# --- Default target ---
.PHONY: all
all: dirs $(TARGET)

# --- Create output directories ---
.PHONY: dirs
dirs:
	@mkdir -p $(OBJ_DIR)
	@mkdir -p $(BIN_DIR)

# --- Link the executable ---
$(TARGET): $(OBJS)
	$(FC) $(LDFLAGS) -o $@ $^

# --- Compile each source file ---
# Use explicit rules to ensure sequential compilation
# This is critical: xyz.f90 MUST be compiled first

$(OBJ_DIR)/xyz.o: $(SRC_DIR)/xyz.f90 | dirs
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/feat.o: $(SRC_DIR)/feat.f90 $(OBJ_DIR)/xyz.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/fi.o: $(SRC_DIR)/fi.f90 $(OBJ_DIR)/xyz.o $(OBJ_DIR)/feat.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/filter_hash.o: $(SRC_DIR)/filter_hash.f90 $(OBJ_DIR)/xyz.o $(OBJ_DIR)/feat.o $(OBJ_DIR)/fi.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/pre.o: $(SRC_DIR)/pre.f90 $(OBJ_DIR)/xyz.o $(OBJ_DIR)/feat.o $(OBJ_DIR)/fi.o $(OBJ_DIR)/filter_hash.o
	$(FC) $(FFLAGS) -c $< -o $@

$(OBJ_DIR)/main.o: $(SRC_DIR)/main.f90 $(OBJ_DIR)/xyz.o $(OBJ_DIR)/feat.o $(OBJ_DIR)/fi.o $(OBJ_DIR)/filter_hash.o $(OBJ_DIR)/pre.o
	$(FC) $(FFLAGS) -c $< -o $@

# --- Utility targets ---

.PHONY: clean
clean:
	@rm -rf $(OBJ_DIR)/*.o $(OBJ_DIR)/*.mod
	@echo "Cleaned object and module files."

.PHONY: distclean
distclean: clean
	@rm -f $(TARGET)
	@echo "Cleaned executable."

.PHONY: rebuild
rebuild: distclean all

# --- Debugging targets ---

.PHONY: list-mods
list-mods:
	@echo "Module files in $(OBJ_DIR):"
	@ls -l $(OBJ_DIR)/*.mod 2>/dev/null || echo "  (none found)"

.PHONY: info
info:
	@echo "Compiler      : $(FC)"
	@echo "Flags         : $(FFLAGS)"
	@echo "Source files  : $(SRCS)"
	@echo "Object files  : $(OBJS)"
	@echo "Target        : $(TARGET)"
	@echo "Module dir    : $(OBJ_DIR)"