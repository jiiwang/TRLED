############################################################
# TRLED make include file: macOS (Clang + Apple Accelerate)
#
# Copy one of the platform templates to Make.inc before building:
#   cp Make.macos      Make.inc   # macOS + Apple Accelerate (default)
#   cp Make.linux      Make.inc   # Linux + reference BLAS/LAPACK or OpenBLAS
#   cp Make.mkl        Make.inc   # Intel oneAPI MKL (LP64)
#   cp Make.perlmutter Make.inc   # NERSC Perlmutter CPU (Cray LibSci)
############################################################

# Compilers and tools
CC      = cc
LOADER  = $(CC)
AR      = ar
ARFLAGS = rcs

# Compilation flags
# Required backend defines: LP64 Fortran BLAS, no s-step, 64-bit monotonic timer
DEFS    = -DBLAS -DTRLAN_NO_SSTEP -D__CLK_CLOCK
OPT     = -O3 -g -std=gnu11
DEBUG   = -Wall -Wextra

# Paths (TOP is set by the invoking Makefile)
TRLED   = $(TOP)/libtrled.a
INC     = -I$(TOP)/INC

# External libraries (LP64 32-bit integer BLAS and LAPACK)
BLAS    =
LAPACK  = -framework Accelerate
MATH    = -lm
LDFLAGS =
LIB     = $(LDFLAGS) $(LAPACK) $(BLAS) $(MATH)

# Library object files in SRC/
OBJ_BACKEND = dsort2.o dstqrb.o trlan.o trlaux.o trlcore.o restart.o trlmap.o trl_comm_none.o
OBJ_TRLED   = trled.o
OBJ         = $(OBJ_TRLED) $(OBJ_BACKEND)
