# Needs an MPI C compiler and FFTW 3 with MPI support.
#   Debian/Ubuntu:  apt install libopenmpi-dev libfftw3-dev libfftw3-mpi-dev
#   clusters:       load the OpenMPI and FFTW (MPI) modules
# For a program that must run on several types of processors, use  make ARCH=
CC   = mpicc
ARCH = -march=native
CFLAGS = -std=gnu99 -O3 $(ARCH) -ffast-math -fno-finite-math-only -Wall -Wno-misleading-indentation
LIBS = -lfftw3_mpi -lfftw3 -lm

boussinesq: boussinesq.c
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)

.PHONY: clean
clean:
	rm -f boussinesq
