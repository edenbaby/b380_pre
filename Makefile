CC=mpicc
MCC=mpicc
CFLAGS=-g -Wall -Wstrict-prototypes -std=gnu99
LFLAGS=-lm -lpthread
PROGS=print-2d make-2d stencil-2d pth-stencil-2d mpi-stencil-2d
all:	$(PROGS)
print-2d:   utilities.o timer.h print-2d.o
	$(CC) $(LFLAGS) -o print-2d utilities.o print-2d.o
make-2d:   utilities.o timer.h make-2d.o
	$(CC) $(LFLAGS) -o make-2d utilities.o make-2d.o
stencil-2d:   utilities.o timer.h stencil-2d.o
	$(CC) $(LFLAGS) -o stencil-2d utilities.o stencil-2d.o
pth-stencil-2d:   utilities.o timer.h pth-stencil-2d.o
	$(CC) $(LFLAGS) -o pth-stencil-2d utilities.o pth-stencil-2d.o
mpi-stencil-2d:   utilities.o timer.h MyMPI.o mpi-stencil-2d.o
	$(MCC) $(LFLAGS) -o mpi-stencil-2d utilities.o MyMPI.o mpi-stencil-2d.o
MyMPI.0:   MyMPI.c MyMPI.h utilities.h
	$(MCC) $(CFLAGS) -c MyMPI.c
utilities.0:   utilities.c utilities.h
	$(MCC) $(CFLAGS) -c utilities.c
print-2d.0:   print-2d.c utilities.h
	$(CC) $(CFLAGS) -c print-2d.c
make-2d.0:   make-2d.c utilities.h
	$(CC) $(CFLAGS) -c make-2d.c
stencil-2d.0:   stencil-2d.c utilities.h
	$(CC) $(CFLAGS) -c stencil-2d.c
pth-stencil-2d.0:   utilities.h timer.h pth-stencil-2d.c
	$(CC) $(LFLAGS) -o pth-stencil-2d.c
mpi-stencil-2d.0:   mpi-stencil-2d.c timer.h MyMPI.h
	$(MCC) $(LFLAGS) -o mpi-stencil-2d.c
clean:
	rm -f *.o *.dat core* $(PROGS)
