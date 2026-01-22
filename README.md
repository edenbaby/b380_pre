# Stencil Project

# For openmpi
sudo apt-get install openmpi-bin openmpi-doc libopenmpi-dev 

# Run makefile in the folder
make

## Main Programs	| Usage Statements
- make-2d.c			| ./make-2d <numRows> <numCols> <outFile>
- print-2d.c		| ./print-2d <outFile>
- stencil-2d.c		| ./stencil-2d <numIterations> <stencil type> <inFile> <outFile> <allIterationsFile - optional>
- pth-stencil-2d.c	| ./pth-stencil-2d <numIterations> <stencil type> <inFile> <outFile> <debug (0|1)> <numThreads> <allIterationsFile - optional>
- mpi-stencil-2d	| mpirun -np <numOfProcessors> ./mpi-stencil-2d <numIterations> <stencil type> <inFile> <outFile> <debug (0|1)> <allIterationsFile - optional>
- graphs.py			| python3 graphs.py
##

## NOTE 
- Make-2d numRows and numColumns must be greater than 3
- Print-2d should only be used on smaller matrices for legibility, < 10-15 for example
- It's better to run pth-stencil-2d or mpi-stencil-2d over its serial version except when the numThreads or -np is equal to 1. If they're 1 run stencil-2d
- graphs.py can only be executed after the bash script returns pth-mpi-stencil.out