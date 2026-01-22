//###############################################################
//# mpi-stencil-2d.c - Parallel (MPI) 9-Point 2D Stencil Kernel	#
//# Description: Computes Stencil Parallel MPI version on		#
//# 2D matrix with a specifed number of iterations; represents	#
//# heat dissipation of a disk.									#
//###############################################################

// Imports
#include "timer.h"
#include "utilities.h"
#include <mpi.h>
#include "MyMPI.h"
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Macros
#define MIN(a,b)		   ((a)<(b)?(a):(b))
#define BLOCK_LOW(id,p,n)  ((id)*(n)/(p))
#define BLOCK_HIGH(id,p,n) (BLOCK_LOW((id)+1,p,n)-1)
#define BLOCK_SIZE(id,p,n) \
					 (BLOCK_HIGH(id,p,n)-BLOCK_LOW(id,p,n)+1)
#define BLOCK_OWNER(j,p,n) (((p)*((j)+1)-1)/(n))
#define PTR_SIZE		   (sizeof(void*))
#define CEILING(i,j)	   (((i)+(j)-1)/(j)) 

typedef double dtype;
#define MPI_TYPE MPI_DOUBLE

// MPI Stencil-2D
void stencil(int id, double **A, double **B, int cols, int rows, int p, int iterations, 
			 int argc, char *allOutFileName, int debugLevel, double *elapsed_calc, int stencil_type){
	int my_first_row = BLOCK_LOW(id, p, rows);
	int my_last_row = BLOCK_HIGH(id, p, rows);
	int local_rows = BLOCK_SIZE(id, p, rows);

	if(debugLevel >= 1){ printf("id:%d\nfirst:%d\nlast:%d\n\n", id, my_first_row, my_last_row); }

	double *low;	/* Holds the broadcast row */
	low = (dtype *)malloc(cols * sizeof(dtype));
	
	if(low == NULL){
		perror("Error: ");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	
	double *high;	/* Holds the broadcast row */
	high = (dtype *)malloc(cols * sizeof(dtype));
	
	if(high == NULL){
		perror("Error: ");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	
	// Calculate new values and put in B
	for (int i = 0; i < iterations; i++){
		MPI_Status status;
		if((id != p-1 && id != 0) || (id == p-1 && p > 1)){
			if(MPI_Sendrecv(A[0], cols, MPI_DOUBLE, id-1, id-1, 
						low, cols, MPI_DOUBLE, id-1, id-1, MPI_COMM_WORLD, &status)
				!= MPI_SUCCESS){
				printf("error\n");
			}
		}
		if((id != p-1) || (id == 0 && p > 1)){
			if(MPI_Sendrecv(A[local_rows-1], cols, MPI_DOUBLE, id+1, id, 
						high, cols, MPI_DOUBLE, id+1, id, MPI_COMM_WORLD, &status)
				!= MPI_SUCCESS){
				printf("error\n");
			}
		}

		double start_calc, end_calc;
		GET_TIME(start_calc);

		if(debugLevel >= 2){ printf("start %d\n", id); }
		if(id == 0 && p > 1){
			for (int j = 1; j < local_rows; j++){
				if (j == local_rows - 1){
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
										A[j][k+1]	+ high[k+1]		+ high[k] +
										high[k-1] 	+ A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (A[j-1][k] + high[k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
				else{
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
										A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
										A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (A[j-1][k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
			}
		}
		else if (id != p-1){
			for (int j = 0; j < local_rows; j++){
				if(j == 0){
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	low[k-1] 	+ low[k]		+ low[k+1] +
										A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
										A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (low[k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
				else if(j == local_rows - 1){
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
										A[j][k+1]	+ high[k+1]		+ high[k] +
										high[k-1] 	+ A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (A[j-1][k] + high[k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
				else{
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
										A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
										A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (A[j-1][k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
			}
		}
		else if (id == p-1 && p > 1){
			for (int j = 0; j < local_rows - 1; j++){
				if(j == 0){
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	low[k-1] 	+ low[k]		+ low[k+1] +
										A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
										A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (low[k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
				else{
					for (int k = 1; k < cols - 1; k++){
						if (stencil_type == 9) {
							B[j][k] = (	A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
										A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
										A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
						} else {
							B[j][k] = (A[j-1][k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
						}
					}
				}
			}
		}
		else {
			for (int j = 1; j < my_last_row; j++){
				for (int k = 1; k < cols - 1; k++){
					if (stencil_type == 9) {
						B[j][k] = (	A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
									A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
									A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
					} else {
						B[j][k] = (A[j-1][k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
					}
				}
			}
		}
		if(debugLevel >= 2){ printf("math %d\n", id); }

		// Swap A and B
		double **temp = A;
		A = B;
		B = temp;

		GET_TIME(end_calc);
		*elapsed_calc += end_calc - start_calc;

		if(argc == 6){ write_row_striped_matrix (allOutFileName,(void **) A, MPI_TYPE, rows, cols, MPI_COMM_WORLD); }
		if(debugLevel >= 2){ printf("write %d\n\n", id); }
	}
} /* Pth_mat */

// Main
int main (int argc, char *argv[]){

	// Variables
	int id; // This process's id/rank
	int p; // Number of processes
	int retVal; // Return value for file error checking
	MPI_Init(&argc, &argv);
	
	MPI_Comm_rank(MPI_COMM_WORLD,&id);
	MPI_Comm_size(MPI_COMM_WORLD,&p);

	double start, finish, elapsed, elapsed_max;
	GET_TIME(start);
	
	// Usage
	if(id == 0){ // Print usage for the program if a different number of arguements
		if(argc < 6 || argc > 7){
			printf("usage: %s <num iter> <stencil_type> <infile> <outfile> <debug level> <all-stacked-file-name.raw (optional)>\n", argv[0]);
			MPI_Finalize();
			return 0;
		}
	}
	else{ // If incorrect arguements return and let rank 0 print usage
		if(argc < 6 || argc > 7){
			MPI_Finalize();
			return 0;
		}
	}

	// Get info from input arguments
	int iterations = atoi(argv[1]);
	int stencil_type = atoi(argv[2]);
	char *inFileName = argv[3];
	char *outFileName = argv[4];
	int debugLevel = atoi(argv[5]);
	char *allOutFileName;
	if(argc == 7){ 
		allOutFileName = argv[6];
		if(!strcmp(outFileName,allOutFileName)){
			printf("error: outfile and all-stacked-file are the same\n");
			MPI_Finalize();
		}
	}

	// Reads from file to setup A
	double startIO, finishIO, elapsedIO, maxIO;
	GET_TIME(startIO);
	
	double **A;
	dtype *storage; /* Local portion of array elements */
	int *rows = malloc(sizeof(int));
	int *cols = malloc(sizeof(int));
	
	read_row_striped_matrix(inFileName, (void *)&A, (void *)&storage, MPI_TYPE, rows, cols, MPI_COMM_WORLD);

	if(validateGrid(*rows, *cols) == 1){ MPI_Abort(MPI_COMM_WORLD, 1); }
	if(*rows-2 < p){ MPI_Abort(MPI_COMM_WORLD, 1); }

	// Ouput initial state of A
	if(!id){ remove(allOutFileName); }
	if(argc == 6){ write_row_striped_matrix (allOutFileName,(void **) A, MPI_TYPE, *rows, *cols, MPI_COMM_WORLD); }

	GET_TIME(finishIO);
	elapsedIO = finishIO - startIO;
	if(debugLevel == 1){ printf("%f seconds init IO id:%d\n",elapsedIO, id); }

	// Setup B
	double **B;
	malloc2D(&B, *rows, *cols);
	if(B == NULL){ MPI_Abort(MPI_COMM_WORLD, 1); }
	setup2D(&B, *rows, *cols);

	MPI_Barrier(MPI_COMM_WORLD);

	double calc_time = 0;
	double calc_end, calc_start, max_calc;
	GET_TIME(calc_start);
	stencil(id, A, B, *cols, *rows, p, iterations, argc, allOutFileName, debugLevel, &calc_time, stencil_type);
	if(debugLevel == 1){ printf("%f seconds calc id:%d\n",calc_time, id); }
	if(iterations%2==1){
		double **temp = A;
		A = B;
		B = temp;
	}
	GET_TIME(calc_end);
	elapsedIO += calc_end - calc_start - calc_time;
	if(debugLevel == 1){ printf("%f seconds IO during calc id:%d\n",elapsedIO, id); }
	MPI_Reduce(&calc_time, &max_calc, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
	
	GET_TIME(startIO);
	// Write finished array to out file
	if(!id){
		FILE *output = fopen(outFileName, "w");
		
		retVal = fwrite(rows, sizeof(int), 1, output);
		if(retVal == 0){
			printf("Error writing row dimension\n");
		}
		retVal = fwrite(cols, sizeof(int), 1, output);
		if(retVal == 0){
			printf("Error writing col dimension\n");
		}
		
		retVal = fclose(output);
		if(retVal != 0){
			printf("Error: out file not closed \n");
		}	
		
	}
	write_row_striped_matrix (outFileName,(void **) A, MPI_TYPE, *rows, *cols, MPI_COMM_WORLD);
	GET_TIME(finishIO);
	elapsedIO += finishIO - startIO;
	if(debugLevel == 1){ printf("%f seconds writing output id:%d\n",(finishIO - startIO), id); }
	MPI_Reduce(&elapsedIO, &maxIO, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
	GET_TIME(finish);
	elapsed = finish - start;
	MPI_Reduce(&elapsed, &elapsed_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
	if(id == 0){
		printf("Total time:         %f\n",elapsed_max);
		printf("Max compute time:   %f\n",max_calc);
		printf("Max I/O time:       %f\n",maxIO);
	}
	free(A);
	free(B);

	MPI_Finalize();
}
