//###################################################################
//# pth-stencil-2d.c - Parallel (Pthread) 9-Point 2D Stencil Kernel	#
//# Description: Computes Stencil Parallel Pthread version on		#
//# 2D matrix with a specifed number of iterations; represents		#
//# heat dissipation of a disk.										#
//###################################################################

// Imports
#include "timer.h"
#include "utilities.h"
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(PTHREAD_BARRIER_H)
#define PTHREAD_BARRIER_H

#include <pthread.h>
#include <errno.h>

typedef struct {
    int count;
    int trip_count;
    pthread_mutex_t mutex;
    pthread_cond_t cond;
} pthread_barrier_t;

int pthread_barrier_init(pthread_barrier_t *barrier, const void *attr, int count) {
    if (count == 0) {
        errno = EINVAL;
        return -1;
    }
    if (pthread_mutex_init(&barrier->mutex, 0) < 0) {
        return -1;
    }
    if (pthread_cond_init(&barrier->cond, 0) < 0) {
        pthread_mutex_destroy(&barrier->mutex);
        return -1;
    }
    barrier->trip_count = count;
    barrier->count = 0;
    return 0;
}

int pthread_barrier_destroy(pthread_barrier_t *barrier) {
    pthread_cond_destroy(&barrier->cond);
    pthread_mutex_destroy(&barrier->mutex);
    return 0;
}

int pthread_barrier_wait(pthread_barrier_t *barrier) {
    pthread_mutex_lock(&barrier->mutex);
    ++(barrier->count);
    if (barrier->count >= barrier->trip_count) {
        barrier->count = 0;
        pthread_cond_broadcast(&barrier->cond);
        pthread_mutex_unlock(&barrier->mutex);
        return 1;
    } else {
        pthread_cond_wait(&barrier->cond, &barrier->mutex);
        pthread_mutex_unlock(&barrier->mutex);
        return 0;
    }
}

#endif // PTHREAD_BARRIER_H

// Macros
#define MIN(a,b)		   ((a)<(b)?(a):(b))
#define BLOCK_LOW(id,p,n)  ((id)*(n)/(p))
#define BLOCK_HIGH(id,p,n) (BLOCK_LOW((id)+1,p,n)-1)
#define BLOCK_SIZE(id,p,n) \
					 (BLOCK_HIGH(id,p,n)-BLOCK_LOW(id,p,n)+1)
#define BLOCK_OWNER(j,p,n) (((p)*((j)+1)-1)/(n))
#define PTR_SIZE		   (sizeof(void*))
#define CEILING(i,j)	   (((i)+(j)-1)/(j)) 

// Thread struct
struct ThreadData
{
	int myRank;
	double **A;
	double **B;
	int rows;
	int cols;
	int numThreads;
	pthread_barrier_t *work_barrier;
	int iterations;
	int argc;
	FILE *allOutput;
	int debug;
	double *elapsedIO;
	int stencil_type;
};

// Parallelized Stencil-2D 
void *Pth_mat(void *input){

	// Variables
	struct ThreadData *data = input;
	double **A = data->A;
	double **B = data->B;
	double **temp;
	int rows = data->rows - 2;
	int cols = data->cols;
	int debug = data->debug;
	int my_first_row = BLOCK_LOW(data->myRank, data->numThreads, rows);
	int my_last_row = BLOCK_HIGH(data->myRank, data->numThreads, rows);
	
	if(debug >= 1){ printf("first:%d\nlast:%d\n", my_first_row, my_last_row); }
	rows += 2;

	// Calculate new values and put in B
	for (int i = 0; i < data->iterations; i++){
		if(debug >= 2){ printf("start %d\n", data->myRank); }
		for (int j = 1 + my_first_row; j <= 1 + my_last_row; j++){
			for (int k = 1; k < cols - 1; k++){
					if (data->stencil_type == 9) { // 9-point
						B[j][k] = ( A[j-1][k-1] + A[j-1][k]		+ A[j-1][k+1] +
										A[j][k+1]	+ A[j+1][k+1]	+ A[j+1][k] +
										A[j+1][k-1] + A[j][k-1]		+ A[j][k])/9.0;
					} else { // 5-point
						B[j][k] = (A[j-1][k] + A[j+1][k] + A[j][k-1] + A[j][k+1] + A[j][k]) / 5.0;
					}
				}
		}
		if(debug >= 2){ printf("math %d\n", data->myRank); }

		//Wait for all threads to finish math
		int status = pthread_barrier_wait(data->work_barrier);
		if(debug >= 2){ printf("status: %d", status); }

		//Have one thread write to the all file if necessary
		if (status != 0)
		{
			if(data->argc == 8){ *data->elapsedIO += writeFile(&rows, &cols, B, data->allOutput); }
			if(debug >= 2){ printf("write %d\n\n", data->myRank); }
		}

		// Swap A and B
		temp = A;
		A = B;
		B = temp;
	}

	return NULL;
} /* Pth_mat */

//Main
int main (int argc, char *argv[]){
	double start, finish, elapsed, startIO, finishIO, elapsedIO, **A, **B;
	int rows, cols, iterations, numElements, debugLevel, numThreads, dimensions[2], retVal, stencil_type;
	GET_TIME(start);
	// Usage
	if(argc < 7 || argc > 8){
		printf("usage: %s <num iter> <stencil_type> <infile> <outfile> <debug level> <num threads> <all-stacked-file-name.raw (optional)>\n", argv[0]);
		return 1;
	}

	// Get info from input arguments
	iterations = atoi(argv[1]);
	stencil_type = atoi(argv[2]);
	char *inFileName = argv[3];
	char *outFileName = argv[4];
	debugLevel = atoi(argv[5]);
	numThreads = atoi(argv[6]);
	char *allOutFileName;
	if(argc == 8){ 
		allOutFileName = argv[7];
		if(!strcmp(outFileName,allOutFileName)){
			printf("error: outfile and all-stacked-file are the same\n");
			return 5;
		}
	}

	// Reads from file to setup A
	GET_TIME(startIO);
	
	FILE *input = fopen(inFileName,"r");
	if(validateFile(input) != 0){ return 3; }

	retVal = fread(dimensions, sizeof(int), 2, input);

	if(retVal != 2){
		printf("Error reading Matrix dimensions\n");
		return 2;
	}
	rows = dimensions[0];
	cols = dimensions[1];
	numElements = rows * cols;
	if(validateGrid(rows, cols) != 0){ return 2; }

	if(numThreads > rows - 2 || numThreads < 1){
		printf("The number of threads must be at least 1 and less than the number of rows-2\n");
		return 1;
	}

	// Allocate space for A, read contents of matrix
	malloc2D(&A, rows, cols);
	if(A == NULL){ exit(1); }
	
	retVal = fread(A[0], sizeof(double), numElements, input);

	if(retVal != numElements){
		printf("Error reading Matrix contents\n");
		return 2;
	}

	// Close input file
	retVal = fclose(input);
	if(retVal != 0){
		printf("Error: input file not closed \n");
		return 2;
	}

	GET_TIME(finishIO);
	elapsedIO = finishIO - startIO;

	// Setup B
	malloc2D(&B, rows, cols);
	if(B == NULL){ exit(1); }
	setup2D(&B, rows, cols);

	// Ouput initial state of A
	FILE *allOutput;
	if(argc == 8){
		allOutput = fopen(allOutFileName,"w");

		if(allOutput == NULL){
			perror("Error: ");
			exit(1);
		}

		elapsedIO += writeFile(&rows, &cols, A, allOutput);
	}

	pthread_barrier_t *work_barrier = malloc(sizeof(pthread_barrier_t));

	if(work_barrier == NULL){
		perror("Error: ");
			exit(1);
	}

	int status = pthread_barrier_init(work_barrier, NULL, numThreads);
	if(status != 0) { exit(5); }

	int thread;
	pthread_t *thread_handles;
	thread_handles = malloc(numThreads * sizeof(pthread_t));

	if(thread_handles == NULL){
		perror("Error: ");
			exit(1);
	}

	double start_calc, end_calc;
	GET_TIME(start_calc);

	for (thread = 0; thread < numThreads; thread++){
		struct ThreadData *data = malloc(sizeof(struct ThreadData));

		if(data == NULL){
		perror("Error: ");
		exit(1);
	}

		data->myRank = thread;
		data->A = A;
		data->B = B;
		data->cols = cols;
		data->rows = rows;
		data->numThreads = numThreads;
		data->work_barrier = work_barrier;
		data->iterations = iterations;
		data->argc = argc;
		data->allOutput = allOutput;
		data->debug = debugLevel;
		data->elapsedIO = &elapsedIO;
		data->stencil_type = stencil_type;
		pthread_create(&thread_handles[thread], NULL,
					Pth_mat, (void *)data);
	}
		
	for (thread = 0; thread < numThreads; thread++){
		pthread_join(thread_handles[thread], NULL);
	}
	if(iterations%2==1){
		double **temp = A;
		A = B;
		B = temp;
	}
	GET_TIME(end_calc);

	if(argc == 7){ 
		retVal = fclose(allOutput); 

		if(retVal != 0){
			printf("Error: allOut file not closed \n");
			return 2;
		}	
	}

	// Output final from A
	FILE *output = fopen(outFileName,"w");

	elapsedIO += writeOutputFile(&rows, &cols, A, output);

	// Cleanup
	retVal = fclose(output);

	if(retVal != 0){
		printf("Error: allOut file not closed \n");
		return 2;
	}	


	free(A);
	free(B);

	GET_TIME(finish);
	elapsed = finish - start;
	printf("Total time:         %f\n",elapsed);
	printf("Total compute time: %f\n",end_calc-start_calc);
	printf("Total I/O time:     %f\n",elapsedIO);
	return 0;
}
