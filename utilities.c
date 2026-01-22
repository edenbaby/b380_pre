//###################################################################
//# utilities.c - Serial & Parallel 9-Point 2D Stencil Kernel 		#
//# Description: File for utility functions 						#
//###################################################################

#include "timer.h"
#include "utilities.h"
#include <stdio.h>
#include <stdlib.h>

// Malloc 2D Array
void malloc2D(double*** a, int jmax, int imax) {
	double** x = (double**)malloc(jmax*sizeof(double*) + (long)jmax*(long)imax*sizeof(double));

	if(x == NULL){
		perror("Error: malloc2d");
	}

	x[0] = (double*)x + jmax;

	for (int j = 1; j < jmax; j++)
	{
		x[j] = x[j-1] + imax;
	}
	
	*a = x;
	
}

// Fills 2D Array with 0 except for left and right most columns set as 1
void setup2D(double*** a, int rows, int cols){
	double **x = *a;
	for (int i = 0; i < rows; i++)
	{
		for (int j = 0; j < cols; j++)
		{
			if (j == 0 || j == cols - 1){
				x[i][j] = 1;
			}
			else if (i == 0 || i == rows - 1){
				x[i][j] = 0;
			}
		}
	}
}

// Checks if rows and columns meet a minimum
int validateGrid(int rows, int cols){
	if(rows < 3 || cols < 3){
		printf("minimum 3 rows, 3 columns\n");
		return 1;
	}
	return 0;
}

// Checks if a file exists
int validateFile(FILE* input){
	if(!input){
		printf("input file does not exist\n");
		return 1;
	}
	return 0;
}

// Writes an array to a file, plus the number of rows and columns, returns time elapsed
double writeOutputFile(int* rows, int* cols, double** array, FILE* output){
	double start, finish, elapsed;
	int retVal;
	GET_TIME(start);

	retVal = fwrite(rows, sizeof(int), 1, output);
	if(retVal == 0){
		printf("Error writing row dimension\n");
	}
	retVal = fwrite(cols, sizeof(int), 1, output);
	if(retVal == 0){
		printf("Error writing col dimension\n");
	}
	
	writeFile(rows, cols, array, output);

	GET_TIME(finish);
	elapsed = finish - start;
	return elapsed;
}

void stencil_9_point(int rows, int cols, double** A, double** B) {
	for (int i = 1; i < rows - 1; i++) {
		for (int j = 1; j < cols - 1; j++) {
			B[i][j] = (A[i - 1][j - 1] + A[i - 1][j] + A[i - 1][j + 1] +
					   A[i][j - 1] + A[i][j] + A[i][j + 1] +
					   A[i + 1][j - 1] + A[i + 1][j] + A[i + 1][j + 1]) / 9;
		}
	}
}

void stencil_5_point(int rows, int cols, double** A, double** B) {
	for (int i = 1; i < rows - 1; i++) {
		for (int j = 1; j < cols - 1; j++) {
			B[i][j] = (A[i - 1][j] + A[i][j - 1] + A[i][j] + A[i][j + 1] + A[i + 1][j]) / 5;
		}
	}
}


// Writes an array to a file, returns time elapsed
double writeFile(int* rows, int* cols, double** array, FILE* output){
	double start, finish, elapsed;
	GET_TIME(start);

	int totalWritten = 0;
	for (int i = 0; i < rows[0]; i++)
	{
		totalWritten += fwrite(array[i], sizeof(double), cols[0], output);
	}
	if(totalWritten == 0){
		printf("Error writing matrix contents to file\n");
	}

	GET_TIME(finish);
	elapsed = finish - start;
	return elapsed;
}
