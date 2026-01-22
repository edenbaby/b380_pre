//###########################################################
//# make-2d.c - Serial & Parallel 9-Point 2D Stencil Kernel	#
//# Description: Makes a 2D matrix of doubles with a		#
//# specified number of rows and columns; left-most &		#
//# right-most columns intialized 1, rest as 0				#
//###########################################################

// Imports
#include "timer.h"
#include "utilities.h"
#include <stdio.h>
#include <stdlib.h>

// Main
int main (int argc, char *argv[]){
	
	// Variables
	double start, finish, elapsed, startIO, finishIO, elapsedIO, **A;
	int rows, cols, retVal;
	FILE *output;
	
	GET_TIME(start);
	
	// Usage
	if(argc != 4){
		printf("Usage: ./make-2d <rows> <cols> <output_file>\n");
		return 1;
	}
	
	// Get matrix dimensions, check if valid
	rows = atoi(argv[1]);
	cols = atoi(argv[2]);
	if(validateGrid(rows, cols) != 0){ return 2; }

	//Initailize Matrix
	malloc2D(&A, rows, cols);
	if(A == NULL){ exit(1); }
	for (int i = 0; i < rows; i++)
	{
		for (int j = 0; j < cols; j++)
		{
			if (j == 0 || j == cols - 1){
				A[i][j] = 1;
			}
			else{
				A[i][j] = 0;
			}
		}
	}

	GET_TIME(startIO);

	// Write output file, open and check for error
	output = fopen(argv[3],"w");

	if(output == NULL){
		perror("Error: ");
		exit(1);
	}
	writeOutputFile(&rows, &cols, A, output);
	
	// Close file, check if closed
	retVal = fclose(output);

	if(retVal != 0){
		printf("Error: out file not closed \n");
		return 2;
	}

	GET_TIME(finishIO);
	elapsedIO = finishIO - startIO;

	// Cleanup
	free(A);
	GET_TIME(finish);
	elapsed = finish - start;
	printf("Total time:         %f\n",elapsed);
	printf("Total compute time: %f\n",elapsed-elapsedIO);
	printf("Total I/O time:     %f\n",elapsedIO);
	return 0;
}
