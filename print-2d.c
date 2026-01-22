//#############################################################
//# print-2d.c - Serial & Parallel 9-Point 2D Stencil Kernel  #
//# Description: Prints a 2D array from a data file			  #
//#############################################################

#include "timer.h"
#include "utilities.h"
#include <stdio.h>
#include <stdlib.h>

int main (int argc, char *argv[]){
	double start, finish, elapsed;
	GET_TIME(start);
	// Usage
	if(argc != 2){
		printf("usage: %s <input_file>\n", argv[0]);
		return 1;
	}

	// Get info from input argument
	char *fileName = argv[1];

	// Reads data from file
	double startIO, finishIO, elapsedIO;
	GET_TIME(startIO);

	FILE *input = fopen(fileName,"r");
	if(validateFile(input) != 0){ return 3; }

	int argf[2];
	fread(argf, sizeof(int), 2, input);
	int rows = argf[0];
	int cols = argf[1];
	if(validateGrid(rows, cols) != 0){ return 2; }

	double data[rows*cols];
	fread(data, sizeof(double), rows*cols, input);
	fclose(input);

	GET_TIME(finishIO);
	elapsedIO = finishIO - startIO;

	// Prints data to console
	for (int i = 0; i < rows; i++)
	{
		for (int j = 0; j < cols; j++)
		{
			printf("%.2f   ", data[(i*cols)+j]);
		}
		printf("\n");
	}

	// Cleanup
	GET_TIME(finish);
	elapsed = finish - start;
	printf("Total time:         %f\n",elapsed);
	printf("Total compute time: %f\n",elapsed-elapsedIO);
	printf("Total I/O time:     %f\n",elapsedIO);
	return 0;
}
