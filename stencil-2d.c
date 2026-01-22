//#######################################################
//# stencil-2d.c - Serial 9-Point 2D Stencil Kernel		#
//# Description: Computes Stencil-Serial on 2D matrix	#
//# with a specifed number of iterations; represents	#
//# heat dissipation of a disk.							#
//#######################################################

//Imports
#include "timer.h"
#include "utilities.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Main
int main (int argc, char *argv[]){

	// Variables
	double start, finish, elapsed, startIO, finishIO, elapsedIO, **A, **B, **temp;
	int rows, cols, iterations, dimensions[2], numElements, retVal, stencil_type;

	GET_TIME(start);

	// Usage
	if(argc > 6 || argc < 5){
		printf("usage: %s <num_iterations> <stencil_type> <intput_file> <output_file> <all_iterations_file.raw (optional)>\n", argv[0]);
		return 1;
	}

	// Get info from input arguments
	iterations = atoi(argv[1]);
	stencil_type = atoi(argv[2]);
	char *inFileName = argv[3];
	char *outFileName = argv[4];
	char *allOutFileName;
	if(argc == 6){ 
		allOutFileName = argv[5];
		if(!strcmp(outFileName,allOutFileName)){
			printf("error: outfile and all-stacked-file are the same\n");
			return 5;
		}
	}

	// Reads from file to setup A
	GET_TIME(startIO);
	
	FILE *input = fopen(inFileName,"r");
	if(validateFile(input) != 0){ return 3; }

	// Read matrix dimensions, check if valid
	retVal = fread(dimensions, sizeof(int), 2, input);

	if(retVal != 2){
		printf("Error reading Matrix dimensions\n");
		return 2;
	}
	rows = dimensions[0];
	cols = dimensions[1];
	numElements = rows * cols;
	if(validateGrid(rows, cols) != 0){ return 2; }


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
	if(argc == 5){
		allOutput = fopen(allOutFileName,"w");

		if(allOutput == NULL){
			perror("Error: ");
			exit(1);
		}

		elapsedIO += writeFile(&rows, &cols, A, allOutput);
	}

	double start_calc, end_calc;
	GET_TIME(start_calc);
	for (int i = 0; i < iterations; i++)
	{
		if (stencil_type == 9) {
			stencil_9_point(rows, cols, A, B);
		} else if (stencil_type == 5) {
			stencil_5_point(rows, cols, A, B);
		} else {
			printf("Invalid stencil type. Please choose 5 or 9.\n");
			return 1;
		}
		// Output B
		if(argc == 5){ elapsedIO += writeFile(&rows, &cols, B, allOutput); }

		// Swap A and B
		temp = A;
		A = B;
		B = temp;
	}
	GET_TIME(end_calc);

	if(argc == 5){ 
		
		retVal = fclose(allOutput); 
	
		if(retVal != 0){
			printf("Error: allOut file not closed \n");
			return 2;
		}	
	}

	// Output final from A
	FILE *output = fopen(outFileName,"w");

	if(output == NULL){
		perror("Error: ");
		exit(1);
	}

	elapsedIO += writeOutputFile(&rows, &cols, A, output);

	// Cleanup
	retVal = fclose(output);

	if(retVal != 0){
		printf("Error: out file not closed \n");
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
