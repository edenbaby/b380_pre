//###################################################################
//# utilities.h - Serial & Parallel 9-Point 2D Stencil Kernel		#
//# Description: Header file for utility functions					#
//###################################################################

#ifndef UTILITIES_H_
#define UTILITIES_H_

#include <stdio.h>

void malloc2D(double*** a, int jmax, int imax);
void setup2D(double*** a, int rows, int cols);
int validateGrid(int rows, int cols);
int validateFile(FILE* input);
double writeOutputFile(int* rows, int* cols, double** array, FILE* output);
double writeFile(int* rows, int* cols, double** array, FILE* output);

void stencil_9_point(int rows, int cols, double** A, double** B);
void stencil_5_point(int rows, int cols, double** A, double** B);

#endif /* UTILITIES_H_ */
