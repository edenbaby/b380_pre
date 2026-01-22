//###################################################################
//# MyMPI.c - MPI functions for mpi-stencil-2d 						#
//# Description: Uses Textbook Author Michael J. Quinn's MyMPI as   #
//# a base to base template, functions were altered to work	for		#
//# mpi-stencil-2d.													#
//###################################################################

// Imports
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include "MyMPI.h"
#include "utilities.h"

/***************** MISCELLANEOUS FUNCTIONS *****************/

/*
 *   Given MPI_Datatype 't', function 'get_size' returns the
 *   size of a single datum of that data type.
 */

int get_size(MPI_Datatype t)
{
	if (t == MPI_BYTE)
		return sizeof(char);
	if (t == MPI_DOUBLE)
		return sizeof(double);
	if (t == MPI_FLOAT)
		return sizeof(float);
	if (t == MPI_INT)
		return sizeof(int);
	printf("Error: Unrecognized argument to 'get_size'\n");
	fflush(stdout);
	MPI_Abort(MPI_COMM_WORLD, TYPE_ERROR);
	return 1;
}

/*
 *   Function 'my_malloc' is called when a process wants
 *   to allocate some space from the heap. If the memory
 *   allocation fails, the process prints an error message
 *   and then aborts execution of the program.
 */

void *my_malloc(
	int id,	   /* IN - Process rank */
	long bytes) /* IN - Bytes to allocate */
{
	void *buffer;
	if ((buffer = malloc((size_t)bytes)) == NULL)
	{
		printf("Error: Malloc failed for process %d\n", id);
		fflush(stdout);
		MPI_Abort(MPI_COMM_WORLD, MALLOC_ERROR);
	}
	return buffer;
}

/********************* INPUT FUNCTIONS *********************/

/*
 *   Process p-1 opens a file and inputs a two-dimensional
 *   matrix, reading and distributing blocks of rows to the
 *   other processes.
 */

void read_row_striped_matrix(
	char *s,			/* IN - File name */
	void ***subs,		/* OUT - 2D submatrix indices */
	void **storage,		/* OUT - Submatrix stored here */
	MPI_Datatype dtype, /* IN - Matrix element type */
	int *m,				/* OUT - Matrix rows */
	int *n,				/* OUT - Matrix cols */
	MPI_Comm comm)		/* IN - Communicator */
{
	long datum_size; /* Size of matrix element */
	int i;
	int id;			   /* Process rank */
	FILE *infileptr;   /* Input file pointer */
	long local_rows;	   /* Rows on this proc */
	void **lptr;	   /* Pointer into 'subs' */
	int p;			   /* Number of processes */
	void *rptr;		   /* Pointer into 'storage' */
	MPI_Status status; /* Result of receive */
	int retVal;		   /* Return value for file functions */

	MPI_Comm_size(comm, &p);
	MPI_Comm_rank(comm, &id);
	datum_size = get_size(dtype);

	/* Process p-1 opens file, reads size of matrix,
	   and broadcasts matrix dimensions to other procs */

	if (id == (p - 1))
	{
		infileptr = fopen(s, "r");
		if (infileptr == NULL)
			*m = 0;
		else
		{
			retVal = fread(m, sizeof(int), 1, infileptr);
			if (retVal != 1) {
				printf("Error reading Row # \n");
				MPI_Abort(MPI_COMM_WORLD, 1);
			}
			retVal = fread(n, sizeof(int), 1, infileptr);
			if (retVal != 1) {
				printf("Error reading Col # \n");
				MPI_Abort(MPI_COMM_WORLD, 1);
			}
		}
	}
	MPI_Bcast(m, 1, MPI_INT, p - 1, comm);

	if (!(*m))
		MPI_Abort(MPI_COMM_WORLD, OPEN_FILE_ERROR);

	MPI_Bcast(n, 1, MPI_INT, p - 1, comm);

	local_rows = BLOCK_SIZE(id, p, *m);

	/* Dynamically allocate matrix. Allow double subscripting
	   through 'a'. */

	*storage = (void *)my_malloc(id,
								 (long)local_rows * (long)*n * (long)datum_size);
	*subs = (void **)my_malloc(id, (long)local_rows * (long)PTR_SIZE);

	lptr = (void *)&(*subs[0]);
	rptr = (void *)*storage;
	for (i = 0; i < local_rows; i++)
	{
		*(lptr++) = (void *)rptr;
		rptr += *n * datum_size;
	}

	/* Process p-1 reads blocks of rows from file and
	   sends each block to the correct destination process.
	   The last block it keeps. */

	if (id == (p - 1))
	{
		for (i = 0; i < p - 1; i++)
		{
			retVal = fread(*storage, datum_size,
					  BLOCK_SIZE(i, p, *m) * *n, infileptr);
			if(retVal == 0){ printf("error reading"); }
			MPI_Send(*storage, BLOCK_SIZE(i, p, *m) * *n, dtype,
					 i, DATA_MSG, comm);
		}
		retVal = fread(*storage, datum_size, local_rows * *n,
				  infileptr);
		if(retVal == 0){ printf("error reading"); }
		
		retVal = fclose(infileptr);
		
		if(retVal != 0){
			printf("Error: out file not closed \n");
			MPI_Abort(MPI_COMM_WORLD, 1);
		}	
	}
	else
		MPI_Recv(*storage, local_rows * *n, dtype, p - 1,
				 DATA_MSG, comm, &status);
}



/******************** OUTPUT FUNCTIONS ********************/

/*
 *   Print elements of a doubly-subscripted array.
 */

void print_submatrix(
	void **a,			/* OUT - Doubly-subscripted array */
	MPI_Datatype dtype, /* OUT - Type of array elements */
	int rows,			/* OUT - Matrix rows */
	int cols)			/* OUT - Matrix cols */
{
	for (int i = 0; i < rows; i++){
		for (int j = 0; j < cols; j++){
			if (dtype == MPI_DOUBLE){ printf("%6.3f ", ((double **)a)[i][j]); }
			else{
				if (dtype == MPI_FLOAT){ printf("%6.3f ", ((float **)a)[i][j]); }
				else if (dtype == MPI_INT){ printf("%6d ", ((int **)a)[i][j]); }
			}
		}
		putchar('\n');
	}
}

/*
 *   Write elements of a doubly-subscripted array.
 */

void write_submatrix(
	char *s,			/* IN – output filename */
	void **a,			/* OUT - Doubly-subscripted array */
	MPI_Datatype dtype, /* OUT - Type of array elements */
	int rows,			/* OUT - Matrix rows */
	int cols,			/* OUT - Matrix cols */
	FILE *output)			
{
	int totalWritten = 0;
	for (int i = 0; i < rows; i++){
		totalWritten += fwrite(a[i], get_size(dtype), cols, output);
	}
	if(totalWritten == 0){ printf("unable to write to file\n"); }
}



/*
 *   Print a matrix that is distributed in row-striped
 *   fashion among the processes in a communicator.
 */

void print_row_striped_matrix(
	void **a,			/* IN - 2D array */
	MPI_Datatype dtype, /* IN - Matrix element type */
	int m,				/* IN - Matrix rows */
	int n,				/* IN - Matrix cols */
	MPI_Comm comm)		/* IN - Communicator */
{
	MPI_Status status; /* Result of receive */
	void *bstorage;	   /* Elements received from
						  another process */
	void **b;		   /* 2D array indexing into
						  'bstorage' */
	int datum_size;	   /* Bytes per element */
	int i;
	int id;				/* Process rank */
	int local_rows;		/* This proc's rows */
	int max_block_size; /* Most matrix rows held by
						   any process */
	int prompt;			/* Dummy variable */
	int p;				/* Number of processes */

	MPI_Comm_rank(comm, &id);
	MPI_Comm_size(comm, &p);
	local_rows = BLOCK_SIZE(id, p, m);
	if (!id){
		print_submatrix(a, dtype, local_rows, n);
		if (p > 1){
			datum_size = get_size(dtype);
			max_block_size = BLOCK_SIZE(p - 1, p, m);
			bstorage = my_malloc(id, (long)max_block_size * (long)n * (long)datum_size);
			b = (void **)my_malloc(id, (long)max_block_size * (long)PTR_SIZE);
			b[0] = bstorage;

			for (i = 1; i < max_block_size; i++){
				b[i] = b[i - 1] + n * datum_size;
			}
			for (i = 1; i < p; i++){
				MPI_Send(&prompt, 1, MPI_INT, i, PROMPT_MSG, MPI_COMM_WORLD);
				MPI_Recv(bstorage, BLOCK_SIZE(i, p, m) * n, dtype, i, RESPONSE_MSG, MPI_COMM_WORLD, &status);
				print_submatrix(b, dtype, BLOCK_SIZE(i, p, m), n);
			}
			free(b);
			free(bstorage);
		}
		putchar('\n');
	}
	else{
		MPI_Recv(&prompt, 1, MPI_INT, 0, PROMPT_MSG, MPI_COMM_WORLD, &status);
		MPI_Send(*a, local_rows * n, dtype, 0, RESPONSE_MSG, MPI_COMM_WORLD);
	}
}

void write_row_striped_matrix(
	char *s,			/* IN – output filename */
	void **a,			/* IN - 2D array */
	MPI_Datatype dtype, /* IN - Matrix element type */
	int m,				/* IN - Matrix rows */
	int n,				/* IN - Matrix cols */
	MPI_Comm comm)		/* IN - Communicator */
{
	MPI_Status status; /* Result of receive */
	void *bstorage;	   /* Elements received from
						  another process */
	void **b;		   /* 2D array indexing into
						  'bstorage' */
	int datum_size;	   /* Bytes per element */
	int i;
	int id;				/* Process rank */
	int local_rows;		/* This proc's rows */
	int max_block_size; /* Most matrix rows held by
						   any process */
	int prompt;			/* Dummy variable */
	int p;				/* Number of processes */

	MPI_Comm_rank(comm, &id);
	MPI_Comm_size(comm, &p);
	local_rows = BLOCK_SIZE(id, p, m);
	if (!id){
		FILE *output = fopen(s,"a");
		write_submatrix(s, a, dtype, local_rows, n, output); // Write own rows to out file
		if (p > 1){ // If more than 1 process, loop through and write each
			datum_size = get_size(dtype);
			max_block_size = BLOCK_SIZE(p - 1, p, m);
			bstorage = my_malloc(id, (long)max_block_size * (long)n * (long)datum_size);
			b = (void **)my_malloc(id, (long)max_block_size * (long)PTR_SIZE);
			b[0] = bstorage;
			for (i = 1; i < max_block_size; i++){
				b[i] = b[i - 1] + n * datum_size;
			}
			for (i = 1; i < p; i++){
				MPI_Send(&prompt, 1, MPI_INT, i, PROMPT_MSG, MPI_COMM_WORLD);
				MPI_Recv(bstorage, BLOCK_SIZE(i, p, m) * n, dtype, i, RESPONSE_MSG, MPI_COMM_WORLD, &status);
				write_submatrix(s, b, dtype, BLOCK_SIZE(i, p, m), n, output);
			}
			free(b);
			free(bstorage);
		}
		fclose(output);
	}
	else{
		MPI_Recv(&prompt, 1, MPI_INT, 0, PROMPT_MSG, MPI_COMM_WORLD, &status);
		MPI_Send(*a, local_rows * n, dtype, 0, RESPONSE_MSG, MPI_COMM_WORLD);
	}
}
