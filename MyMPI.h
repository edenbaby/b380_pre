//###################################################################
//# MyMPI.h - MPI header file for mpi-stencil-2d					#
//# Description: Uses Textbook Author Michael J. Quinn's MyMPI as	#
//# a base to base template, functions were altered to work for		#
//# mpi-stencil-2d.													#
//###################################################################

/************************* MACROS **************************/

#define DATA_MSG		   0
#define PROMPT_MSG		 1
#define RESPONSE_MSG	   2

#define OPEN_FILE_ERROR	-1
#define MALLOC_ERROR	   -2
#define TYPE_ERROR		 -3

#define MIN(a,b)		   ((a)<(b)?(a):(b))
#define BLOCK_LOW(id,p,n)  ((id)*(n)/(p))
#define BLOCK_HIGH(id,p,n) (BLOCK_LOW((id)+1,p,n)-1)
#define BLOCK_SIZE(id,p,n) \
					 (BLOCK_HIGH(id,p,n)-BLOCK_LOW(id,p,n)+1)
#define BLOCK_OWNER(j,p,n) (((p)*((j)+1)-1)/(n))
#define PTR_SIZE		   (sizeof(void*))
#define CEILING(i,j)	   (((i)+(j)-1)/(j))



/***************** MISCELLANEOUS FUNCTIONS *****************/
int get_size(MPI_Datatype t);


/****************** INPUT FUNCTIONS ************************/

void read_row_striped_matrix (char *, void ***, void **,
		MPI_Datatype, int *, int *, MPI_Comm);


/****************** OUTPUT FUNCTIONS ***********************/

void print_row_striped_matrix (void **, MPI_Datatype, int,
		int, MPI_Comm);
void write_row_striped_matrix (char *, void **, MPI_Datatype, int, 
		int, MPI_Comm);

