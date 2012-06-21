#include <mpi.h>
static int _MPI_nbr;
static int _MPI_me;
static int _MPI_num_open;
typedef struct {
         
   int fd;
   int file_ptr;
   int buffer;

} File_t;

static File_t _MPI_File_Table[128];

struct aiocb *aioptr[128];
struct aiocb aiobuffer[128];
struct aiocb aiobuffer1[128];
struct aiocb aiobuffer2[128];
  

