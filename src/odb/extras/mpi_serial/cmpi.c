#include <stdio.h>
#include <stdlib.h>
static void msg(const char *routine)
{
  fprintf(stderr,"Error in cmpi.c: Should not be calling the dummy C MPI-routine '%s'\n", routine);
#ifndef NO_ABORT
  abort();
  exit(1);
#endif
}
void mpi_iallgatherv_() { msg("mpi_iallgatherv_"); }
void mpi_ialltoallv_() { msg("mpi_ialltoallv_"); }
void mpi_ibcast_() { msg("mpi_ibcast_"); }
void mpi_waitany_() { msg("mpi_waitany_"); }
void mpi_type_size_() { msg("mpi_type_size_"); }
void mpi_type_size() { msg("mpi_type_size"); }
void MPI_Initialized() { msg("MPI_Initialized"); }
void MPI_Comm_rank() { msg("MPI_Comm_rank"); }
void MPI_Get_processor_name() { msg("MPI_Get_processor_name"); }
void mpi_get_processor_name_() { msg("mpi_get_processor_name_"); }
void mpi_get_processor_name() { msg("mpi_get_processor_name"); }
void MPI_Comm_split() { msg("MPI_Comm_split"); }
void MPI_Comm_size() { msg("MPI_Comm_size"); }
void MPI_Comm_free() { msg("MPI_Comm_free"); }


