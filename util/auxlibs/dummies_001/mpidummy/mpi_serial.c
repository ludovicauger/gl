#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
mpi_abort_()
{
  fprintf(stderr,"ABORT called by mpi_abort_()@%s\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_alltoallv_()
{
  fprintf(stderr,"mpi_alltoallv_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_bsend_()
{
  fprintf(stderr,"mpi_bsend_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_cart_coords_()
{
  fprintf(stderr,"mpi_cart_coords_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_cart_create_()
{
  fprintf(stderr,"mpi_cart_create_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_cart_rank_()
{
  fprintf(stderr,"mpi_cart_rank_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_cart_sub_()
{
  fprintf(stderr,"mpi_cart_sub_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_comm_create_()
{
  fprintf(stderr,"mpi_comm_create_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_comm_group_()
{
  fprintf(stderr,"mpi_comm_group_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_error_string_()
{
  fprintf(stderr,"mpi_error_string_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_file_close_()
{
  fprintf(stderr,"mpi_file_close_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_file_open_()
{
  fprintf(stderr,"mpi_file_open_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_get_count_()
{
  fprintf(stderr,"mpi_get_count_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_group_incl_()
{
  fprintf(stderr,"mpi_group_incl_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_iprobe_()
{
  fprintf(stderr,"mpi_iprobe_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_irecv_()
{
  fprintf(stderr,"mpi_irecv_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_isend_()
{
  fprintf(stderr,"mpi_isend_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_probe_()
{
  fprintf(stderr,"mpi_probe_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_recv_()
{
  fprintf(stderr,"mpi_recv_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_scatterv_()
{
  fprintf(stderr,"mpi_scatterv_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_send_()
{
  fprintf(stderr,"mpi_send_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_waitall_()
{
  fprintf(stderr,"mpi_waitall_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

