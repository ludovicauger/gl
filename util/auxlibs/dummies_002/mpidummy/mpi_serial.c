#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
mpi_init_thread_()
{
  fprintf(stderr,"ABORT called by mpi_init_thread_()@%s\n",__FILE__);
  raise(SIGABRT);
}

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
mpi_ssend_()
{
  fprintf(stderr,"mpi_ssend_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}

void
mpi_ibsend_()
{
  fprintf(stderr,"mpi_bsend_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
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
MPI_Initialized()
{
  fprintf(stderr,"MPI_Initialized()@%s: dummy routine\n",__FILE__);
}
void
MPI_Comm_rank()
{
  fprintf(stderr,"MPI_Comm_rank()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
MPI_Get_processor_name()
{
  fprintf(stderr,"MPI_Get_processor_name()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
MPI_Comm_split()
{
  fprintf(stderr,"MPI_Comm_split()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
MPI_Comm_size()
{
  fprintf(stderr,"MPI_Comm_size()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
MPI_Comm_free()
{
  fprintf(stderr,"MPI_Comm_free()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_comm_dup_fn_()
{
  fprintf(stderr,"mpi_comm_dup_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_comm_null_copy_fn_()
{
  fprintf(stderr,"mpi_comm_null_copy_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_comm_null_delete_fn_()
{
  fprintf(stderr,"mpi_comm_null_delete_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_nec_block_time_()
{
  fprintf(stderr,"mpi_nec_block_time_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_type_dup_fn_()
{
  fprintf(stderr,"mpi_type_dup_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_type_null_copy_fn_()
{
  fprintf(stderr,"mpi_type_null_copy_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_type_null_delete_fn_()
{
  fprintf(stderr,"mpi_type_null_delete_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_win_dup_fn_()
{
  fprintf(stderr,"mpi_win_dup_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_win_null_copy_fn_()
{
  fprintf(stderr,"mpi_win_null_copy_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
mpi_win_null_delete_fn_()
{
  fprintf(stderr,"mpi_win_null_delete_fn_()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
void
PMPI_Init()
{
  fprintf(stderr,"PMPI_Init()@%s: You were not supposed to call this MPI routine\n",__FILE__);
  raise(SIGABRT);
}
