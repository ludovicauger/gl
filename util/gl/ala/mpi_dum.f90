SUBROUTINE mpi_init_thread
 WRITE(6,*) 'mpi_init_thread'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_ssend
 WRITE(6,*) 'mpi_ssend'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_ibsend
 WRITE(6,*) 'mpi_ibsend'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_finalize
 WRITE(6,*) 'mpi_finalize'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_initialized
 WRITE(6,*) 'mpi_initialized'
  CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_group_incl
 WRITE(6,*) 'mpi_group_incl'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_comm_create
 WRITE(6,*) 'mpi_comm_create'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_buffer_attach
 WRITE(6,*) 'mpi_buffer_attach'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_buffer_detach
 WRITE(6,*) 'mpi_buffer_detach'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_allgatherv
 WRITE(6,*) 'mpi_allgatherv'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_gatherv
 WRITE(6,*) 'mpi_gatherv'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_gather
 WRITE(6,*) 'mpi_gather'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_bcast
 WRITE(6,*) 'mpi_bcast'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_init
 WRITE(6,*) 'mpi_init'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_abort
 WRITE(6,*) 'mpi_abort'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_error_string
 WRITE(6,*) 'mpi_error_string'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_barrier
 WRITE(6,*) 'mpi_barrier'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_alltoallv
 WRITE(6,*) 'mpi_alltoallv'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_comm_size
 WRITE(6,*) 'mpi_comm_size'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_recv
 WRITE(6,*) 'mpi_recv'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_irecv
 WRITE(6,*) 'mpi_irecv'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_get_count
 WRITE(6,*) 'mpi_get_count'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_send
 WRITE(6,*) 'mpi_send'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_bsend
 WRITE(6,*) 'mpi_bsend'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_isend
 WRITE(6,*) 'mpi_isend'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_wait
 WRITE(6,*) 'mpi_wait'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_waitall
 WRITE(6,*) 'mpi_waitall'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_cart_coords
 WRITE(6,*) 'mpi_cart_coords'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_cart_rank
 WRITE(6,*) 'mpi_cart_rank'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_cart_create
 WRITE(6,*) 'mpi_cart_create'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_comm_group
 WRITE(6,*) 'mpi_comm_group'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_cart_sub
 WRITE(6,*) 'mpi_cart_sub'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE mpi_comm_rank
 WRITE(6,*) 'mpi_comm_rank'
 CALL abort_mpi_dummy
 RETURN
END
SUBROUTINE second
 RETURN
END
SUBROUTINE abort_mpi_dummy

 WRITE(6,*)'Avoid using mpi by setting environment variable:'
 WRITE(6,*)'DR_HOOK_NOT_MPI=1'
 WRITE(6,*)

 CALL abort

 RETURN
END SUBROUTINE abort_mpi_dummy
