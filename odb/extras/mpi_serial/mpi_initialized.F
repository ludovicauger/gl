      subroutine mpi_initialized(ldflag,ierr)
      logical ldflag
      integer ierr
      ldflag=.FALSE. ! doesn't matter, 1 proc anyway since mpi_serial
      ierr=0
      return
      end
