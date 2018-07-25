      MODULE mod_mpi
!
      use glkind,            only : jpim,jprb
      use mod_nml,           only : mxnmlnintv, mxnmlnlogv, mxrdnamelength, mxnscans, mxnradars 
      use mod_domain,        only : nlevmod

      implicit none

! 36 x node in cca -, a max of 10 nodes?
      integer(kind=jpim), parameter :: mxnrproc=360

! obsolete?
      include 'mpif.h'

      integer(kind=jpim) :: nproc, myproc
      integer(kind=jpim) :: ntasks, mytask
      integer(kind=jpim) :: nactiveradars, nsentradars, nrecvradars, nsentspcks, nrecvspcks
      
      integer(kind=jpim) :: ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+14)
      real(kind=jprb)    :: rbufsu(30+2*(nlevmod+1))
      logical            :: lbufsu(mxnmlnlogv+1)
      character(len=1)   :: cbufsu(mxrdnamelength*mxnradars+1)

      integer(kind=jpim) :: ibuf2(9), ibuf3(9*mxnrproc)
      real(kind=jprb)    :: rbuf2(16), rbuf3(16*mxnrproc), ragbuf(2)

      integer(kind=jpim) :: mpistatus(1:MPI_STATUS_SIZE)

      END MODULE mod_mpi
