      subroutine mpe_end(kerror)
c
c**** *mpe_end * - Close down mpe package
c
c     purpose.  Close mpe package
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpe_end(...)*
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        output arguments:
c        kerror  - error code
c
c
c        Implicit arguments :
c        --------------------
c
c     Method.
c     -------
c        see documentation
c
c     Externals.
c     ----------
c
c     Reference.
c     ----------
c        none yet
c
c     Author.
c     -------
c        M.Hamrud   *ECMWF*
c
c     Modifications.
c     --------------
c        Original : 1994-11-11
c        S.Saarinen 1995-05-16 PM5 #ifdef
c        S.Saarinen 1995-05-17 MPI_finalize() added
c
c     -----------------------------------------------------------------
c
      implicit none
#include "mpepar.h"
#include "yommpe.h"
#include "yommped.h"
      integer kerror,ierr
c
c     -----------------------------------------------------------------
c
c
c*       1.   Close down mpe.
c             ---------------
c
c*       1.1  Tracing option.
c
      if(ltracmsg) then
         if(nmsgpnt.gt.0) then
            call mpei_wrmsg(.true.)
         endif   
      endif   
c
c     -----------------------------------------------------------------
c      
c      
c*       2.   Close basic message passing package.
c             ------------------------------------
c
#ifdef MPI
      IF(LBSEND) THEN
        CALL MPI_BUFFER_DETACH(BUFFMPI(1),NBUFFMPI,IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('MPE_END: ERROR IN MPI_BUFFER_DETACH')
        ENDIF
      ENDIF
      call MPI_finalize(kerror)
#endif
c
c     -----------------------------------------------------------------
c
c*       3.   return values
c             -------------
c
#ifdef PM5
      kerror = ERROR
#endif
c
c     -----------------------------------------------------------------
c
      return
      end      
             
         
      
