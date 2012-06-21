SUBROUTINE ENDRUN

!**** SUBROUTINE ENDRUN - ERROR EXIT ROUTINE

!        D. VASILJEVIC   ECMWF     30/9/94

!     PURPOSE
!     -------

!        ERROR EXIT ROUTINE

!     METHOD
!     ------

!        EXECUTION IS TERMINATED BY A CALL TO ABORT.

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMIOD   , ONLY : NSTDERR,NOUT,lnewcmaio, lnewbufrio
USE YOMMPP   , ONLY : nonparallel
USE MPL_MODULE

#ifdef NAG
use f90_unix_io, only: flush
#endif

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: iret



!*       1.       TERMINATE EXECUTION
!                 -------------------

WRITE(NSTDERR,'('' ** ENDRUN **'')')

!--   Close all possible still open CMA-files
if (lnewcmaio) then
  call cma_wrapup(iret)
endif
!--   Close all possible still open BUFR-files 
!     (library not available yet, thus commented out)
!      if (lnewbufrio) then
!         call bufr_wrapup(iret)
!      endif

if (nonparallel == 0) then

!*       1.0  Stop parallel processing via aborting

#ifdef CRAY
  call tracebk
#endif

#ifdef VPP
  call errtra
#endif

  call flush(NOUT)
  call mpl_abort('** ENDRUN **')

else
  call abort
endif

STOP
END SUBROUTINE ENDRUN
