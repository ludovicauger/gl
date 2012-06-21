SUBROUTINE ABOR1(CDTEXT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMIOD   , ONLY : NSTDERR,NOUT,lnewcmaio, lnewbufrio
USE YOMMPP   , ONLY : nonparallel

IMPLICIT NONE

CHARACTER(LEN=*) :: CDTEXT

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: iret
INTEGER(KIND=JPIM) :: ILEN




!*       1.       TERMINATE EXECUTION
!                 -------------------

WRITE(NSTDERR,'('' ABOR1 CALLED'')')
ILEN=LEN(CDTEXT)
IF(ILEN <= 512) THEN
  WRITE(NOUT,'(1X,A)') CDTEXT
  WRITE(NSTDERR,'(1X,A,1X,A)') 'ABORT! ',CDTEXT
ELSE
  WRITE(NSTDERR,'(1X,A,1X,A)') 'ABORT! ',&
   &'ABOR1 CALLED WITHOUT TEXT STRING'
ENDIF
CLOSE(NOUT)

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
  CALL SLEEP(30)
#endif

  call flush(NOUT)
  IF(ILEN <= 512) THEN
    CALL MPEI_ABORT(CDTEXT)
  ELSE
    CALL MPEI_ABORT('NO TEXT')
  ENDIF

else
  call abort
endif

STOP
END SUBROUTINE ABOR1
