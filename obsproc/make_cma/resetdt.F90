SUBROUTINE RESETDT(KDATE,KTIME)

!**** SUBROUTINE RESETDT - RESET DATE AND TIME


!        D. VASILJEVIC   ECMWF    25/3/93

!     PURPOSE
!     -------

!        RESET ANALYSIS DATE AND TIME

!**   INTERFACE
!     ---------

!        CALL RESETDT(KDATE,KTIME)

!     WHERE KDATE = NEW DATE
!           KTIME = NEW TIME

!        RESETDT IS CALLED BY SUBROUTINE BUFRDDR

!     METHOD
!     ------


!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMGLP   , ONLY : NANDAT   ,NANTIM
USE YOMIOD   , ONLY : NOUT

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KDATE
INTEGER(KIND=JPIM) :: KTIME


!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IAUX1, IAUX2



!-----------------------------------------------------------------------

!*       1.             RESET DATE AND TIME
!                       -------------------


IAUX1  = (NANDAT/1000000)*1000000
IAUX2  = KDATE+IAUX1
IF(KTIME /= NANTIM.OR.IAUX2 /= NANDAT) THEN
  WRITE(NOUT,'(''0SUBROUTINE RESETDT: ANALYSIS DATE/TIME'',&
   &'' TO BE MODIFIED (NOT WORKING YET)'')')
  WRITE(NOUT,'('' OLD (NON-MODIFIED) DATE   = '',I10)') NANDAT
  WRITE(NOUT,'('' OLD (NON-MODIFIED) TIME   = '',I10)') NANTIM
!        IF(KTIME.NE.NANTIM)                    THEN
!           NANANA = KTIME
!        ENDIF
!        IF(IAUX2.NE.NANDAT)                    THEN
!           NANDAT = IAUX2
!        ENDIF
  WRITE(NOUT,'('' NEW (MODIFIED) DATE   = '',I10)') IAUX2
  WRITE(NOUT,'('' NEW (MODIFIED) TIME   = '',I10)') KTIME
ENDIF

RETURN
END SUBROUTINE RESETDT
