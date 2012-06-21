SUBROUTINE SUMUL(KULOUT)

!**** *SUMUL*   - Initialize control of the multitasking

!     Purpose.
!     --------
!           Initialize YOMMUL, the common that controls the
!           multitasking.
!**   Interface.
!     ----------
!        *CALL* *SUMUL(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMMUL

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Philippe Courtier  *DMN*

!     Modifications.
!     --------------
!        Original : 90-07-14
!        D.Dent   : 92-06-25   MAXCPU limits
!        M.Hamrud : 93-10-29 Explicit stack size for ALL taskstarts
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK
USE YOMMUL   , ONLY : NTSKCA   ,NVEROU   ,NTSKCAP  ,NSTKSZ   ,NSTKINC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT


CHARACTER*8 CLWORD

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISTKINC, ISTKSZ, JROC


#include "nammul.h"
!     ------------------------------------------------------------------

!     1. Multi-tasking setup.
!     -----------------------


!*       1.1  MULTI-TASKING LOCKS
IF(LMLTSK) THEN
  CALL LOCKASGN(NVEROU)
ENDIF

!*       1.3  STACK SIZES AND INCREMENTS FOR SLAVE TASKS
NTSKCAP=7
NSTKINC=0
NSTKSZ =385*NFLEVG*NSMAX
IF(NSMAX <= 319) THEN
  IF(NFLEVG == 19) THEN
    NSTKSZ=2900000
  ELSEIF(NFLEVG == 31) THEN
    NSTKSZ=2900000
  ELSEIF(NFLEVG == 43) THEN
    NSTKSZ=2900000
  ENDIF
ENDIF
IF(NSMAX <= 159) THEN
  IF(NFLEVG == 19) THEN
    NSTKSZ=1050000
  ELSEIF(NFLEVG == 31) THEN
    NSTKSZ=1550000
  ELSEIF(NFLEVG == 43) THEN
    NSTKSZ=2150000
  ENDIF
ENDIF
IF(NSMAX <= 63) THEN
  IF(NFLEVG == 19) THEN
    NSTKSZ=700000
  ELSEIF(NFLEVG == 31) THEN
    NSTKSZ=980000
  ELSEIF(NFLEVG == 43) THEN
    NSTKSZ=1400000
  ENDIF
ENDIF
IF(NSMAX <= 42) THEN
  IF(NFLEVG == 19) THEN
    NSTKSZ=500000
  ELSEIF(NFLEVG == 31) THEN
    NSTKSZ=700000
  ENDIF
ENDIF
IF(NSMAX <= 21) THEN
  NSTKSZ=400000
ENDIF

ISTKSZ=0
ISTKINC=0
CALL POSNAM(NULNAM,'NAMMUL')
READ(NULNAM,NAMMUL)
IF(ISTKSZ > 0) THEN
  NSTKSZ=ISTKSZ
ENDIF
IF(ISTKINC > 0) THEN
  NSTKINC=ISTKINC
ENDIF
WRITE(NULOUT,'('' SUMUL PRINTOUT'')')
WRITE(NULOUT,'(A,I8,A,I8)')&
 &' STACK SIZE FOR SLAVE TASKS - NSTKSZ =',NSTKSZ, &
 &' INCREMENT - NSTKINC =',NSTKINC

!*       INITIALIXZE TASK CONTROL ARRAY     

IF(LMLTSK) THEN
  DO JROC=1,NTASKS
    NTSKCA(1,JROC)=NTSKCAP
    NTSKCA(3,JROC)=JROC
    CLWORD='STACKSZW'
    READ(CLWORD,'(A8)') NTSKCA(4,JROC)
    NTSKCA(5,JROC)=NSTKSZ
    CLWORD='STACKINW'
    READ(CLWORD,'(A8)') NTSKCA(6,JROC)
    NTSKCA(7,JROC)=NSTKINC
  ENDDO
ENDIF

! ---------------------------------------------------------------------

RETURN
END SUBROUTINE SUMUL
