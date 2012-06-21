SUBROUTINE OBSV(CDOBJOB)
!-----------------------------------------------------------------------
!**** *OBSV* - VERTICAL PART OF THE OBSERVATION OPERATORS.
!**
!**   PURPOSE.
!**   -------
!**   PREPARE THE OBSERVATIONS SETS (CASTOR AND ECSET).
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**   TREATS ALSO HOR. CORREL. OBS. FOR MULTITASKING (SMTOV...)
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* * OBSV(CDOBJOB)*
!**         CDOBJOB = switch to select direct/TL/AD obs computations
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.
!**         THE COMMON YOMOBSET (SET UP BY ECSET OR CASTOR) IS THE ONE
!**         CONTAINING THE DESCRIPTION OF THE OBS SETS, FOR OI AND FOR
!**         THE NON-CORREL OBS IN VAR ANALYSIS.

!     AUTHOR: JEAN PAILLEUX
!     DATE  : 90-02-01

!     MODIFICATIONS
!     -------------
!     JEAN PAILLEUX:   90-06-05
!     PATRICK MOLL :   90-11-23
!     JEAN PAILLEUX:   90-11-28
!     ERIK ANDERSSON:  92-07-01 MAKE TOVS SETS LOOK LIKE ANY OTHER SETS
!     ERIK ANDERSSON:  94-03-28 Make Jo accumulation reproducible
!     F. Bouttier :    95-12-28 Use configuration string
!     ERIK ANDERSSON:  96-02-01 Incorporating Scat in SURFACEO
!     ERIK ANDERSSON:  96-02-13 Diagnostic print of GOM arrays
!     ERIK ANDERSSON:  97-10-02 Time correlated SYNOP obs errors
!     D.   Dent  :     97-10-02 replace SECOND and TIMEF with USER_CLOCK
!     F. Veerse :      97-12-04 No call to SUOBAREA at low-resolution
!                               for DMN 4D-Var
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPXVAR
USE YOMDIMO  , ONLY : NACTIM   ,NOBTOT   ,NOBTOV
USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULERR
USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LSCREEN  ,LOBSC1   ,LOBSREF  ,&
            &NSTOP
USE YOMCT0B  , ONLY : LECMWF
USE YOMCMA   , ONLY : NDEPLIST
USE YOMCOSJO , ONLY : LTC
USE YOMECTAB , ONLY : NOOPOT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
            &NTSLTOVOFF,NTSLOTNO
USE YOMOBSET , ONLY : NSETOT
USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL
USE YOMOBS   , ONLY : LPRTGOM  ,NDEPNO   ,LOBCLN
USE YOMMP    , ONLY : MYPROC

IMPLICIT NONE

INTERFACE
#include "user_clock.h"
END INTERFACE

CHARACTER*2,INTENT(IN) :: CDOBJOB
EXTERNAL TASKOB
INTEGER_M :: JSUM,JSET,IOBTOT,IOBTOV,IOFFTOT,IOFFTOV

!*    ------------------------------------------------------------------

!*    0 . SET UP TO 0. THE LOCAL ARRAY CONTAINING THE COST FUNCTION
!*        FOR EACH SEPARATE TASK AND SOME ADDITONAL POINTERS
!     ------------------------------------------------------------------

WRITE(NULOUT,*) ' START JO COMPUTATIONS   config=',CDOBJOB

CALL GSTATS(40,0)

IF(.NOT.LCANARI) THEN
  NDEPNO = 0
  IF(NSIM4D /= NSIM4DL) THEN
    DO JSUM = 0,NSIM4D
      NDEPNO = NDEPNO + NDEPLIST(JSUM)
    ENDDO
  ENDIF
ENDIF

!*    0.1  SET UP CMA 'AREA' PARAMETER
!*        'AREA' COULD DEPEND ON Ts, SO THIS HAS TO BE DONE AFTER HOR4

IF(NSIM4D == 0.AND..NOT.LCANARI &
  &.AND.(LECMWF.OR.NCONF /= 131.OR.NSTOP == 0)) THEN
  IF(LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))) THEN
    CALL SUOBAREA(-1,NOBTOT,0)
  ELSE
    CALL SUOBAREA(NTSLOTNO,NTSLTOB(NTSLOTNO),NTSLTOBOFF(NTSLOTNO))
  ENDIF
ENDIF

!*    ------------------------------------------------------------------

!*      1 . MOST OBS TYPES
!       ------------------

!*      1.1. COMPUTATION OF THE OBSERVATION SETS

IF(LCANARI)THEN
  CALL CASTOR
ELSEIF(LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))) THEN
  CALL ECSET(-1,NOBTOT,NOBTOV,0,0)

ELSE
  IOBTOT = NTSLTOB(NTSLOTNO)
  IOBTOV = NTSLTOV(NTSLOTNO)
  IOFFTOT = NTSLTOBOFF(NTSLOTNO)
  IOFFTOV = NTSLTOVOFF(NTSLOTNO)
  CALL ECSET(NTSLOTNO,IOBTOT,IOBTOV,IOFFTOT,IOFFTOV)
ENDIF
WRITE(NULOUT,*) ' Total number of observation sets: ',NSETOT

IF(.NOT.LECMWF.AND.LOBSC1.AND..NOT.LSCREEN.AND.LOBCLN)THEN
  DO JSET = 1, NSETOT
    CALL BLACKCLN(JSET)
  ENDDO
ENDIF

!*    1.2.MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!     PRESET CURRENT OBS SET NUMBER (NUMERO)
!     THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!     AND THE RELATIVELY INEXPENSIVE SYNOP WILL BE DONE LAST

CALL TASKOB(CDOBJOB)

CALL GSTATS(40,1)
!*    ------------------------------------------------------------------

!*    2. CORRELATED OBSERVATION ERRORS
!        -----------------------------

!*      2.1. TIME CORRELATED SYNOP/DRIBU
IF(NTSLOTNO == NACTIM .AND. NCONF/100 == 1) THEN
  IF(NACTIM > 1.AND.LTC) CALL GSTATS(90,0)
  IF(NACTIM > 1.AND.LTC) CALL COMTC
  IF(NACTIM > 1.AND.LTC) CALL GSTATS(90,1)
ENDIF

!*    ------------------------------------------------------------------

!*    5. Diagnostic print of the GOM arrays (Useful for debugging).
!*       In the normal incremental 3D-Var this will give three
!*       sets of output:
!*       1) RMS of FG at observation points (model levels)
!*       2) RMS of gradient, first simulation
!*       3) RMS of gradient, last  simulation
!*       NDIAG.NE.0 avoids print during GRTEST
!        ---------------------------------------------------------

!      CALL USER_CLOCK(PELAPSED_TIME=ZTIME2)
!      ZTIME=ZTIME2-ZTIME1
!!mf  IF(MOD(NSIM4D,10).EQ.0) WRITE(NULERR,*) ' OBSV TIMING: '
!!mf &         ,MYPROC,ZTIME,(NOOPOT(J),J=1,10)

IF(LPRTGOM) THEN
  IF((NCONF/100 == 1.OR. LSCREEN) .AND.&
   &NDIAG /= 0.AND.&
   &(NSIM4D == 0.OR. NSIM4D == NSIM4DL) ) THEN
    CALL PRTGOM(1,NSETOT)
  ENDIF
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE OBSV
