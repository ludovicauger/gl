SUBROUTINE OBSVAD
!-----------------------------------------------------------------------
!**** *OBSVAD* - VERTICAL PART OF THE OBSERVATION OPERATORS(adjoint).
!**
!**   PURPOSE.
!**   -------
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**   TREATS ALSO HOR. CORREL. OBS. FOR MULTITASKING (SMTOV...)
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* * OBSV(CDOBJOB)*
!**         CDOBJOB = switch to select direct/TL/AD obs computations
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.

!     AUTHOR: Mats Hamrud (From OBSV adjoint option) 
!     DATE  : 97-02-21

!     MODIFICATIONS
!     -------------
!     Erik Andersson - 990615 : Remove JO from adjoint
!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT   ,NOBTOV
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : NCONF
USE YOMECTAB , ONLY : NOOPOT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
            &NTSLTOVOFF,NTSLOTNO
USE YOMOBSET , ONLY : NSETOT
USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL
USE YOMOBS   , ONLY : LPRTGOM
USE YOMMP    , ONLY : MYPROC

IMPLICIT NONE

!*    ------------------------------------------------------------------

!*    0 . SET UP TO 0. THE LOCAL ARRAY CONTAINING THE COST FUNCTION
!*        FOR EACH SEPARATE TASK AND SOME ADDITONAL POINTERS
!     ------------------------------------------------------------------


CALL GSTATS(42,0)

!*    ------------------------------------------------------------------

!*      1 . MOST OBS TYPES
!       ------------------

!*      1.1. COMPUTATION OF THE OBSERVATION SETS


IF(LPRTGOM) THEN
  IF(NCONF/100==1.AND. NDIAG/=0.AND. NSIM4D==0 ) THEN
    CALL PRTGOM(1,NSETOT)
  ENDIF
ENDIF

!*    1.2.MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!     PRESET CURRENT OBS SET NUMBER (NUMERO)
!     THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!     AND THE RELATIVELY INEXPENSIVE SYNOP WILL BE DONE LAST

CALL TASKOBAD

!*    ------------------------------------------------------------------

!*    3. WRITE OUT THE COST FUNCTION
!        ---------------------------


!*    ------------------------------------------------------------------

!*    4. No JO in adjoint
!        ----------------


!*    ------------------------------------------------------------------

!*    5. Diagnostic print of the GOM arrays (Useful for debugging).
!*       In the normal incremental 3D-Var this will give three
!*       sets of output:
!*       1) RMS of FG at observation points (model levels)
!*       2) RMS of gradient, first simulation
!*       3) RMS of gradient, last  simulation
!*       NDIAG.NE.0 avoids print during GRTEST
!        ---------------------------------------------------------


CALL GSTATS(42,1)
IF(LPRTGOM) THEN
  IF(NCONF/100 == 1.AND. NDIAG /= 0.AND.&
   &(NSIM4D == 0.OR. NSIM4D == NSIM4DL) ) THEN
    CALL PRTGOM(1,NSETOT)
  ENDIF
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE OBSVAD
