SUBROUTINE CNT3AD

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LSIMOB   ,LSLAG    ,LTWOTL
USE YOMDIM   , ONLY : LUVDER
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LNMIRQ   ,&
            &LNPROJ   ,LRPROJ   ,LGPROJ
USE YOMVAR   , ONLY : LJC
USE YOMMP    , ONLY : NUMVMO
USE YOMLCZ   , ONLY : LFORCE   ,RSPFORCE
USE YOM_YGFL , ONLY : YGFL
USE YOEPHLI , ONLY  : LPHYLIN

#ifdef DOC

!**** *CNT3AD*  - LEVEL 3 CONTROL ROUTINE OF THE ADJOINT MODEL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CNT3AD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Called by SU3YOM, CDSTA, CNT4AD, COSJG, SPNORM, FLTRGAD,
!                CNMIAD, FLTMODE, COSJC.
!      Called by TESADJ, ...

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-09-25 p.c and J.N.T - remove useless logic and prepare
!                                            filter initial state adjoint
!                                          - Jg and Jc are now called at this
!                                            level.
!        Modified : 91-10-10 W Heckley     - option to restict contributions
!                                            to gradient to ROSSBY modes only
!        Modified : 92-10-19 Bill Heckley - reduce gravity mode amplitude
!                                           to aid 3/4DVAR conditioning
!        Modified : 95-01-20 Mike Fisher  - don't call COSJG if LBEQLTL
!        D. Giard : 99-07-19 LINITER moved from YOMNMIA to YOMINI
!        Bouttier : 00-06-12 protect against clouds
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLSLAG, LLTWOTL, LLUVDER
LOGICAL :: LLPHYLIN

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS, check and start.
!              --------------------------------------------

WRITE(UNIT=NULOUT,FMT='('' START CNT3AD'')')
CALL GSTATS(1855,0)
CALL SU3YOM

IF (YGFL%NUMGPFLDS>0) &
  CALL ABOR1('ERROR CNT3AD - upper air GP fields not yet supported by AD model')

CALL CDSTA
LLPHYLIN=LPHYLIN
LPHYLIN=.TRUE.
CALL GSTATS(1855,1)
!      -----------------------------------------------------------

!*       5.    ADJOINT INTEGRATION.
!              --------------------

CALL CNT4AD

!      -----------------------------------------------------------

!*       4.    FILTERING
!              ---------

!*       4.4   Forcing.
!              ---------------

IF(LFORCE) THEN
  CALL CAIN(RSPFORCE)
ENDIF

!*       4.3   Jc COMPUTATION.
!              ---------------

IF (NCONF == 131) THEN
  IF (LJC) THEN

!   Force eulerian
    LLSLAG =LSLAG
    LLTWOTL=LTWOTL
    LLUVDER=LUVDER

    LSLAG  =.FALSE.
    LTWOTL =.FALSE.
    LUVDER =.TRUE.

    CALL COSJC

!   Reset
    LSLAG  =LLSLAG
    LTWOTL =LLTWOTL
    LUVDER =LLUVDER

  ENDIF
ENDIF


!*       4.2   HOUGH FILTERING OF INCREMENTS
!              -----------------------------

!        moved up to SIM4D.

!*       4.1   NORMAL MODE INITIALIZATION ADJOINT.
!              -----------------------------------

IF(LNMIRQ) THEN
  CALL CNMIAD
ENDIF

!      -----------------------------------------------------------

LPHYLIN=LLPHYLIN
WRITE(UNIT=NULOUT,FMT='('' END CNT3AD'')')
RETURN
END SUBROUTINE CNT3AD
