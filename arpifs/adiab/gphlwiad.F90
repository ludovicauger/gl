SUBROUTINE GPHLWIAD(KPROMA,KSTART,KPROF &
                 &,PLNPR5,PALPH5,PWW5,PLNPR0,PALPH0,PWW0,CDLOCK)

!**** *GPHLWIAD* - to half-levels interpolation weights for
!                  adjoint model

!     Purpose.
!     --------
!           Compute weights for interpolation of winds to
!           half levels (in non-hydrostatic dynamics)

!**   Interface.
!     ----------
!        *CALL* *GPHLWITL(

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Martin Charron,  CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : November 1998
!        Modified 02-07-02 by C. Fischer : remove pww5 computation + intents
!     ----------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG


!*       0.    ARGUMENTS.
!              ----------

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

CHARACTER*8,INTENT(IN) :: CDLOCK

REAL_B,INTENT(INOUT) :: PLNPR0 (KPROMA,NFLEVG), PALPH0 (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PLNPR5 (KPROMA,NFLEVG), PALPH5 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PWW0   (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PWW5   (KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPHLWIAD') CALL ABOR1('GPHLWIAD: BAD NUMBER OF ARGUMENTS!')

DO JROF=KPROF,KSTART,-1
!* Bottom half level:
  PWW0(JROF,NFLEVG) = _ZERO_
ENDDO

DO JROF=KPROF,KSTART,-1
  DO JLEV= NFLEVG - 1 , 1, -1
    PLNPR0(JROF,JLEV+1)=PLNPR0(JROF,JLEV+1)+&
     &PALPH5(JROF,JLEV)/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+&
     &PALPH5(JROF,JLEV))**2 * PWW0(JROF,JLEV)
    PALPH0(JROF,JLEV+1)=PALPH0(JROF,JLEV+1)-&
     &PALPH5(JROF,JLEV)/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+&
     &PALPH5(JROF,JLEV))**2 * PWW0(JROF,JLEV)
    PALPH0(JROF,JLEV  )=PALPH0(JROF,JLEV  )-&
     &(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1))&
     &/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+&
     &PALPH5(JROF,JLEV))**2 * PWW0(JROF,JLEV)
    PWW0(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPHLWIAD
