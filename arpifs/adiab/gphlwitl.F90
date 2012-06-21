SUBROUTINE GPHLWITL(KPROMA,KSTART,KPROF &
                 &,PLNPR5,PALPH5,PWW5,PLNPR0,PALPH0,PWW0 &
                 &,CDLOCK)

!**** *GPHLWITL* - to half-levels interpolation weights for
!                  tangent linear model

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
!        Original : September 1998
!     ------------------------------------------------------------------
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

REAL_B,INTENT(IN) :: PLNPR0 (KPROMA,NFLEVG), PALPH0 (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PLNPR5 (KPROMA,NFLEVG), PALPH5 (KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PWW0   (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PWW5   (KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPHLWITL') CALL ABOR1('GPHLWITL: BAD NUMBER OF ARGUMENTS!')

DO JROF=KSTART,KPROF
  DO JLEV=1, NFLEVG - 1

    PWW0(JROF,JLEV)= _ONE_/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)&
     &+PALPH5(JROF,JLEV))**2 * ((PLNPR0(JROF,JLEV+1)-PALPH0 &
     &(JROF,JLEV+1)) *  (PLNPR5(JROF,JLEV+1)-PALPH5(JROF,&
     &JLEV+1)+PALPH5(JROF,JLEV) ) - (PLNPR5(JROF,JLEV+1)-&
     &PALPH5(JROF,JLEV+1)) *  (PLNPR0(JROF,JLEV+1)-PALPH0 &
     &(JROF,JLEV+1)+PALPH0(JROF,JLEV)) )
  ENDDO
ENDDO

!     ------------------------------------------------------------------


DO JROF=KSTART,KPROF

!* Bottom half level: 

  PWW0(JROF,NFLEVG) = _ZERO_

ENDDO

RETURN
END SUBROUTINE GPHLWITL
