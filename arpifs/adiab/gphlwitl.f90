SUBROUTINE GPHLWITL(KPROMA,KSTART,KPROF &
                 &,PLNPR5,PALPH5,PWW5,PLNPR0,PALPH0,PWW0 &
                 &)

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

REAL_B :: PLNPR0 (KPROMA,NFLEVG), PALPH0 (KPROMA,NFLEVG)
REAL_B :: PLNPR5 (KPROMA,NFLEVG), PALPH5 (KPROMA,NFLEVG)
REAL_B :: PWW0   (KPROMA,NFLEVG)
REAL_B :: PWW5   (KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF
  DO JLEV=1, NFLEVG - 1

    PWW5(JROF,JLEV)=(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1))&
     &/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+&
     &PALPH5(JROF,JLEV))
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

  PWW5(JROF,NFLEVG) = _ZERO_

  PWW0(JROF,NFLEVG) = _ZERO_

ENDDO

RETURN
END SUBROUTINE GPHLWITL
