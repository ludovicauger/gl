SUBROUTINE GPHLWI(KPROMA,KSTART,KPROF,PLNPR,PALPH,PWW,CDLOCK)

!**** *GPHLWI* - to half-levels interpolation weights

!     Purpose.
!     --------
!           Compute weights for interpolation of winds to
!           half levels (in non-hydrostatic dynamics)

!**   Interface.
!     ----------
!        *CALL* *GPHLWI(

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
!        Radmila Bubnova,  CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : November 1997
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

CHARACTER*6,INTENT(IN) :: CDLOCK

REAL_B,INTENT(IN) :: PLNPR (KPROMA,NFLEVG), PALPH (KPROMA,NFLEVG)

REAL_B,INTENT(OUT) :: PWW   (KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPHLWI') CALL ABOR1('GPHLWI: BAD NUMBER OF ARGUMENTS!')

DO JROF=KSTART,KPROF
  DO JLEV=1, NFLEVG - 1

    PWW(JROF,JLEV)=(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1))&
     &/(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1)+PALPH(JROF,JLEV))

  ENDDO
ENDDO

!     ------------------------------------------------------------------


DO JROF=KSTART,KPROF

!* Bottom half level: 

  PWW(JROF,NFLEVG) = _ZERO_

ENDDO

RETURN
END SUBROUTINE GPHLWI
