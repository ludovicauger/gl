SUBROUTINE WMCUM(KPROMA,KST,KEND,PFRTH,KSTGLO)

!**** *WMCUM* - EXTRACT PHYSICAL FIELDS FOR MOVIES

!     Purpose.
!     --------
!           EXTRACT PHYSICAL FIELDS FOR MOVIES    .

!**   Interface.
!     ----------
!        *CALL* *WMCUM*

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS:

!       PFRTH (KPROMA) - FLUX DE RAYONNEMENT THERMIQUE.       (INPUT)


!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        NONE

!     Author.
!     -------
!        Y. BOUTELOUP

!     Modifications.
!     --------------
!        Original    : 93-02-29
!        Y.Bouteloup : 95-12-11 (Modif for semi-lag)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMWM    , ONLY : FTHSOR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KPROMA
INTEGER_M :: KST
INTEGER_M :: KSTGLO



REAL_B :: PFRTH (KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IROF, JGL, JLON, JROF, KROF


!     CUMUL

DO JROF=KST,KEND
  FTHSOR(JROF+KSTGLO-1)=PFRTH(JROF)
ENDDO

RETURN
END SUBROUTINE WMCUM
