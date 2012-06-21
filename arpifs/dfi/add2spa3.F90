SUBROUTINE ADD2SPA3(PSPA3,PSPA2,PSPA1,PALPHA,PBETA)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETB   ,NBSETSP

USE YOMSP    , ONLY: SPA3, SPA2
USE YEMSP    , ONLY: SPA1


#ifdef DOC

!     Purpose :  Add spectral array to SPA3, SPA2 AND SPA1
!     -------

!     INTERFACE :
!     ---------
!       *CALL* ADD2SPA3(PSPA3,PSPA2,PSPA1,PALPHA, PBETA)*

!       Explicit arguments :
!       ------------------
!         PASPx : output (copy of spectral arrays)
!       Implicit arguments : YOMCT0 (LELAM)
!       ------------------
!         SPA3 : 3d fields
!         SPA2 : 2d dynamical fields
!         SPA1 : 1d fields (mean U,V)  (for ALADIN)

!     EXTERNALS : None
!     ----------

!     REFERENCE : ARPEGE/ALADIN documentation
!     ---------

!     AUTHOR : P. Gauthier  *CNRM/GMAP*
!     ------

!     MODIFICATIONS :
!     -------------
!       Original : 98-11-30
!       Modified

!------------------------------------------------------------------------
#endif
USE YOMDIM  , ONLY:  NFD2D, NFLSUR, NFLEVL,NSPEC2, NS3D


IMPLICIT NONE


REAL_B :: PSPA3(NFLSUR,NSPEC2,NS3D),PSPA2(NSPEC2,NFD2D),PSPA1(NFLEVL,2)
REAL_B :: PALPHA, PBETA

!     Local variables

INTEGER_M :: JK, JF, J
IF (LELAM) THEN
  DO JK=1,NFLEVL
    SPA1(JK,1) = PALPHA*SPA1(JK,1)+ PBETA**PSPA1(JK,1)
    SPA1(JK,2) = PALPHA*SPA1(JK,2)+ PBETA*PSPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETB  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      SPA2(J,JF) = PALPHA*SPA2(J,JF)+ PBETA*PSPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      SPA3(JK,J,JF) = PALPHA*SPA3(JK,J,JF)+ PBETA*PSPA3(JK,J,JF)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE ADD2SPA3
