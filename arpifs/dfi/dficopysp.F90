SUBROUTINE DFICOPYSP(PSPA3,PSPA2,PSPA1)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETB   ,NBSETSP
USE YOMSP    , ONLY: SPA3, SPA2
USE YEMSP    , ONLY: SPA1


#ifdef DOC

!     PURPOSE :  Copy spectral arrays : A <- SPA3, SPA2 and SPA1
!     -------

!     INTERFACE :
!     ---------
!       *CALL* *DFICOPYSP(PSPA3,PSPA2,PSPA1)*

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
!       Original : 93-07-26
!       Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays

!------------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL_B :: PSPA3(NFLSUR,NSPEC2,NS3D),PSPA2(NSPEC2,NFD2D),PSPA1(NFLEVL,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JF, JK
IF (LELAM) THEN
  DO JK=1,NFLEVL
    PSPA1(JK,1) = SPA1(JK,1)
    PSPA1(JK,2) = SPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETB  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      PSPA2(J,JF)= SPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      PSPA3(JK,J,JF)= SPA3(JK,J,JF)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE DFICOPYSP
