SUBROUTINE ECORSP(PSPA3,PSPA2,PSPA1,PSPB3,PSPB2,PSPB1)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP

#ifdef DOC

!     PURPOSE :  Difference between spectral arrays : A <- B-A
!     -------

!     INTERFACE :
!     ---------
!       *CALL* *ECORSP(PSPA3,PSPA2,PSPA1,PSPB3,PSPB2,PSPB1)*

!       Explicit arguments :
!       ------------------
!         PASPx : input/output
!         PBSPx : input
!         PSPx3 : 3d fields
!         PSPx2 : 2d dynamical fields
!         PSPx1 : 1d fields (mean U,V)  (for ALADIN)

!       Implicit arguments : YOMCT0 (LELAM)
!       ------------------

!     EXTERNALS : None
!     ----------

!     REFERENCE : ARPEGE/ALADIN documentation
!     ---------

!     AUTHOR : D. Giard  *CNRM/GMAP*
!     ------

!     MODIFICATIONS :
!     -------------
!       Original : 97-02-10 from EDIFSP

!------------------------------------------------------------------------
#endif

IMPLICIT NONE


REAL_B ,INTENT(INOUT) :: PSPA3(NFLSUR,NSPEC2,NS3D)
REAL_B ,INTENT(INOUT) :: PSPA2(NSPEC2,NFD2D)
REAL_B ,INTENT(INOUT) :: PSPA1(NFLEVL,2)
REAL_B ,INTENT(IN)    :: PSPB3(NFLSUR,NSPEC2,NS3D)
REAL_B ,INTENT(IN)    :: PSPB2(NSPEC2,NFD2D)
REAL_B ,INTENT(IN)    :: PSPB1(NFLEVL,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JF, JK


IF (LELAM) THEN
  DO JK=1,NFLEVL
    PSPA1(JK,1) = PSPB1(JK,1) - PSPA1(JK,1)
    PSPA1(JK,2) = PSPB1(JK,2) - PSPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      PSPA2(J,JF)= PSPB2(J,JF) - PSPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      PSPA3(JK,J,JF)= PSPB3(JK,J,JF) - PSPA3(JK,J,JF)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE ECORSP
