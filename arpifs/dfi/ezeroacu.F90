SUBROUTINE EZEROACU(PSPA3,PSPD2D,PSPA1)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMMP    , ONLY : MYSETV   ,NBSETSP

#ifdef DOC

!**** *EZEROACU*  - Sets back accumulating arrays to zero

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* EZEROACU
!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------


!     Externals.
!     ----------
!          PSPA3...: spectral state vectors

!     Reference.
!     ----------

!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------

!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 93-07-28 PHSUM suppressed
!        D. Giard : 93-08-27 recursive filter -> NCHECK
!        D. Giard : 93-10-15 simplification of recursive filter
!        L. Isaksen : 95-06-06 reordering of spectral arrays

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


REAL_B :: PSPA3(NFLSUR,NSPEC2,NS3D),PSPD2D(NSPEC2,NFD2D)
REAL_B :: PSPA1(NFLEVL,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JFD2, JFLS, JFRE, JLEV, JS3


!  Set arrays to zero
DO JLEV=1,NFLEVL
  PSPA1(JLEV,1)= _ZERO_
  PSPA1(JLEV,2)= _ZERO_
ENDDO

IF(MYSETV  ==  NBSETSP) THEN

  DO JFD2=1,NFD2D
    DO JFRE=1,NSPEC2
      PSPD2D(JFRE,JFD2)= _ZERO_
    ENDDO
  ENDDO

ENDIF

DO JS3=1,NS3D
  DO JFRE=1,NSPEC2
    DO JFLS=1,NFLEVL
      PSPA3(JFLS,JFRE,JS3)= _ZERO_
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE EZEROACU
