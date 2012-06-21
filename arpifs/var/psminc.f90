SUBROUTINE PSMINC(PSPA3,PSPA2,PZSPA3,PZSPA2)


#ifdef DOC

!**** *PSMINC* - pseudo inverse of truncation operator.

!     Purpose.
!     --------
!*          APPLY PSEUDO-INVERSE OF TRUNCATION OPERATOR.

!**   Interface.
!     ----------
!        *CALL* *PSMINC*


!        Explicit arguments :
!        --------------------
!                           PSPA3 : truncated upper-air spectral array. (input)
!                           PSPA2 : truncated surface spectral array. (input)
!                           PZSPA3  : upper-air spectral array. (output)
!                           PZSPA2  : surface spectral array. (output)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       M. TORKI (based on PSINC)

!     Modifications.
!     --------------
!        Original : 99-04-28

#endif

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2G   ,NS3D     ,NS2D
USE YOMCVA   , ONLY : NVAFRE
USE YOMLUN   , ONLY : NULOUT
USE YOMLAP   , ONLY : NSPINDXG
USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G


IMPLICIT NONE


REAL_B :: PSPA3(NFLEVG,NTLPEC2G,NS3D), PSPA2(NTLPEC2G,NS2D)
REAL_B :: PZSPA3(NFLEVG,NSPEC2G,NS3D)  , PZSPA2(NSPEC2G,NS2D)
INTEGER_M :: ITLPINDXG(NTLEFRE), IATLM0G(0:NTLMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, INM, INSM, ITL, JLEV, JM, JN, JNM, JVAR


!     ------------------------------------------------------------------
!*    1.  DEFINE DIMENSIONING
!         -------------------
INSM=1
DO JM=0,NTLMAX
  IATLM0G(JM)=INSM
  INSM=INSM+(NTLMAX+1-JM)*2
ENDDO

I=0
DO JN=0,NTLMAX
  DO JM=-JN,JN
    I=I+1
    IF(JM < 0) THEN
      ITLPINDXG(I)=IATLM0G(ABS(JM))+(JN-ABS(JM))*2+1
    ELSE
      ITLPINDXG(I)=IATLM0G(JM)+(JN-JM)*2
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*    2. PAD SPECTRAL ARRAYS TO REQUIRED RESOLUTION
!        ------------------------------------------

!     3-D FIELDS

DO JVAR=1,NS3D
  DO JLEV=1,NFLEVG
    DO JNM=1,NVAFRE
      INM=NSPINDXG(JNM)
      IF(JNM <= NTLEFRE) THEN
        ITL=ITLPINDXG(JNM)
        PZSPA3(JLEV,INM,JVAR)=PSPA3(JLEV,ITL,JVAR)
      ELSE
        PZSPA3(JLEV,INM,JVAR)=_ZERO_
      ENDIF
    ENDDO
  ENDDO
ENDDO

!     2-D FIELDS

DO JVAR=1,NS2D
  DO JNM=1,NVAFRE
    INM=NSPINDXG(JNM)
    IF(JNM <= NTLEFRE) THEN
      ITL=ITLPINDXG(JNM)
      PZSPA2(INM,JVAR)=PSPA2(ITL,JVAR)
    ELSE
      PZSPA2(INM,JVAR)=_ZERO_
    ENDIF
  ENDDO
ENDDO

!     --------------------------------------------------------------------

RETURN
END SUBROUTINE PSMINC
