SUBROUTINE CAIMINC (KVADIM2,PVAZX2,PSPA3,PSPA2)


!**** *CAIMINC* - CANONICAL INJECTION AT LOW RESOLUTION.

!     Purpose.
!     --------
!*           APPLY CANONICAL INJECTION AT LOW RESOLUTION

!**   Interface.
!     ----------
!        *CALL* *CAIMINC*


!        Explicit arguments :
!        --------------------
!                           KVADIM2 : dimension of the control variable (input)
!                           PVAZX2(KVADIM2) : control variable (input)
!                           PSPA3   : upper-air spectral array. (output)
!                           PSPA2   : surface spectral array. (output)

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
!        M. TORKI  (based on CAIN)

!     Modifications.
!     --------------
!        Original : 99-04-29

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NCONF
USE YOMCVA   , ONLY : NVA3D    ,NVA2D
USE YOMLUN   , ONLY : NULOUT
USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


TYPE (distributed_vector), INTENT(INOUT) :: PVAZX2
INTEGER_M :: KVADIM2
REAL_B :: ZVAZX(KVADIM2)
REAL_B :: PSPA3(NFLEVG,NTLPEC2G,NS3D)
REAL_B :: PSPA2(NTLPEC2G,NS2D)
INTEGER_M :: J, IOFF, JFIE, IST, JLEV, JNM, JN, JM, I, ILEV, INSM
INTEGER_M :: ITLPINDXG(NTLEFRE), IATLM0G(0:NTLMAX), ISPZERO2(0:NTLMAX)
LOGICAL LL2DIMO

ZVAZX(:) = PVAZX2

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
!     2.    DEFINE IMAGINARY (M=0) PARTS
!           ----------------------------
DO JN=0,NTLMAX
  ISPZERO2(JN)=1+JN*2+1
ENDDO
!     ------------------------------------------------------------------
!     3.    PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
       &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
       &.OR.NCONF/10 == 62.OR.NCONF/10 == 82) THEN
  LL2DIMO=.TRUE.
ELSE
  LL2DIMO=.FALSE.
ENDIF
!     ------------------------------------------------------------------
!     4.    3-D FIELDS.
!           -----------
IOFF=0
DO JFIE=1,NS3D
  IF (NVA3D(JFIE) == 1) THEN
    IST   = IOFF
    IOFF  = IOFF+NFLEVG*NTLEFRE
    DO JLEV=1,NFLEVG
      IST = IST+1
!DIR$ IVDEP
      DO JNM=1,NTLEFRE
        PSPA3(JLEV,ITLPINDXG(JNM),JFIE)=ZVAZX(IST+(JNM-1)*NFLEVG)
      ENDDO
    ENDDO
  ELSEIF (LL2DIMO) THEN
    DO JNM=1,NTLEFRE
      PSPA3(1,ITLPINDXG(JNM),JFIE)=_ZERO_
    ENDDO
  ENDIF
ENDDO

DO JFIE=1,NS3D
  DO JLEV=1,NFLEVG
    DO JN=0,NTLMAX
      PSPA3(JLEV,ISPZERO2(JN),JFIE)=_ZERO_
    ENDDO
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!     5.    2-D FIELDS.
!           -----------
I=IOFF
DO JFIE=1,NS2D
  IF (NVA2D(JFIE) == 1) THEN
!DIR$ IVDEP
!OCL NOVREC
    DO JNM=1,NTLEFRE
      I=I+1
      PSPA2(ITLPINDXG(JNM),JFIE)=ZVAZX(I)
    ENDDO
  ELSE
    IF (LL2DIMO) THEN
!DIR$ IVDEP
!OCL NOVREC
      DO JNM=1,NTLEFRE
        PSPA2(ITLPINDXG(JNM),JFIE)=_ZERO_
      ENDDO
    ENDIF
  ENDIF
ENDDO

DO JFIE=1,NS2D
  DO JN=0,NTLMAX
    PSPA2(ISPZERO2(JN),JFIE)=_ZERO_
  ENDDO
ENDDO

IF (I /= KVADIM2) THEN
  WRITE(NULOUT,FMT='('' ERROR CAIMINC '',2I6)')I,KVADIM2
  CALL ABOR1('CAIMINC: ABOR1 CALLED')
ENDIF

RETURN
END SUBROUTINE CAIMINC
