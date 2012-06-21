SUBROUTINE CAINIMINC (PSPA3,PSPA2,PVAZX)

!     Purpose.
!     --------
!         INVERSE CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAINIMINC(PVAZX)

!        Explicit arguments :
!        --------------------
!        PSPA3         : UPPER-AIR SPECTRAL ARRAY (INPUT)
!        PSPA2         : SURFACE SPECTRAL ARRAY (INPUT)
!        PVAZX(NVADIM) : CONTROL VARIABLE (OUTPUT)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. TORKI   (based on CAININ)

!     Modifications.
!     --------------
!        Original : 99-04-29

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2G  ,NS3D     ,NS2D
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D
USE YOMLAP   , ONLY : NSPINDXG
USE YOMLUN   , ONLY : NULOUT
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


TYPE (DISTRIBUTED_VECTOR), INTENT(OUT) :: PVAZX
REAL_B :: PSPA3(NFLEVG,NSPEC2G,NS3D)
REAL_B :: PSPA2(NSPEC2G,NS2D)
INTEGER_M :: IOFF, JFIE, IST, JLEV, JNM, I, ISTART, IEND

ISTART=PVAZX%local_start
IEND=PVAZX%local_end

!     ------------------------------------------------------------------
!     1.    3-D FIELDS.
!           -----------
IOFF=0
DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1)THEN
    IST   = IOFF
    IOFF  = IOFF+NFLEVG*NVAFRE
    IF(ISTART<=IOFF.OR.IEND>=IST+1) THEN
      DO JLEV=1,NFLEVG
        IST = IST+1
        DO JNM=1,NVAFRE
          I = IST+(JNM-1)*NFLEVG
          IF (I >= ISTART .AND. I <= IEND)&
           &PVAZX%LOCAL(I) = PSPA3(JLEV,NSPINDXG(JNM),JFIE)
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDDO
!     ------------------------------------------------------------------

!     2.    2-D FIELDS.
!           -----------
I = IOFF
DO JFIE=1,NS2D
  IF(NVA2D(JFIE) == 1)THEN
    DO JNM=1,NVAFRE
      I=I+1
      IF (I >= ISTART .AND. I <= IEND)&
       &PVAZX%LOCAL(I)=PSPA2(NSPINDXG(JNM),JFIE)
    ENDDO
  ENDIF
ENDDO

IF(I /= NVADIM)THEN
  WRITE(NULOUT,FMT='('' ERROR CAINIMINC '',2I6)')I,NVADIM
  CALL ABOR1('CAINIMINC: ABOR1 CALLED')
ENDIF

RETURN
END SUBROUTINE CAINIMINC
