SUBROUTINE ESPTRLCZAD (PVIN,PVOUT,KWTRMIN,KWTRMAX)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX   ,NUMP     ,&
                      &NSEFRE   ,NS3D     ,NS2D
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
USE YEMCVA   , ONLY : NVA1D
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M

#ifdef DOC

!**** *ESPTRLCZAD*


!     Purpose.
!     --------
!           Truncate a spectral state vector.

!**   Interface.
!     ----------
!        *CALL* *ESPTRLCZAD*

!        Explicit arguments :
!        --------------------
!        PVIN  : FULL INPUT SPECTRAL ARRAY
!        PVOUT : TRUNCATED OUTPUT
!        KWTRMIN:LOWER LIMIT OF BAND-PASS (ELLIPTIC TOTAL WN)
!        KWTRMAX:UPPER LIMIT

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Claude Fischer :                   *CNRM/GMAP*
!         after routine SPTRLCZTL

!     Modifications.
!     --------------
!        Original : 98-05-04
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KWTRMAX
INTEGER_M :: KWTRMIN


!     ------------------------------------------------------------------
REAL_B :: PVIN(NVADIM),PVOUT(NVADIM)

REAL_B :: ZMASK(NSEFRE)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIME, III, IKSTAR, IM, IN, JFIE, JLEV, JMLOC, JN, JNM

!     LOCAL REAL SCALARS
REAL_B :: ZKSTAR, ZMASKB



!     1. Determine mask that satisfy truncation criteria :
!        Truncate the state vector to spectral components with total
!        wave number k*: KWTRMIN < k* < KWTRMAX

!     - vorticity, divergence, temperature, humidity, and pressure

III=0
ZMASK(:)=_ZERO_
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JN=0,NCPL4M(IM)-1
    III=III+1
    IN=INT(JN/4)
    ZKSTAR=REAL(NMSMAX,JPRB)*SQRT(&
     &REAL(IM,JPRB)**2/REAL(NMSMAX,JPRB)**2 +&
     &REAL(IN,JPRB)**2/REAL(NSMAX,JPRB)**2 )
    IKSTAR=INT(ZKSTAR)
    IF(IKSTAR < KWTRMIN.OR.IKSTAR > KWTRMAX) THEN
      ZMASK(III)=_ZERO_
    ELSE
      ZMASK(III)=_ONE_
    ENDIF
  ENDDO
ENDDO

!     Mask for mean wind (wavenumber 0)

IF (KWTRMIN > 0) THEN
  ZMASKB=_ZERO_
ELSE
  ZMASKB=_ONE_
ENDIF

!     ------------------------------------------------------------------

!     2. Apply mask

IDIME=0
DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1) THEN
    DO JNM=1,NSEFRE
      DO JLEV=1,NFLEVG
        IDIME=IDIME+1
        PVOUT(IDIME)=PVIN(IDIME)*ZMASK(JNM)
      ENDDO
    ENDDO
  ENDIF
ENDDO

DO JFIE=1,NS2D
  IF(NVA2D(JFIE) == 1) THEN
    DO JNM=1,NSEFRE
      IDIME=IDIME+1
      PVOUT(IDIME)=PVIN(IDIME)*ZMASK(JNM)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!     3. Filter mean wind

DO JFIE=1,2
  DO JLEV=1,NFLEVG
    IF (NVA1D(JFIE,JLEV) == 1) THEN
      IDIME=IDIME+1
      PVOUT(IDIME)=PVIN(IDIME)*ZMASKB
    ENDIF
  ENDDO
ENDDO

IF(IDIME /= NVADIM) THEN
  WRITE(NULOUT,'('' >> ERROR ESPTRLCZAD IDIME /= NVADIM'')')
  CALL ABOR1('ESPTRLCZAD: ABOR1 CALLED')
ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPTRLCZAD
