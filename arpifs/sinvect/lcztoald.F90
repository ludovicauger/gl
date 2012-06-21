SUBROUTINE LCZTOALD(KTYPE,PVIN,PVOUT)

#ifdef DOC

!**** *LCZTOALD*

!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to Aladin space.
!           KTYPE=1: from Lanczos to Aladin space
!           KTYPE=2: inverse
!           KTYPE=3: square of KTYPE=1
!           KTYPE=4: square of KTYPE=2

!**   Interface.
!     ----------
!        *CALL* *LCZTOALD*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation
!cf      Not implemented for distributed memory for the time being

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        Aladin Technical notes (C. Fischer or G. Radnoti)

!     Author.
!     -------
!        Claude Fischer :                   *Meteo-France*
!         after routine LCZTOIFS (CY18T3)

!     Modifications.
!     --------------
!        Original  : 98-05-12
!        C. Fischer  99-11-05 correction of ZFACTOR (transpose of spectral
!                             array reordering)
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSEFRE   ,NS3D     ,NS2D
USE YEMLAP   , ONLY : NCPLN
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMCVA   , ONLY : NVA3D    ,NVA2D
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(IN)    :: PVIN
TYPE(control_vector), INTENT(INOUT) :: PVOUT
INTEGER_M, INTENT(IN)  :: KTYPE

INTEGER_M :: III,JN,JM,IDIME,JFIE,JNM,JLEV
REAL_B :: ZZ
REAL_B :: ZFACTOR(NSEFRE)

IF(KTYPE < 1.OR.KTYPE > 4) THEN
  WRITE(NULOUT,'('' >> ERROR IN LCZTOALD BAD KTYPE '')')
  CALL ABOR1('LCZTOALD: ABOR1 CALLED')
ENDIF

WRITE(NULERR,*)'NCPLN is never allocated nor defined in the IFS'
CALL ABOR1('This subroutine could not be tested at ECMWF')

!     1. Calculate the weighting factors
!     ----------------------------------

III=0
DO JN=0,NSMAX
  DO JM=0,NCPLN(JN)-1
    III=III+1
    ZZ=REAL(2**MIN(1,JM),JPRB)*REAL(2**MIN(1,JN),JPRB)
    IF(KTYPE == 1) THEN
      ZFACTOR(III)=SQRT( _ONE_/ZZ)
    ELSEIF(KTYPE == 2) THEN
      ZFACTOR(III)=SQRT(ZZ)
    ELSEIF(KTYPE == 3) THEN
      ZFACTOR(III)=_ONE_/ZZ
    ELSEIF(KTYPE == 4) THEN
      ZFACTOR(III)=ZZ
    ENDIF
  ENDDO
ENDDO

!     2. Multiply by weighting factors
!     --------------------------------

!IDIME=0
!DO JFIE=1,NS3D
!  IF(NVA3D(JFIE) == 1) THEN
!    DO JNM=1,NSEFRE
!      DO JLEV=1,NFLEVG
!        IDIME=IDIME+1
!        IF (IDIME >= KSTART .AND. IDIME <= KEND)&
!         &PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
!      ENDDO
!    ENDDO
!  ENDIF
!ENDDO
!
!DO JFIE=1,NS2D
!  IF(NVA2D(JFIE) == 1) THEN
!    DO JNM=1,NSEFRE
!      IDIME=IDIME+1
!      PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
!    ENDDO
!  ENDIF
!ENDDO
!
!IF(IDIME /= NVADIM) THEN
!  WRITE(NULOUT,'('' >> ERROR LCZTOALD IDIME /= NVADIM'')')
!  CALL ABOR1('LCZTOALD: ABOR1 CALLED')
!ENDIF

RETURN
END SUBROUTINE LCZTOALD
