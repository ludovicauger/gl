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
!        C. Fischer  03-03-31 Use control_vectors.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMLAP   , ONLY : MYMS
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(IN)    :: PVIN
TYPE(control_vector), INTENT(INOUT) :: PVOUT
TYPE(spectral_field) :: zspec
INTEGER_M, INTENT(IN)  :: KTYPE

INTEGER_M :: III,JN,JM,JNM,IN,IM,JF
REAL_B :: ZZ
REAL_B, ALLOCATABLE :: ZFACTOR(:)

IF(KTYPE < 1.OR.KTYPE > 4) THEN
  WRITE(NULOUT,'('' >> ERROR IN LCZTOALD BAD KTYPE '')')
  CALL ABOR1('LCZTOALD: ABOR1 CALLED')
ENDIF

CALL get_cv_init(pvin,zspec)
ALLOCATE(ZFACTOR(zspec%nspec2))

!     1. Calculate the weighting factors
!     ----------------------------------

III=0
DO JM=1,zspec%nump
  im=MYMS(jm)
  DO JNM=1,zspec%ncpl4m(im)
    IN=(JNM-1)/4
    III=III+1
    ZZ=REAL(2**MIN(1,IM),JPRB)*REAL(2**MIN(1,IN),JPRB)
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

DO jf=1,zspec%ns3d
  DO jnm=1,zspec%nspec2
    zspec%sp3d(:,jnm,jf) = ZFACTOR(jnm) * zspec%sp3d(:,jnm,jf)
  ENDDO
ENDDO

DO jf=1,zspec%ns2d
  DO jnm=1,zspec%nspec2
    zspec%sp2d(jnm,jf) = ZFACTOR(jnm) * zspec%sp2d(jnm,jf)
  ENDDO
ENDDO

DEALLOCATE(ZFACTOR)

CALL set_cv_init(pvout,zspec)
CALL DEALLOCATE_SPEC(zspec)

PVOUT%data(pvout%end_ic+1:pvout%nsizel)=PVIN%data(pvin%end_ic+1:pvin%nsizel)

RETURN
END SUBROUTINE LCZTOALD
