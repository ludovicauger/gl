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
!        M.Leutbecher: 03-04-23 Bug fix
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMLAP   , ONLY : MYMS
USE YOMGRB   , ONLY : NGRBSP2, NGRBSP3
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(IN)    :: PVIN
TYPE(control_vector), INTENT(INOUT) :: PVOUT
TYPE(spectral_field) :: zspecin,zspecout
INTEGER_M, INTENT(IN)  :: KTYPE

INTEGER_M :: III,JN,JM,JNM,IN,IM,JF
REAL_B :: ZZ
REAL_B, ALLOCATABLE :: ZFACTOR(:)

IF(KTYPE < 1.OR.KTYPE > 4) THEN
  WRITE(NULOUT,'('' >> ERROR IN LCZTOALD BAD KTYPE '')')
  CALL ABOR1('LCZTOALD: ABOR1 CALLED')
ENDIF

CALL allocate_spec(zspecin,pvin%nsmax,pvin%nmsmax,pvin%ns3d,pvin%ns2d,pvin%ns1d,NGRBSP3,NGRBSP2)
CALL allocate_spec(zspecout,pvin%nsmax,pvin%nmsmax,pvin%ns3d,pvin%ns2d,pvin%ns1d,NGRBSP3,NGRBSP2)
zspecin=pvin%initcv(:)

!     1. Calculate the weighting factors
!     ----------------------------------

III=0
DO JM=1,zspecin%nump
  im=MYMS(jm)
  DO JNM=1,zspecin%ncpl4m(im)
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

DO jf=1,zspecin%ns3d
  DO jnm=1,zspecin%nspec2
    zspecout%sp3d(:,jnm,jf) = ZFACTOR(jnm) * zspecin%sp3d(:,jnm,jf)
  ENDDO
ENDDO

DO jf=1,zspecin%ns2d
  DO jnm=1,zspecin%nspec2
    zspecout%sp2d(jnm,jf) = ZFACTOR(jnm) * zspecin%sp2d(jnm,jf)
  ENDDO
ENDDO

DEALLOCATE(ZFACTOR)

pvout%initcv(:)=zspecout
IF (PVIN%lmoderr) PVOUT%moderr(:) = PVIN%moderr(:)
IF (PVIN%ltovscv) PVOUT%tovscv(:) = PVIN%tovscv(:)
IF (PVIN%lam1d  ) PVOUT%lamcv (:) = PVIN%lamcv (:)
IF (PVIN%npara>0) PVOUT%params(:) = PVIN%params(:)

CALL DEALLOCATE_SPEC(zspecin)
CALL DEALLOCATE_SPEC(zspecout)

RETURN
END SUBROUTINE LCZTOALD
