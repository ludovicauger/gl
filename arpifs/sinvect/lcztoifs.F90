SUBROUTINE LCZTOIFS(KTYPE,PVIN,PVOUT)

!**** *LCZTOIFS*

!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to IFS space.
!           KTYPE=1: from Lanczos to IFS space
!           KTYPE=2: inverse
!           KTYPE=3: square of KTYPE=1
!           KTYPE=4: square of KTYPE=2

!**   Interface.
!     ----------
!        *CALL* *LCZTOIFS*

!        Explicit arguments :
!        --------------------
!        None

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
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original  : 93-11-12
!        L.Isaksen : 95-06-06 Reordering of spectral arrays
!        J.Barkmeijer/L.Isaksen : 96-01-28 Bug fix and rewrite
!        M.Fisher  : 99-04-15 TOVS control variable
!        Y.Tremolet: 02-08-13 Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULERR
USE YOMMP , ONLY: MYSETW, NPROCM
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(IN)    :: PVIN
TYPE(control_vector), INTENT(INOUT) :: PVOUT
TYPE(spectral_field) :: zspec
INTEGER_M, INTENT(IN)  :: KTYPE
REAL_B :: ZZ, ZFACTOR
INTEGER_M :: jf, jir, js, jn
INTEGER_M :: nctl3,nctl2,ngrb3,ngrb2

IF(KTYPE < 1.OR.KTYPE > 4) THEN
  WRITE(NULERR,'('' >> ERROR IN LCZTOIFS: BAD KTYPE'')')
  CALL ABOR1('LCZTOIFS: ABOR1 CALLED')
ENDIF

! Case m/=0
ZZ=_TWO_
IF (KTYPE == 1) THEN
  ZFACTOR=SQRT(_ONE_/ZZ)
ELSEIF (KTYPE == 2) THEN
  ZFACTOR=SQRT(ZZ)
ELSEIF (KTYPE == 3) THEN
  ZFACTOR=_ONE_/ZZ
ELSEIF (KTYPE == 4) THEN
  ZFACTOR=ZZ
ENDIF

CALL get_cv_init(pvin,zspec)
zspec%sp3d = ZFACTOR * zspec%sp3d
zspec%sp2d = ZFACTOR * zspec%sp2d

! Special case for M==0
! ---------------------
IF (MYSETW == NPROCM(0)) THEN
  ZZ=_ONE_
  IF (KTYPE == 1) THEN
    ZFACTOR=SQRT(_ONE_/ZZ)
  ELSEIF (KTYPE == 2) THEN
    ZFACTOR=SQRT(ZZ)
  ELSEIF (KTYPE == 3) THEN
    ZFACTOR=_ONE_/ZZ
  ELSEIF (KTYPE == 4) THEN
    ZFACTOR=ZZ
  ENDIF

  DO jf=1,zspec%ns3d
    DO jn=0,zspec%nsmax
      DO jir=0,1
        js=zspec%NASM0(0)+jn*2+jir
        zspec%sp3d(:,js,jf) = zfactor * zspec%sp3d(:,js,jf)
      ENDDO
    ENDDO
  ENDDO

  DO jf=1,zspec%ns2d
    DO jn=0,zspec%nsmax
      DO jir=0,1
        js=zspec%NASM0(0)+jn*2+jir
        zspec%sp2d(js,jf) = zfactor * zspec%sp2d(js,jf)
      ENDDO
    ENDDO
  ENDDO
ENDIF

CALL set_cv_init(pvout,zspec)
CALL DEALLOCATE_SPEC(zspec)

PVOUT%data(pvout%end_ic+1:pvout%nsizel)=PVIN%data(pvin%end_ic+1:pvin%nsizel)

RETURN
END SUBROUTINE LCZTOIFS
