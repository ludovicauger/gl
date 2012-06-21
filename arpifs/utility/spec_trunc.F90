SUBROUTINE SPEC_TRUNC(spec,ksmin,ksmax)

#include "tsmbkind.h"

USE YOMLAP, ONLY: MYMS
USE SPECTRAL_FIELDS

!     Purpose.
!     --------
!       Truncate a spectral field.
!
!     Author.
!     -------
!       Y. Tremolet
!
!     Modifications.
!     --------------
!       Original : 02-08-02
!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(spectral_field), INTENT(INOUT) :: spec
INTEGER_M, INTENT(IN) :: ksmin, ksmax
INTEGER_M :: jf, jm, im, js, len

!     ------------------------------------------------------------------
!     1. Determine mask that satisfy truncation criteria :
!        Truncate the state vector to spectral components with total
!        wave number n: KWTRMIN < n < KWTRMAX
!
!III=0
!DO JN=0,NSMAX
!  DO JM=-JN,JN
!    III=III+1
!    IF(JN < KWTRMIN.OR.JN > KWTRMAX) THEN
!      ZMASK(III)=_ZERO_
!    ELSE
!      ZMASK(III)=_ONE_
!    ENDIF
!  ENDDO
!ENDDO
!
!     ------------------------------------------------------------------

DO jf=1,spec%ns3d
  DO jm=1,spec%nump
    im=MYMS(jm)
    IF (im<ksmin .OR. im>ksmax) THEN
      len=2*(spec%nsmax-im+1)-1
      js=spec%nasm0(im)
      spec%sp3d(:,js:js+len,jf) = _ZERO_
    ENDIF
  ENDDO
ENDDO

DO jf=1,spec%ns2d
  DO jm=1,spec%nump
    im=MYMS(jm)
    IF (im>=ksmin .AND. im<=ksmax) THEN
      len=2*(spec%nsmax-im+1)-1
      js=spec%nasm0(im)
      spec%sp2d(js:js+len,jf)= _ZERO_
    ENDIF
  ENDDO
ENDDO

RETURN
END SUBROUTINE SPEC_TRUNC
