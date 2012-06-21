SUBROUTINE SPTRLCZ(PVIN,KWTRMIN,KWTRMAX)

#include "tsmbkind.h"

USE YOMGRB, ONLY: NGRBSP2, NGRBSP3
USE YOMLAP, ONLY: MYMS
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

!     Purpose.
!     --------
!       Truncate a spectral state vector.
!       SPTRLCZ replaces SPTRLCZTL and SPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...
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
TYPE(control_vector) :: PVIN
INTEGER_M :: KWTRMIN, KWTRMAX
TYPE(spectral_field) :: zspec
INTEGER_M :: jf, jm, im, js, len

!     ------------------------------------------------------------------

CALL allocate_spec(zspec,pvin%nsmax,pvin%nmsmax,pvin%ns3d,pvin%ns2d,pvin%ns1d,NGRBSP3,NGRBSP2)
zspec=pvin%initcv(:)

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

DO jf=1,zspec%ns3d
  DO jm=1,zspec%nump
    im=MYMS(jm)
    IF (im<KWTRMIN .OR. im>KWTRMAX) THEN
      len=2*(zspec%nsmax-im+1)-1
      js=zspec%nasm0(im)
      zspec%sp3d(:,js:js+len,jf) = _ZERO_
    ENDIF
  ENDDO
ENDDO

DO jf=1,zspec%ns2d
  DO jm=1,zspec%nump
    im=MYMS(jm)
    IF (im>=KWTRMIN .AND. im<=KWTRMAX) THEN
      len=2*(zspec%nsmax-im+1)-1
      js=zspec%nasm0(im)
      zspec%sp2d(js:js+len,jf)= _ZERO_
    ENDIF
  ENDDO
ENDDO

pvin%initcv(:)=zspec
CALL DEALLOCATE_SPEC(zspec)

RETURN
END SUBROUTINE SPTRLCZ
