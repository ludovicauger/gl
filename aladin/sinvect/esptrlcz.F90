SUBROUTINE ESPTRLCZ(PVIN,KWTRMIN,KWTRMAX)

#include "tsmbkind.h"

USE YOMGRB, ONLY: NGRBSP2, NGRBSP3
USE YOMLAP, ONLY: NVALUE
USE YEMLAP, ONLY: MVALUE
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

#ifdef DOC

!**** *ESPTRLCZ*


!     Purpose.
!     --------
!           Truncate a spectral state vector.
!       ESPTRLCZ replaces ESPTRLCZTL and ESPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...
!

!**   Interface.
!     ----------
!        *CALL* *ESPTRLCZ*

!        Explicit arguments :
!        --------------------
!        PVIN  : FULL INPUT SPECTRAL ARRAY - TRUNCATED OUTPUT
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
!         after routine SPTRLCZ

!     Modifications.
!     --------------
!        Original : 03-03-26
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE
TYPE(control_vector) :: PVIN
INTEGER_M :: KWTRMIN, KWTRMAX
TYPE(spectral_field) :: zspec
INTEGER_M :: jf, jm, im, js, len, jnm, in, ikstar

#include "fkstar.h"

!     ------------------------------------------------------------------

CALL allocate_spec(zspec,pvin%nsmax,pvin%nmsmax,pvin%ns3d,pvin%ns2d,pvin%ns1d,NGRBSP3,NGRBSP2)
zspec=pvin%initcv(:)

!     ------------------------------------------------------------------

DO jf=1,zspec%ns3d
  DO jnm=1,zspec%nspec2
    im=MVALUE(jnm)
    in=NVALUE(jnm)
    ikstar=FKSTAR(in,im,zspec%nsmax,zspec%nmsmax)
    IF (ikstar>=KWTRMIN .AND. ikstar<=KWTRMAX) THEN
      zspec%sp3d(:,jnm,jf) = _ZERO_
    ENDIF
  ENDDO
ENDDO

DO jf=1,zspec%ns2d
  DO jnm=1,zspec%nspec2
    im=MVALUE(jnm)
    in=NVALUE(jnm)
    ikstar=FKSTAR(in,im,zspec%nsmax,zspec%nmsmax)
    IF (ikstar>=KWTRMIN .AND. ikstar<=KWTRMAX) THEN
      zspec%sp2d(jnm,jf) = _ZERO_
    ENDIF
  ENDDO
ENDDO

pvin%initcv(:)=zspec

IF (KWTRMIN > 0) THEN
  DO jf=1,zspec%ns1d
    zspec%sp1d(:,jf) = _ZERO_
  ENDDO
  IF (pvin%lam1d) pvin%lamcv(:) = _ZERO_
ENDIF

CALL DEALLOCATE_SPEC(zspec)

RETURN
END SUBROUTINE ESPTRLCZ
