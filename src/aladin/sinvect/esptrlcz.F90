SUBROUTINE ESPTRLCZ(YD_PVIN,KWTRMIN,KWTRMAX)

!**** *ESPTRLCZ*

!     Purpose.
!     --------
!           Truncate a spectral state vector.
!       ESPTRLCZ replaces ESPTRLCZTL and ESPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C.Soci     07-Oct-2004 CY29 number of arguments in allocate_spec updated
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA, ONLY: NGRBVAR
USE YOMLAP, ONLY: NVALUE
USE YEMLAP, ONLY: MVALUE
USE SPECTRAL_FIELDS_MOD ,ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), &
     &                          ALLOCATE_SPEC, DEALLOCATE_SPEC
USE CONTROL_VECTORS ,ONLY : CONTROL_VECTOR

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVIN
INTEGER(KIND=JPIM),INTENT(IN)      :: KWTRMIN
INTEGER(KIND=JPIM),INTENT(IN)      :: KWTRMAX

!     ------------------------------------------------------------------

TYPE(spectral_field) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: jf, im, jnm, in, ikstar
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "fkstar.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPTRLCZ',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL allocate_spec(YL_ZSPEC,YD_PVIN%nsmax,YD_PVIN%nmsmax,YD_PVIN%ns3d,YD_PVIN%ns2d,YD_PVIN%ns1d,NGRBVAR)
YL_ZSPEC=YD_PVIN%initcv(:)

!     ------------------------------------------------------------------

DO jf=1,YL_ZSPEC%ns3d
  DO jnm=1,YL_ZSPEC%nspec2
    im=MVALUE(jnm)
    in=NVALUE(jnm)
    ikstar=FKSTAR(in,im,YL_ZSPEC%nsmax,YL_ZSPEC%nmsmax)
    IF (ikstar>=KWTRMIN .AND. ikstar<=KWTRMAX) THEN
      YL_ZSPEC%sp3d(:,jnm,jf) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO jf=1,YL_ZSPEC%ns2d
  DO jnm=1,YL_ZSPEC%nspec2
    im=MVALUE(jnm)
    in=NVALUE(jnm)
    ikstar=FKSTAR(in,im,YL_ZSPEC%nsmax,YL_ZSPEC%nmsmax)
    IF (ikstar>=KWTRMIN .AND. ikstar<=KWTRMAX) THEN
      YL_ZSPEC%sp2d(jnm,jf) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

YD_PVIN%initcv(:)=YL_ZSPEC

IF (KWTRMIN > 0) THEN
  DO jf=1,YL_ZSPEC%ns1d
    YL_ZSPEC%sp1d(:,jf) = 0.0_JPRB
  ENDDO
  IF (YD_PVIN%lam1d) YD_PVIN%lamcv(:) = 0.0_JPRB
ENDIF

CALL DEALLOCATE_SPEC(YL_ZSPEC)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPTRLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE ESPTRLCZ
