SUBROUTINE SPEC2GRIDAD(YDSP,YDGP)

!   Purpose
!   -------
!     Adjoint of spectral transform from spectral fields to grid point fields.

!   Author
!   ------
!     Y. Tremolet

!   Modifications
!   -------------
!     Original   02-Aug-05
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMMP   , ONLY: NBSETLEV, NBSETSP
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
TYPE(GRIDPOINT_FIELD),INTENT(INOUT) :: YDGP

LOGICAL :: LLWIND, LL2D
INTEGER(KIND=JPIM) :: ivsetsc2(1)
INTEGER(KIND=JPIM) :: jj,jf
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_transad.h"
#include "abor1.intfb.h"
#include "spec_imzero.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC2GRIDAD',0,ZHOOK_HANDLE)
IF (YDSP%NS3D/=YDGP%NG3D) CALL ABOR1('SPEC2GRIDAD: Error nb 3D fields')
IF (YDSP%NS2G/=YDGP%NG2D) CALL ABOR1('SPEC2GRIDAD: Error nb 2D fields')

! If spectral vor and div and GP U and V convert winds,
! otherwise treat all fields as scalar fields.
! This could be improved a lot...
llwind=  (ASSOCIATED(YDSP%DIV).AND.ASSOCIATED(YDSP%VOR)) &
 & .AND. (ASSOCIATED(YDGP%W_U).AND.ASSOCIATED(YDGP%W_V))
ll2d = (YDSP%NS2G>0.AND.YDGP%NG2D>0)

IF (LL2D) THEN
  IVSETSC2(1)=NBSETSP
  ALLOCATE(ZSP(1:YDSP%NS2G,YDSP%NSPEC2))
  DO jf=1,YDSP%NS2D
    DO jj=1,YDSP%NSPEC2
      ZSP(jf,jj)=YDSP%SP2D(jj,jf)
    ENDDO
  ENDDO
  IF (LLWIND) THEN
    CALL INV_TRANSAD(PSPVOR=YDSP%VOR,  PSPDIV=YDSP%DIV,  &
                   & PGPUV =YDGP%WIND, KVSETUV=NBSETLEV, &
                   & PSPSC3A=YDSP%SCAL , PGP3A  =YDGP%SCAL, &
                   & KVSETSC3A=NBSETLEV, KPROMA=YDGP%NPROMA, &
                   & PSPSC2=ZSP, PGP2=YDGP%GP2D, KVSETSC2=IVSETSC2)
  ELSE
    CALL INV_TRANSAD(PSPSC3A=YDSP%SCAL , PGP3A  =YDGP%SCAL, &
                   & KVSETSC3A=NBSETLEV, KPROMA=YDGP%NPROMA, &
                   & PSPSC2=ZSP, PGP2=YDGP%GP2D, KVSETSC2=IVSETSC2)
  ENDIF
  DO jf=1,YDSP%NS2D
    DO jj=1,YDSP%NSPEC2
      YDSP%SP2D(jj,jf)=ZSP(jf,jj)
    ENDDO
  ENDDO
  DEALLOCATE(ZSP)
ELSE
  IF (LLWIND) THEN
    CALL INV_TRANSAD(PSPVOR=YDSP%VOR,  PSPDIV=YDSP%DIV,  &
                   & PGPUV =YDGP%WIND, KVSETUV=NBSETLEV, &
                   & PSPSC3A=YDSP%SCAL , PGP3A  =YDGP%SCAL, &
                   & KVSETSC3A=NBSETLEV, KPROMA=YDGP%NPROMA)
  ELSE
    IF(ASSOCIATED(YDSP%SCAL))THEN
      CALL INV_TRANSAD(PSPSC3A=YDSP%SCAL , PGP3A  =YDGP%SCAL, &
                   & KVSETSC3A=NBSETLEV, KPROMA=YDGP%NPROMA)
    ENDIF
  ENDIF
ENDIF

CALL SPEC_IMZERO(YDSP)

IF (LHOOK) CALL DR_HOOK('SPEC2GRIDAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC2GRIDAD
