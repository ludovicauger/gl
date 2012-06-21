SUBROUTINE SPEC2GRID(YDSP,YDGP)

!   Purpose
!   -------
!     Spectral transform from spectral fields to grid point fields.
!
!   Author
!   ------
!     Y. Tremolet
!
!   Modifications
!   -------------
!     Original   19-Jan-04
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMMP   , ONLY: NBSETLEV, NBSETSP
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(IN)    :: YDSP
TYPE(GRIDPOINT_FIELD),INTENT(INOUT) :: YDGP

INTEGER(KIND=JPIM) :: jf,js,jl,jj,jb,jp,ispec,iscal,iwind,igrid
INTEGER(KIND=JPIM), ALLOCATABLE :: ivsetsc(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL :: LLWIND

INTERFACE
#include "inv_trans.h"
END INTERFACE

#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC2GRID',0,ZHOOK_HANDLE)
IF (YDSP%NS3D/=YDGP%NG3D) CALL ABOR1('SPEC2GRID: Error nb 3D fields')
IF (YDSP%NS2G/=YDGP%NG2D) CALL ABOR1('SPEC2GRID: Error nb 2D fields')

! If spectral vor and div and GP U and V convert winds,
! otherwise treat all fields as scalar fields.
! This could be improved a lot...
llwind=  (ASSOCIATED(YDSP%DIV).AND.ASSOCIATED(YDSP%VOR)) &
 & .AND. (ASSOCIATED(YDGP%W_U).AND.ASSOCIATED(YDGP%W_V))

iwind=0
IF (llwind) iwind=2
iscal=YDSP%NS3D-iwind
ISPEC = iscal*YDSP%NFLEVL + YDSP%NS2D

! Spectral work space
! -------------------
ALLOCATE(ZSP(ISPEC,YDSP%NSPEC2))
jj=0
DO jf=1,iscal
  DO js=1,YDSP%NSPEC2
    DO jl=1,YDSP%NFLEVL
      ZSP(jj+jl,js)=YDSP%SP3D(jl,js,iwind+jf)
    ENDDO
  ENDDO
  jj=jj+YDSP%NFLEVL
ENDDO
DO jf=1,YDSP%NS2D
  DO js=1,YDSP%NSPEC2
    ZSP(jj+jf,js)=YDSP%SP2D(js,jf)
  ENDDO
ENDDO

! Setup stuff for INV_TRANS
! -------------------------
ALLOCATE(IVSETSC(iscal*YDGP%NFLEVG+YDGP%NG2D))
DO jf=1,iscal
  jj=(jf-1)*YDGP%NFLEVG
  IVSETSC(jj+1:jj+YDGP%NFLEVG)=NBSETLEV(:)
ENDDO
jj=iscal*YDGP%NFLEVG
DO jf=1,YDGP%NG2D
  IVSETSC(jj+jf)=NBSETSP
ENDDO

! Grid-point work space
! ---------------------
igrid=YDGP%NG3D*YDGP%NFLEVG+YDGP%NG2D
ALLOCATE(ZGP(YDGP%NPROMA,igrid,YDGP%NGPBLKS))

! Call transforms
! ---------------
IF (LLWIND) THEN
  CALL INV_TRANS(PSPVOR=YDSP%VOR, PSPDIV=YDSP%DIV, PSPSCALAR=ZSP, PGP=ZGP, &
               & KPROMA=YDGP%NPROMA, KVSETSC=IVSETSC, KVSETUV=NBSETLEV)  
ELSE
  CALL INV_TRANS(PSPSCALAR=ZSP, PGP=ZGP, &
               & KPROMA=YDGP%NPROMA, KVSETSC=IVSETSC)  
ENDIF

! Store grid-point fields
! -----------------------
jj=0
DO jf=1,YDGP%NG3D
  DO jb=1,YDGP%NGPBLKS
    DO jl=1,YDGP%NFLEVG
      DO jp=1,YDGP%NPROMA
        YDGP%GP3D(jp,jl,jf,jb)=ZGP(jp,jj+jl,jb)
      ENDDO
    ENDDO
  ENDDO
  jj=jj+YDGP%NFLEVG
ENDDO
DO jf=1,YDGP%NG2D
  DO jb=1,YDGP%NGPBLKS
    DO jp=1,YDGP%NPROMA
      YDGP%GP2D(jp,jf,jb)=ZGP(jp,jj+jf,jb)
    ENDDO
  ENDDO
ENDDO

CALL HUGIFY_ENDGRID(YDGP)

! Finishing
! ---------
DEALLOCATE(IVSETSC)
DEALLOCATE(ZSP)
DEALLOCATE(ZGP)

IF (LHOOK) CALL DR_HOOK('SPEC2GRID',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC2GRID
