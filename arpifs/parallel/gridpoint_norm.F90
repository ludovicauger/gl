SUBROUTINE GRIDPOINT_NORM(YDGRID,CDGREP)

!     Purpose
!     -------
!       Computes norm of distributed grid point fields.
!
!     Author
!     ------
!       Y. Tremolet
!
!     Modifications
!     -------------
!       16-Jan-04: Original
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE GRIDPOINT_FIELDS, ONLY: GRIDPOINT_FIELD

IMPLICIT NONE

TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGRID
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: cdgrep

REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:)
INTEGER(KIND=JPIM) :: jb,jf,jl,jj,jn,joff,jlen,iflds
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------
#include "gpnorm1.intfb.h"
! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRIDPOINT_NORM',0,ZHOOK_HANDLE)

iflds=YDGRID%NG3D*YDGRID%NFLEVG+YDGRID%NG2D

IF (iflds>0) THEN
  IF (PRESENT(cdgrep)) WRITE(NULOUT,*)cdgrep,' Grid Point Norms'

  ALLOCATE(ZFIELD(YDGRID%NGPTOT,iflds))

  DO jb=1,YDGRID%NGPBLKS
    joff=(jb-1)*YDGRID%NPROMA
    jlen=MIN(YDGRID%NPROMA,YDGRID%NGPTOT-joff)
    jn=0
    DO jf=1,YDGRID%NG3D
      DO jl=1,YDGRID%NFLEVG
        jn=jn+1
        DO jj=1,jlen
          ZFIELD(joff+jj,jn)=YDGRID%GP3D(jj,jl,jf,jb)
        ENDDO
      ENDDO
    ENDDO
    DO jf=1,YDGRID%NG2D
      jn=jn+1
      DO jj=1,jlen
        ZFIELD(joff+jj,jn)=YDGRID%GP2D(jj,jf,jb)
      ENDDO
    ENDDO
  ENDDO

  CALL GPNORM1(ZFIELD,YDGRID%NGPTOT,iflds,1,1)
  DEALLOCATE(ZFIELD)
ENDIF

IF (LHOOK) CALL DR_HOOK('GRIDPOINT_NORM',1,ZHOOK_HANDLE)
END SUBROUTINE GRIDPOINT_NORM
