SUBROUTINE GRIDPOINT_NORM(YDGRID,CDGREP,LDLEVS)

!     Purpose
!     -------
!       Computes norm of distributed grid point fields.

!     Author
!     ------
!       Y. Tremolet

!     Modifications
!     -------------
!       16-Jan-04: Original
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE GRIDPOINT_FIELDS_MIX, ONLY: GRIDPOINT_FIELD

IMPLICIT NONE

TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGRID
CHARACTER(LEN=*), INTENT(IN) :: cdgrep
LOGICAL, OPTIONAL, INTENT(IN) :: LDLEVS

REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:), znorms(:,:)
REAL(KIND=JPRB) :: zave, zmin, zmax
INTEGER(KIND=JPIM) :: jb,jf,jl,jj,jn,joff,jlen,iflds
LOGICAL :: llevs
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------
#include "gpnorm1.intfb.h"
! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRIDPOINT_NORM',0,ZHOOK_HANDLE)

iflds=YDGRID%NG3D*YDGRID%NFLEVG+YDGRID%NG2D
llevs=.true.
IF (PRESENT(LDLEVS)) llevs=LDLEVS

IF (iflds>0) THEN
  ALLOCATE(ZFIELD(YDGRID%NGPTOT,iflds))
  ALLOCATE(znorms(3,iflds))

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

  CALL GPNORM1(ZFIELD,YDGRID%NGPTOT,iflds,1,1,llevs,PNORMS=znorms)

  WRITE(NULOUT,*)cdgrep,' Grid Point Norms'
  IF (llevs) THEN
    WRITE(NULOUT,'(5(1X,A))') 'FLD','LEV', &
      & '       AVERAGE       ','       MINIMUM       ','       MAXIMUM       '
    jn=0
    DO jf=1,YDGRID%NG3D
      DO jl=1,YDGRID%NFLEVG
        jn=jn+1
        WRITE(NULOUT,999)YDGRID%NGRIB3(jf),jl,znorms(:,jn)
      ENDDO
    ENDDO
    jl=YDGRID%NFLEVG
    DO jf=1,YDGRID%NG2D
      jn=jn+1
      WRITE(NULOUT,999)YDGRID%NGRIB2(jf),jl,znorms(:,jn)
    ENDDO
999 FORMAT(2(1X,I3),3(1X,ES21.14))
  ELSE
    WRITE(NULOUT,'(4(1X,A))') 'FLD', &
      & '       AVERAGE       ','       MINIMUM       ','       MAXIMUM       '
    jn=0
    DO jf=1,YDGRID%NG3D
      zave=SUM(znorms(1,jn+1:jn+YDGRID%NFLEVG))/YDGRID%NFLEVG
      zmin=MINVAL(znorms(2,jn+1:jn+YDGRID%NFLEVG))
      zmax=MAXVAL(znorms(3,jn+1:jn+YDGRID%NFLEVG))
      jn=jn+YDGRID%NFLEVG
      WRITE(NULOUT,888)YDGRID%NGRIB3(jf),zave,zmin,zmax
    ENDDO
    DO jf=1,YDGRID%NG2D
      jn=jn+1
      WRITE(NULOUT,888)YDGRID%NGRIB2(jf),znorms(:,jn)
    ENDDO
888 FORMAT(1X,I3,3(1X,ES21.14))
  ENDIF

  DEALLOCATE(ZFIELD,znorms)
ENDIF

IF (LHOOK) CALL DR_HOOK('GRIDPOINT_NORM',1,ZHOOK_HANDLE)
END SUBROUTINE GRIDPOINT_NORM
