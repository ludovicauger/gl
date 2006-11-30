SUBROUTINE ADDMODERR

!     Purpose.
!     --------
!       Add model error forcing.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 10-Jul-2004
!        Y.Tremolet    28-Jul-2005 Add model error in grid point space
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMGFL  , ONLY: GFLT1
USE YOMGMV  , ONLY: GMVT1, GMVT1S
USE YOMCT3  , ONLY: NSTEP
USE YOMDIM  , ONLY: NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE YOMLUN  , ONLY: NULOUT
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NDIM_MODERR, FACTERR, GPMODERR, &
                     & MERRGFL, MERRGMV, MERRGMVS, NPRTMODERR
USE GRIDPOINT_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jc,jj,jf,jl,jb,jg,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERR',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=2) CALL ABOR1('ADDMODERR: Error NTYPE_MODERR')

DO jc=1,NDIM_MODERR
  IF (FACTERR(jc,NSTEP)/=0.0_JPRB) THEN

    DO jb=1,NGPBLKS
      ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

      DO jf=1,GPMODERR(jc)%NG3D
        IF (MERRGMV(jf)>0) THEN
          jg=MERRGMV(jf)
          DO jl=1,NFLEVG
            DO jj=1,ilen
              GMVT1(jj,jl,jg,jb) = GMVT1(jj,jl,jg,jb) &
                    & + FACTERR(jc,NSTEP)*GPMODERR(jc)%GP3D(jj,jl,jf,jb)
            ENDDO
          ENDDO
        ELSEIF (MERRGFL(jf)>0) THEN
          jg=MERRGFL(jf)
          DO jl=1,NFLEVG
            DO jj=1,ilen
              GFLT1(jj,jl,jg,jb) = GFLT1(jj,jl,jg,jb) &
                    & + FACTERR(jc,NSTEP)*GPMODERR(jc)%GP3D(jj,jl,jf,jb)
            ENDDO
          ENDDO
        ELSE
          CALL ABOR1('ADDMODERR: Field not found in GMV or GFL')
        ENDIF
      ENDDO

      DO jf=1,GPMODERR(jc)%NG2D
        IF (MERRGMVS(jf)>0) THEN
          jg=MERRGMVS(jf)
          DO jj=1,ilen
            GMVT1S(jj,jg,jb) = GMVT1S(jj,jg,jb) &
                    & + FACTERR(jc,NSTEP)*GPMODERR(jc)%GP2D(jj,jf,jb)
          ENDDO
        ELSE
          CALL ABOR1('ADDMODERR: Field not found in GMVS')
        ENDIF
      ENDDO
    ENDDO

    IF (NPRTMODERR>=2) WRITE(NULOUT,*)'ADDMODERR: Added forcing NSTEP=',NSTEP

  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('ADDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERR
