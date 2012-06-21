SUBROUTINE WEAK_CONSTRAINT_AD

!     Purpose.
!     --------
!       Apply weak constraint adjoint.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 19-Aug-2005
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMGFL  , ONLY: GFL
USE YOMGMV  , ONLY: GMV, GMVS
USE YOMCT3  , ONLY: NSTEP
USE YOMDIM  , ONLY: NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE YOMLUN  , ONLY: NULOUT
USE YOMJQ   , ONLY: GPJQMODERR
USE MODEL_ERROR, ONLY: NTYPE_MODERR, MSTEPERR, GPMODERR, &
                     & MERRGFL, MERRGMV, MERRGMVS, NPRTMODERR
USE GRIDPOINT_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ic,jj,jf,jl,jb,jg,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_AD',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('WEAK_CONSTRAINT_AD: Error NTYPE_MODERR')

ic=MSTEPERR(NSTEP)

IF (ic>0) THEN
  DO jb=1,NGPBLKS
    ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

    DO jf=1,GPMODERR(ic)%NG3D
      IF (MERRGMV(jf)>0) THEN
        jg=MERRGMV(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
!TL1:       GPJQMODERR = GMV - GPMODERR
!TL2:       GMV = GPMODERR

!AD2:       GPMODERR = GPMODERR + GMV
!AD2:       GMV = 0.0_JPRB

!AD1:       GPMODERR = GPMODERR - GPJQMODERR
!AD1:       GMV = GMV + GPJQMODERR
!AD1:       GPJQMODERR = 0.0_JPRB

!AD red:    GPMODERR = GMV - GPJQMODERR
!AD red:    GMV = GPJQMODERR

            GPMODERR(ic)%GP3D(jj,jl,jf,jb) = GMV(jj,jl,jg,jb) &
                                         & - GPJQMODERR(ic)%GP3D(jj,jl,jf,jb)
            GMV(jj,jl,jg,jb) = GPJQMODERR(ic)%GP3D(jj,jl,jf,jb)
          ENDDO
        ENDDO
      ELSEIF (MERRGFL(jf)>0) THEN
        jg=MERRGFL(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            GPMODERR(ic)%GP3D(jj,jl,jf,jb) = GFL(jj,jl,jg,jb) &
                                         & - GPJQMODERR(ic)%GP3D(jj,jl,jf,jb)
            GFL(jj,jl,jg,jb) = GPJQMODERR(ic)%GP3D(jj,jl,jf,jb)
          ENDDO
        ENDDO
      ELSE
        CALL ABOR1('WEAK_CONSTRAINT_AD: Field not found in GMV or GFL')
      ENDIF
    ENDDO

    DO jf=1,GPMODERR(ic)%NG2D
      IF (MERRGMVS(jf)>0) THEN
        jg=MERRGMVS(jf)
        DO jj=1,ilen
          GPMODERR(ic)%GP2D(jj,jf,jb) = GMVS(jj,jg,jb) &
                                    & - GPJQMODERR(ic)%GP2D(jj,jf,jb)
          GMVS(jj,jg,jb) = GPJQMODERR(ic)%GP2D(jj,jf,jb)
        ENDDO
      ELSE
        CALL ABOR1('WEAK_CONSTRAINT_AD: Field not found in GMVS')
      ENDIF
    ENDDO
  ENDDO

  CALL HUGIFY_ENDGRID(GPMODERR(ic))
  IF (NPRTMODERR>=1) &
    & WRITE(NULOUT,*)'WEAK_CONSTRAINT_AD applied, NSTEP, ic=',NSTEP,ic
ENDIF

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_AD',1,ZHOOK_HANDLE)
END SUBROUTINE WEAK_CONSTRAINT_AD
