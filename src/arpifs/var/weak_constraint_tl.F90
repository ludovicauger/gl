SUBROUTINE WEAK_CONSTRAINT_TL

!     Purpose.
!     --------
!       Apply weak constraint.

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
USE YOMVAR  , ONLY: NSIM4D, NSIM4DL, NUPTRA
USE YOMJQ   , ONLY: GPJQMODERR
USE MODEL_ERROR, ONLY: NTYPE_MODERR, MSTEPERR, GPMODERR, &
                     & MERRGFL, MERRGMV, MERRGMVS, NPRTMODERR
USE GRIDPOINT_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ic,jj,jf,jl,jb,jg,ilen
CHARACTER(LEN=14) :: clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrmoderr.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_TL',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('WEAK_CONSTRAINT_TL: Error NTYPE_MODERR')

ic=MSTEPERR(NSTEP)

IF (ic>0) THEN
  DO jb=1,NGPBLKS
    ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

    DO jf=1,GPMODERR(ic)%NG3D
      IF (MERRGMV(jf)>0) THEN
        jg=MERRGMV(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            GPJQMODERR(ic)%GP3D(jj,jl,jf,jb) = GMV(jj,jl,jg,jb) &
                             & - GPMODERR(ic)%GP3D(jj,jl,jf,jb)
            GMV(jj,jl,jg,jb) = GPMODERR(ic)%GP3D(jj,jl,jf,jb)
          ENDDO
        ENDDO
      ELSEIF (MERRGFL(jf)>0) THEN
        jg=MERRGFL(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            GPJQMODERR(ic)%GP3D(jj,jl,jf,jb) = GFL(jj,jl,jg,jb) &
                             & - GPMODERR(ic)%GP3D(jj,jl,jf,jb)
            GFL(jj,jl,jg,jb) = GPMODERR(ic)%GP3D(jj,jl,jf,jb)
          ENDDO
        ENDDO
      ELSE
        CALL ABOR1('WEAK_CONSTRAINT_TL: Field not found in GMV or GFL')
      ENDIF
    ENDDO

    DO jf=1,GPMODERR(ic)%NG2D
      IF (MERRGMVS(jf)>0) THEN
        jg=MERRGMVS(jf)
        DO jj=1,ilen
          GPJQMODERR(ic)%GP2D(jj,jf,jb) = GMVS(jj,jg,jb) &
                         & - GPMODERR(ic)%GP2D(jj,jf,jb)
          GMVS(jj,jg,jb) = GPMODERR(ic)%GP2D(jj,jf,jb)
        ENDDO
      ELSE
        CALL ABOR1('WEAK_CONSTRAINT_TL: Field not found in GMVS')
      ENDIF
    ENDDO
  ENDDO

  IF (NPRTMODERR>=1) &
    & WRITE(NULOUT,*)'WEAK_CONSTRAINT_TL applied, NSTEP, ic=',NSTEP,ic

! Save increment for next outer loop.
  IF (NSIM4D==NSIM4DL) THEN
    clfile(1:14)='spmoderrinXXYY'
    write(clfile(11:12),'(I2.2)')NUPTRA
    write(clfile(13:14),'(I2.2)')ic
    CALL WRMODERR(clfile,GPMODERR(ic))
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_TL',1,ZHOOK_HANDLE)
END SUBROUTINE WEAK_CONSTRAINT_TL
