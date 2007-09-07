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
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMGMV  , ONLY: GMV, GMVS
USE YOMGFL  , ONLY: GFL
USE YOMCT3  , ONLY: NSTEP
USE YOMDIM  , ONLY: NSPEC2, NFLEVL, NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE YOMLUN  , ONLY: NULOUT
USE YOMVAR  , ONLY: NSIM4D, NSIM4DL, NUPTRA
USE YOMJQ   , ONLY: SPJQMODERR
USE MODEL_ERROR, ONLY: NTYPE_MODERR, MSTEPERR, SPMODERR, GPMODERR, &
                     & NSERR, NVE3SP, NVE2SP, NVE3GP, NVE2GP, &
                     & NGRBMERRSP, NGRBMERRGP, SPGPMODERR, &
                     & MERRSP3, MERRSP2, MERRGFL, MERRGMV, MERRGMVS, NPRTMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(GRIDPOINT_FIELD) :: YLGRID
TYPE(SPECTRAL_FIELD) :: YLSPEC
INTEGER(KIND=JPIM) :: ic,jj,jf,jl,jb,jg,ilen
CHARACTER(LEN=14) :: clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrmoderr.intfb.h"
#include "grid2spec.intfb.h"
#include "spec_concat.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_TL',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('WEAK_CONSTRAINT_TL: Error NTYPE_MODERR')

ic=MSTEPERR(NSTEP)

IF (ic>0) THEN
  CALL ABOR1('WEAK_CONSTRAINT_TL: Not ready for SPMODERR')
  CALL ALLOCATE_GRID(YLGRID,NVE3GP,NVE2GP,NGRBMERRGP)
  CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)

  DO jf=1,SPMODERR(ic)%NS3D
    jg=MERRSP3(jf)
    DO jj=1,NSPEC2
      DO jl=1,NFLEVL
        YLSPEC%SP3D(jl,jj,jf) = SPA3(jl,jj,jg) &
                     & - SPMODERR(ic)%SP3D(jl,jj,jf)
        SPA3(jl,jj,jg) = SPMODERR(ic)%SP3D(jl,jj,jf)
      ENDDO
    ENDDO
  ENDDO

  DO jf=1,SPMODERR(ic)%NS2D
    jg=MERRSP2(jf)
    DO jj=1,NSPEC2
      YLSPEC%SP2D(jj,jf) = SPA2(jj,jg) &
                & - SPMODERR(ic)%SP2D(jj,jf)
      SPA2(jj,jg) = SPMODERR(ic)%SP2D(jj,jf)
    ENDDO
  ENDDO

  DO jb=1,NGPBLKS
    ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

    DO jf=1,GPMODERR(ic)%NG3D
      IF (MERRGMV(jf)>0) THEN
        jg=MERRGMV(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            YLGRID%GP3D(jj,jl,jf,jb) = GMV(jj,jl,jg,jb) &
                           & - GPMODERR(ic)%GP3D(jj,jl,jf,jb)
            GMV(jj,jl,jg,jb) = GPMODERR(ic)%GP3D(jj,jl,jf,jb)
          ENDDO
        ENDDO
      ELSEIF (MERRGFL(jf)>0) THEN
        jg=MERRGFL(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            YLGRID%GP3D(jj,jl,jf,jb) = GFL(jj,jl,jg,jb) &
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
          YLGRID%GP2D(jj,jf,jb) = GMVS(jj,jg,jb) &
                       & - GPMODERR(ic)%GP2D(jj,jf,jb)
          GMVS(jj,jg,jb) = GPMODERR(ic)%GP2D(jj,jf,jb)
        ENDDO
      ELSE
        CALL ABOR1('WEAK_CONSTRAINT_TL: Field not found in GMVS')
      ENDIF
    ENDDO
  ENDDO

  CALL GRID2SPEC(YLGRID,SPGPMODERR)
  CALL SPEC_CONCAT(YLSPEC,SPGPMODERR,SPJQMODERR(ic))

  IF (NPRTMODERR>=1) &
    & WRITE(NULOUT,*)'WEAK_CONSTRAINT_TL applied, NSTEP, ic=',NSTEP,ic

! Save increment for next outer loop.
  IF (NSIM4D==NSIM4DL) THEN
    clfile(1:14)='spmoderrinXXYY'
    write(clfile(11:12),'(I2.2)')NUPTRA
    write(clfile(13:14),'(I2.2)')ic
    CALL WRMODERR(clfile,SPMODERR(ic),GPMODERR(ic))
  ENDIF

  CALL DEALLOCATE_SPEC(YLSPEC)
  CALL DEALLOCATE_GRID(YLGRID)
ENDIF

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_TL',1,ZHOOK_HANDLE)
END SUBROUTINE WEAK_CONSTRAINT_TL
