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
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMGMV  , ONLY: GMV, GMVS
USE YOMGFL  , ONLY: GFL
USE YOMCT3  , ONLY: NSTEP
USE YOMDIM  , ONLY: NSPEC2, NFLEVL, NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE YOMLUN  , ONLY: NULOUT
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "grid2specad.intfb.h"
#include "spec_split.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_AD',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('WEAK_CONSTRAINT_AD: Error NTYPE_MODERR')

ic=MSTEPERR(NSTEP)

IF (ic>0) THEN
  CALL ABOR1('WEAK_CONSTRAINT_AD: Not ready for SPMODERR')
  CALL ALLOCATE_GRID(YLGRID,NVE3GP,NVE2GP,NGRBMERRGP)
  CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)

  CALL SPEC_SPLIT(SPJQMODERR(ic),YLSPEC,SPGPMODERR)
  CALL GRID2SPECAD(YLGRID,SPGPMODERR)

  DO jf=1,SPMODERR(ic)%NS3D
    jg=MERRSP3(jf)
    DO jj=1,NSPEC2
      DO jl=1,NFLEVL
        SPMODERR(ic)%SP3D(jl,jj,jf) = SPA3(jl,jj,jg) &
      &                             - YLSPEC%SP3D(jl,jj,jf)
        SPA3(jl,jj,jg) = YLSPEC%SP3D(jl,jj,jf)
      ENDDO
    ENDDO
  ENDDO

  DO jf=1,SPMODERR(ic)%NS2D
    jg=MERRSP2(jf)
    DO jj=1,NSPEC2
      SPMODERR(ic)%SP2D(jj,jf) = SPA2(jj,jg) &
    &                          - YLSPEC%SP2D(jj,jf)
      SPA2(jj,jg) = YLSPEC%SP2D(jj,jf)
    ENDDO
  ENDDO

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
                                         & - YLGRID%GP3D(jj,jl,jf,jb)
            GMV(jj,jl,jg,jb) = YLGRID%GP3D(jj,jl,jf,jb)
          ENDDO
        ENDDO
      ELSEIF (MERRGFL(jf)>0) THEN
        jg=MERRGFL(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            GPMODERR(ic)%GP3D(jj,jl,jf,jb) = GFL(jj,jl,jg,jb) &
                                         & - YLGRID%GP3D(jj,jl,jf,jb)
            GFL(jj,jl,jg,jb) = YLGRID%GP3D(jj,jl,jf,jb)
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
                                    & - YLGRID%GP2D(jj,jf,jb)
          GMVS(jj,jg,jb) = YLGRID%GP2D(jj,jf,jb)
        ENDDO
      ELSE
        CALL ABOR1('WEAK_CONSTRAINT_AD: Field not found in GMVS')
      ENDIF
    ENDDO
  ENDDO

  CALL HUGIFY_ENDGRID(GPMODERR(ic))

  CALL DEALLOCATE_SPEC(YLSPEC)
  CALL DEALLOCATE_GRID(YLGRID)

  IF (NPRTMODERR>=1) &
    & WRITE(NULOUT,*)'WEAK_CONSTRAINT_AD applied, NSTEP, ic=',NSTEP,ic
ENDIF

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT_AD',1,ZHOOK_HANDLE)
END SUBROUTINE WEAK_CONSTRAINT_AD
