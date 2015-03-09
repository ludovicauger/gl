SUBROUTINE ADD_MODERR_AD(YDSPERR,YDGPERR,KSTEP)

!     Purpose.
!     --------
!       Adjoint of adding model error as an increment.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 05-Jul-2006
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSP    , ONLY : SPA3
USE YOMGMV   , ONLY : YRGMV
USE YOMGFL   , ONLY : YRGFL
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMMODERR, ONLY : NTYPE_MODERR, MSTEPERR, MERRSP3, MERRSP2, MERRGFL, &
 & MERRGMV, MERRGMVS, NORDER_MODERR, NSTEP_MODERR, FSTEPERR
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(SPECTRAL_FIELD),  INTENT(INOUT) :: YDSPERR(:)
TYPE(GRIDPOINT_FIELD), INTENT(INOUT) :: YDGPERR(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
INTEGER(KIND=JPIM) :: jj,jf,jl,jb,jg,ilen,ii,jorder
REAL(KIND=JPRB) :: zz
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD_MODERR_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YRGFL%GFL, &
 & GMV=>YRGMV%GMV, GMVS=>YRGMV%GMVS)

IF (NTYPE_MODERR/=2) CALL ABOR1('ADD_MODERR_AD: Error NTYPE_MODERR')

IF (MSTEPERR(KSTEP)>0) THEN

! Periodic forcing
  IF (NORDER_MODERR>0) THEN
    DO jorder=2*NORDER_MODERR,1,-1
      ii=MSTEPERR(KSTEP)+jorder*NSTEP_MODERR
      zz=FSTEPERR(kstep,jorder)

      DO jf=1,YDSPERR(ii)%NS3D
        jg=MERRSP3(jf)
        DO jj=1,NSPEC2
          DO jl=1,NFLEVL
            YDSPERR(ii)%SP3D(jl,jj,jf) = YDSPERR(ii)%SP3D(jl,jj,jf) &
                                     & + zz * SPA3%SP3D(jl,jj,jg)
          ENDDO
        ENDDO
      ENDDO

      DO jf=1,YDSPERR(ii)%NS2D
        jg=MERRSP2(jf)
        DO jj=1,NSPEC2
          YDSPERR(ii)%SP2D(jj,jf) = YDSPERR(ii)%SP2D(jj,jf) + zz * SPA3%SP2D(jj,jg)
        ENDDO
      ENDDO

      DO jb=1,NGPBLKS
        ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

        DO jf=1,YDGPERR(ii)%NG3D
          IF (MERRGMV(jf)>0) THEN
            jg=MERRGMV(jf)
            DO jl=1,NFLEVG
              DO jj=1,ilen
                YDGPERR(ii)%GP3D(jj,jl,jf,jb) = YDGPERR(ii)%GP3D(jj,jl,jf,jb) &
                                            & + zz * GMV(jj,jl,jg,jb)
              ENDDO
            ENDDO
          ELSEIF (MERRGFL(jf)>0) THEN
            jg=MERRGFL(jf)
            DO jl=1,NFLEVG
              DO jj=1,ilen
                YDGPERR(ii)%GP3D(jj,jl,jf,jb) = YDGPERR(ii)%GP3D(jj,jl,jf,jb) &
                                            & + zz * GFL(jj,jl,jg,jb)
              ENDDO
            ENDDO
          ELSE
            CALL ABOR1('ADD_MODERR_TL: Field not found in GMV or GFL')
          ENDIF
        ENDDO

        DO jf=1,YDGPERR(ii)%NG2D
          IF (MERRGMVS(jf)>0) THEN
            jg=MERRGMVS(jf)
            DO jj=1,ilen
              YDGPERR(ii)%GP2D(jj,jf,jb) = YDGPERR(ii)%GP2D(jj,jf,jb)  &
                                       & + zz * GMVS(jj,jg,jb)
            ENDDO
          ELSE
            CALL ABOR1('ADD_MODERR_TL: Field not found in GMVS')
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  ii=MSTEPERR(KSTEP)

! Spectral fields
  DO jf=1,YDSPERR(ii)%NS3D
    jg=MERRSP3(jf)
    DO jj=1,NSPEC2
      DO jl=1,NFLEVL
        YDSPERR(ii)%SP3D(jl,jj,jf) = YDSPERR(ii)%SP3D(jl,jj,jf) + SPA3%SP3D(jl,jj,jg)
      ENDDO
    ENDDO
  ENDDO

  DO jf=1,YDSPERR(ii)%NS2D
    jg=MERRSP2(jf)
    DO jj=1,NSPEC2
      YDSPERR(ii)%SP2D(jj,jf) = YDSPERR(ii)%SP2D(jj,jf) + SPA3%SP2D(jj,jg)
    ENDDO
  ENDDO

! Gridpoint fields
  DO jb=1,NGPBLKS
    ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

    DO jf=1,YDGPERR(ii)%NG3D
      IF (MERRGMV(jf)>0) THEN
        jg=MERRGMV(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            YDGPERR(ii)%GP3D(jj,jl,jf,jb)=YDGPERR(ii)%GP3D(jj,jl,jf,jb)+GMV(jj,jl,jg,jb)
          ENDDO
        ENDDO
      ELSEIF (MERRGFL(jf)>0) THEN
        jg=MERRGFL(jf)
        DO jl=1,NFLEVG
          DO jj=1,ilen
            YDGPERR(ii)%GP3D(jj,jl,jf,jb)=YDGPERR(ii)%GP3D(jj,jl,jf,jb)+GFL(jj,jl,jg,jb)
          ENDDO
        ENDDO
      ELSE
        CALL ABOR1('ADD_MODERR_AD: Field not found in GMV or GFL')
      ENDIF
    ENDDO

    DO jf=1,YDGPERR(ii)%NG2D
      IF (MERRGMVS(jf)>0) THEN
        jg=MERRGMVS(jf)
        DO jj=1,ilen
          YDGPERR(ii)%GP2D(jj,jf,jb) = YDGPERR(ii)%GP2D(jj,jf,jb) + GMVS(jj,jg,jb)
        ENDDO
      ELSE
        CALL ABOR1('ADD_MODERR_AD: Field not found in GMVS')
      ENDIF
    ENDDO
  ENDDO

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ADD_MODERR_AD',1,ZHOOK_HANDLE)
END SUBROUTINE ADD_MODERR_AD
