SUBROUTINE ADD_MODERR_TL(YDSPERR,YDGPERR,YDSPERR1,YDGPERR1)

!     Purpose.
!     --------
!       Add model error to model state (TL).

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 05-Jul-2006
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMGMV  , ONLY: GMV, GMVS
USE YOMGFL  , ONLY: GFL
USE YOMDIM  , ONLY: NSPEC2, NFLEVL, NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE YOMLUN  , ONLY: NULOUT
USE YOMCT0  , ONLY: NCONF
USE YOMCT3  , ONLY: NSTEP
USE YOM_YGFL, ONLY: YGFL, YGFLC
USE YOMMODEL_ERROR, ONLY: NPRTMODERR, NTYPE_MODERR, &
                     & MERRSP3, MERRSP2, MERRGFL, MERRGMV, MERRGMVS
USE GRIDPOINT_FIELDS_MIX
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

TYPE(SPECTRAL_FIELD),  INTENT(IN) :: YDSPERR
TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGPERR
TYPE(SPECTRAL_FIELD), OPTIONAL,   INTENT(OUT) :: YDSPERR1
TYPE(GRIDPOINT_FIELD), OPTIONAL,  INTENT(OUT) :: YDGPERR1
INTEGER(KIND=JPIM) :: jj,jf,jl,jb,jg,ilen
LOGICAL :: llprt, llevs, llhyb
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm3.intfb.h"
#include "gridpoint_norm.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD_MODERR_TL',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=2.AND.NTYPE_MODERR/=4.AND.NTYPE_MODERR/=5) &
  & CALL ABOR1('ADD_MODERR_TL: Error NTYPE_MODERR')

! Prints equivalents to the ones in RDFPINC
llprt=(NCONF==1).AND.(NPRTMODERR>=1)
llevs=(NPRTMODERR>=2)
llhyb= PRESENT(YDSPERR1)
IF (llprt) THEN
  WRITE(NULOUT,*)'ADD_MODERR_TL: Norms of high res FG'
  CALL SPNORM(0)
  DO jf=1,YGFL%NUMFLDS
    IF(YGFLC(jf)%LGP) THEN
      CALL GPNORM3(GFL,YGFL%NDIM,jf,YGFLC(jf)%CNAME)
    ENDIF
  ENDDO
  WRITE(NULOUT,*)'ADD_MODERR_TL: Norms of low res INCR'
  CALL  SPECTRAL_NORM(YDSPERR,'MODERR')
  CALL GRIDPOINT_NORM(YDGPERR,'MODERR',llevs)
ENDIF

DO jf=1,YDSPERR%NS3D
  jg=MERRSP3(jf)
  DO jj=1,NSPEC2
    DO jl=1,NFLEVL
      IF (LLHYB) YDSPERR1%SP3D(jl,jj,jf)=SPA3(jl,jj,jg)
      SPA3(jl,jj,jg) = SPA3(jl,jj,jg) + YDSPERR%SP3D(jl,jj,jf)
    ENDDO
  ENDDO
ENDDO
DO jf=1,YDSPERR%NS2D
  jg=MERRSP2(jf)
  DO jj=1,NSPEC2
    IF (LLHYB) YDSPERR1%SP2D(jj,jf)=SPA2(jj,jg)
    SPA2(jj,jg) = SPA2(jj,jg) + YDSPERR%SP2D(jj,jf)
  ENDDO
ENDDO
if (llhyb) then
   write(nulout,*) 'spectral norms after updating increments in last simul at nstep=',nstep
   call spnorm(0)
endif
DO jb=1,NGPBLKS
  ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

  DO jf=1,YDGPERR%NG3D
    IF (MERRGMV(jf)>0) THEN
      jg=MERRGMV(jf)
      DO jl=1,NFLEVG
        DO jj=1,ilen
          IF (LLHYB) YDGPERR1%GP3D(jj,jl,jf,jb)=GMV(jj,jl,jg,jb)
          GMV(jj,jl,jg,jb) = GMV(jj,jl,jg,jb) + YDGPERR%GP3D(jj,jl,jf,jb)
        ENDDO
      ENDDO
    ELSEIF (MERRGFL(jf)>0) THEN
      jg=MERRGFL(jf)
      DO jl=1,NFLEVG
        DO jj=1,ilen
          IF (LLHYB) YDGPERR1%GP3D(jj,jl,jf,jb)=GFL(jj,jl,jg,jb)
          GFL(jj,jl,jg,jb) = GFL(jj,jl,jg,jb) + YDGPERR%GP3D(jj,jl,jf,jb)
        ENDDO
      ENDDO
    ELSE
      CALL ABOR1('ADD_MODERR_TL: Field not found in GMV or GFL')
    ENDIF
  ENDDO

  DO jf=1,YDGPERR%NG2D
    IF (MERRGMVS(jf)>0) THEN
      jg=MERRGMVS(jf)
      DO jj=1,ilen
        IF (LLHYB) YDGPERR1%GP2D(jj,jf,jb)=GMVS(jj,jg,jb)
        GMVS(jj,jg,jb) = GMVS(jj,jg,jb) + YDGPERR%GP2D(jj,jf,jb)
      ENDDO
    ELSE
      CALL ABOR1('ADD_MODERR_TL: Field not found in GMVS')
    ENDIF
  ENDDO
ENDDO

IF (llprt) THEN
  WRITE(NULOUT,*)'ADD_MODERR_TL: Norms of high res AN'
  CALL SPNORM(0)
  DO jf=1,YGFL%NUMFLDS
    IF(YGFLC(jf)%LGP) THEN
      CALL GPNORM3(GFL,YGFL%NDIM,jf,YGFLC(jf)%CNAME)
    ENDIF
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('ADD_MODERR_TL',1,ZHOOK_HANDLE)
END SUBROUTINE ADD_MODERR_TL
