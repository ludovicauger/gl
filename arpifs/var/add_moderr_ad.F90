SUBROUTINE ADD_MODERR_AD(YDSPERR,YDGPERR)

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

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMGMV  , ONLY: GMV, GMVS
USE YOMGFL  , ONLY: GFL
USE YOMDIM  , ONLY: NSPEC2, NFLEVL, NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE MODEL_ERROR, ONLY: NTYPE_MODERR, &
                     & MERRSP3, MERRSP2, MERRGFL, MERRGMV, MERRGMVS
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(SPECTRAL_FIELD),  INTENT(INOUT) :: YDSPERR
TYPE(GRIDPOINT_FIELD), INTENT(INOUT) :: YDGPERR
INTEGER(KIND=JPIM) :: jj,jf,jl,jb,jg,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD_MODERR_AD',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=2.AND.NTYPE_MODERR/=4) &
  & CALL ABOR1('ADD_MODERR_AD: Error NTYPE_MODERR')

DO jf=1,YDSPERR%NS3D
  jg=MERRSP3(jf)
  DO jj=1,NSPEC2
    DO jl=1,NFLEVL
      YDSPERR%SP3D(jl,jj,jf) = YDSPERR%SP3D(jl,jj,jf) + SPA3(jl,jj,jg)
    ENDDO
  ENDDO
ENDDO

DO jf=1,YDSPERR%NS2D
  jg=MERRSP2(jf)
  DO jj=1,NSPEC2
    YDSPERR%SP2D(jj,jf) = YDSPERR%SP2D(jj,jf) + SPA2(jj,jg)
  ENDDO
ENDDO

DO jb=1,NGPBLKS
  ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

  DO jf=1,YDGPERR%NG3D
    IF (MERRGMV(jf)>0) THEN
      jg=MERRGMV(jf)
      DO jl=1,NFLEVG
        DO jj=1,ilen
          YDGPERR%GP3D(jj,jl,jf,jb)=YDGPERR%GP3D(jj,jl,jf,jb)+GMV(jj,jl,jg,jb)
        ENDDO
      ENDDO
    ELSEIF (MERRGFL(jf)>0) THEN
      jg=MERRGFL(jf)
      DO jl=1,NFLEVG
        DO jj=1,ilen
          YDGPERR%GP3D(jj,jl,jf,jb)=YDGPERR%GP3D(jj,jl,jf,jb)+GFL(jj,jl,jg,jb)
        ENDDO
      ENDDO
    ELSE
      CALL ABOR1('ADD_MODERR_AD: Field not found in GMV or GFL')
    ENDIF
  ENDDO

  DO jf=1,YDGPERR%NG2D
    IF (MERRGMVS(jf)>0) THEN
      jg=MERRGMVS(jf)
      DO jj=1,ilen
        YDGPERR%GP2D(jj,jf,jb) = YDGPERR%GP2D(jj,jf,jb) + GMVS(jj,jg,jb)
      ENDDO
    ELSE
      CALL ABOR1('ADD_MODERR_AD: Field not found in GMVS')
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('ADD_MODERR_AD',1,ZHOOK_HANDLE)
END SUBROUTINE ADD_MODERR_AD
