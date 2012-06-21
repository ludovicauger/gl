SUBROUTINE CVARMERRIN(YD_PMODERR)

!     Purpose.
!     --------
!       Inverse change of variable for model error control variable
!       (from control variable to model space).

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 30-01-03
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MODEL_ERROR, ONLY: ERRMMN2D, ERRMMN3D
USE YOMDIM, ONLY: NFLEVL
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YD_PMODERR 
INTEGER(KIND=JPIM) :: jf, js, jl
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARMERRIN',0,ZHOOK_HANDLE)
DO jf=1,YD_PMODERR%ns2d
  DO js=1,YD_PMODERR%nspec2
    YD_PMODERR%sp2d(js,jf) = ERRMMN2D(jf) * YD_PMODERR%sp2d(js,jf)
  ENDDO
ENDDO

DO jf=1,YD_PMODERR%ns3d
  DO js=1,YD_PMODERR%nspec2
    DO jl=1,YD_PMODERR%nflevl
      YD_PMODERR%sp3d(jl,js,jf) = ERRMMN3D(jl,jf) * YD_PMODERR%sp3d(jl,js,jf)
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('CVARMERRIN',1,ZHOOK_HANDLE)
END SUBROUTINE CVARMERRIN
