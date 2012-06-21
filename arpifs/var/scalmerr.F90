SUBROUTINE SCALMERR

! Purpose.
! --------
!   Define the inner product for model error control variable.

! Author.
! -------
!   Y. Tremolet

! Modifications.
! --------------
!   Original : 03-01-30
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP , ONLY: MYSETW, NPROCM
USE MODEL_ERROR, ONLY: SPMODERR

IMPLICIT NONE

REAL(KIND=JPRB), ALLOCATABLE :: ZMFACTA(:)
INTEGER(KIND=JPIM) :: jn, js, jl, jf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCALMERR',0,ZHOOK_HANDLE)
ALLOCATE(ZMFACTA(SPMODERR%NSPEC2))

ZMFACTA(:)=2.0_JPRB
IF (MYSETW == NPROCM(0)) THEN
  DO jn=0,SPMODERR%NSMAX
    ZMFACTA(2*jn+1)=1.0_JPRB   ! Real part
    ZMFACTA(2*jn+2)=0.0_JPRB  ! Imaginary part
  ENDDO
ENDIF

DO jf=1,SPMODERR%NS2D
  DO js=1,SPMODERR%NSPEC2
    SPMODERR%SP2D(js,jf)=ZMFACTA(js)
  ENDDO
ENDDO

DO jf=1,SPMODERR%NS3D
  DO js=1,SPMODERR%NSPEC2
    DO jl=1,SPMODERR%NFLEVL
      SPMODERR%SP3D(jl,js,jf)=ZMFACTA(js)
    ENDDO
  ENDDO
ENDDO

DEALLOCATE(ZMFACTA)

IF (LHOOK) CALL DR_HOOK('SCALMERR',1,ZHOOK_HANDLE)
END SUBROUTINE SCALMERR
