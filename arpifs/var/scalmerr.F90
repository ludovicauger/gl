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
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP , ONLY: MYSETW, NPROCM
USE MODEL_ERROR, ONLY: SPMODERR

IMPLICIT NONE

REAL_B, ALLOCATABLE :: ZMFACTA(:)
INTEGER_M :: jn, js, jl, jf

!    -------------------------------------------------------------

ALLOCATE(ZMFACTA(SPMODERR%NSPEC2))

ZMFACTA(:)=_TWO_
IF (MYSETW == NPROCM(0)) THEN
  DO jn=0,SPMODERR%NSMAX
    ZMFACTA(2*jn+1)=_ONE_   ! Real part
    ZMFACTA(2*jn+2)=_ZERO_  ! Imaginary part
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

RETURN
END SUBROUTINE SCALMERR
