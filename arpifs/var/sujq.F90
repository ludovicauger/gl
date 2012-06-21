SUBROUTINE SUJQ

!     Purpose.
!     --------
!       Setup model error covariance matrix.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 30-01-03
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM, ONLY: NFLEVL
USE YOMDYN, ONLY: TSTEP
USE YOMJG, ONLY: FCEMN
USE YOMMP, ONLY: MYLEVS
USE MODEL_ERROR, ONLY: ALPHAQ, ERRMMN2D, ERRMMN3D, LQEQB
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE
INTEGER_M :: jl, il
REAL_B :: zz, zh

! -----------------------------------------------------------------

IF (LQEQB) THEN
  ERRMMN2D(:)=_ONE_
  ERRMMN3D(:,:)=_ONE_
ELSE
  DO jl=1,NFLEVL
    il=MYLEVS(jl)
    ERRMMN3D(jl,1)=FCEMN%VO(il)
    ERRMMN3D(jl,2)=FCEMN%D (il)
    ERRMMN3D(jl,3)=FCEMN%T (il)
    ERRMMN3D(jl,4)=FCEMN%Q (il)
    IF (YO3%LSP) THEN
      ERRMMN3D(jl,5)=FCEMN%O3(il)
    ENDIF
  ENDDO
  ERRMMN2D(1)=FCEMN%PSU
ENDIF

IF (ALPHAQ>_ZERO_) THEN
  zz=_ONE_/SQRT(ALPHAQ)
  ERRMMN3D(:,:) = zz * ERRMMN3D(:,:)
  ERRMMN2D(:)   = zz * ERRMMN2D(:)
ELSE
  CALL ABOR1('SUJQ: ALPHAQ <= ZERO')
ENDIF

! Control vector is per hour.
zh = TSTEP/3600.0
ERRMMN3D(:,:) = zh * ERRMMN3D(:,:)
ERRMMN2D(:)   = zh * ERRMMN2D(:)

RETURN
END SUBROUTINE SUJQ
