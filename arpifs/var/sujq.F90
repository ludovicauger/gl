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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM, ONLY: NFLEVL
USE YOMDYN, ONLY: TSTEP
USE YOMJG, ONLY: FCEMN
USE YOMMP, ONLY: MYLEVS
USE MODEL_ERROR, ONLY: ALPHAQ, ERRMMN2D, ERRMMN3D, LQEQB
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jl, il
REAL(KIND=JPRB) :: zz, zh
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

! -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJQ',0,ZHOOK_HANDLE)
IF (LQEQB) THEN
  ERRMMN2D(:)=1.0_JPRB
  ERRMMN3D(:,:)=1.0_JPRB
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

IF (ALPHAQ>0.0_JPRB) THEN
  zz=1.0_JPRB/SQRT(ALPHAQ)
  ERRMMN3D(:,:) = zz * ERRMMN3D(:,:)
  ERRMMN2D(:)   = zz * ERRMMN2D(:)
ELSE
  CALL ABOR1('SUJQ: ALPHAQ <= ZERO')
ENDIF

! Control vector is per hour.
zh = TSTEP/3600.0
ERRMMN3D(:,:) = zh * ERRMMN3D(:,:)
ERRMMN2D(:)   = zh * ERRMMN2D(:)

IF (LHOOK) CALL DR_HOOK('SUJQ',1,ZHOOK_HANDLE)
END SUBROUTINE SUJQ
