SUBROUTINE SUSRTMCF

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOERAD   , ONLY : NREDGSW
USE YOESRTM  , ONLY : JPGPT, JPGSW ,&
                    & NG16, NG17, NG18, NG19, NG20, NG21, NG22, &
                    & NG23, NG24, NG25, NG26, NG27, NG28, NG29
!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSRTMCF',0,ZHOOK_HANDLE)

!-- configuration with 14 spectral intervals 
!   and a total of 224 g-points (14x16)

!IF (NREDGSW == 0) THEN
!
!  JPGPT  = 224
!  JPGSW  = 224
!
!  NG16 = 16
!  NG17 = 16
!  NG18 = 16
!  NG19 = 16
!  NG20 = 16
!  NG21 = 16
!  NG22 = 16
!  NG23 = 16
!  NG24 = 16
!  NG25 = 16
!  NG26 = 16
!  NG27 = 16
!  NG28 = 16
!  NG29 = 16
!
!!-------------------------------------------------------------------------------
!!-- configuration with 14 spectral intervals
!!   and a total of 112 g-points (14xvariable number)
!
!ELSEIF (NREDGSW == 1) THEN
!
!  JPGPT  = 112
!  JPGSW  = 112
!
!  NG16 = 6
!  NG17 = 12
!  NG18 = 8
!  NG19 = 8
!  NG20 = 10
!  NG21 = 10
!  NG22 = 2
!  NG23 = 10
!  NG24 = 8
!  NG25 = 6
!  NG26 = 6
!  NG27 = 8
!  NG28 = 6
!  NG29 = 12
!
!!-------------------------------------------------------------------------------
!!-- configuration with 14 spectral intervals
!!   and a total of 56 g-points (14xvariable number)
!
!ELSEIF (NREDGSW == 2) THEN
!
!  JPGPT  = 56
!  JPGSW  = 56
!
!  NG16 = 3
!  NG17 = 6
!  NG18 = 4
!  NG19 = 4
!  NG20 = 5
!  NG21 = 5
!  NG22 = 1
!  NG23 = 5
!  NG24 = 4
!  NG25 = 3
!  NG26 = 3
!  NG27 = 4
!  NG28 = 3
!  NG29 = 6
!
!ENDIF

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSRTMCF',1,ZHOOK_HANDLE)
END SUBROUTINE SUSRTMCF


