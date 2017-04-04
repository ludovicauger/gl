SUBROUTINE SURRTMCF(YDERAD)

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOERAD    ,ONLY : TERAD
!USE YOERRTM   ,ONLY : JPGPT, JPGLW, &
!                    & NG1 , NG2 , NG3 , NG4 , NG5 , NG6 , NG7 , NG8 ,&
!                    & NG9 , NG10, NG11, NG12, NG13, NG14, NG15, NG16,&
!                    & NGS1, NGS2, NGS3, NGS4, NGS5, NGS6, NGS7, NGS8,&
!                    & NGS9, NGS10,NGS11,NGS12,NGS13,NGS14,NGS15
USE YOMLUN    ,ONLY : NULOUT
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TERAD),INTENT(INOUT):: YDERAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SURRTMCF',0,ZHOOK_HANDLE)
ASSOCIATE(NREDGLW=>YDERAD%NREDGLW)
WRITE(NULOUT,FMT='("NREDGLW=",I2)') NREDGLW

!-- configuration with 16 spectral intervals 
!   and a total of 256 g-points (16 x 16)

! IF (NREDGLW == 0) THEN

!   JPGPT  = 256
!   JPGLW  = 256

!   NG1  = 16
!   NG2  = 16
!   NG3  = 16
!   NG4  = 16
!   NG5  = 16
!   NG6  = 16
!   NG7  = 16
!   NG8  = 16
!   NG9  = 16
!   NG10 = 16
!   NG11 = 16
!   NG12 = 16
!   NG13 = 16
!   NG14 = 16
!   NG15 = 16
!   NG16 = 16

!   NGS1  = 16
!   NGS2  = 32
!   NGS3  = 48
!   NGS4  = 64
!   NGS5  = 80
!   NGS6  = 96
!   NGS7  = 112
!   NGS8  = 128
!   NGS9  = 144
!   NGS10 = 160
!   NGS11 = 176
!   NGS12 = 192
!   NGS13 = 208
!   NGS14 = 224
!   NGS15 = 240

! !-------------------------------------------------------------------------------
! !-- configuration with 16 spectral intervals 
! !   and a total of 140 g-points (16 x variable number)

! ELSEIF (NREDGLW == 1) THEN

!   JPGPT  = 140
!   JPGLW  = 140

!   NG1  = 10
!   NG2  = 12
!   NG3  = 16
!   NG4  = 14
!   NG5  = 16
!   NG6  = 8
!   NG7  = 12
!   NG8  = 8
!   NG9  = 12
!   NG10 = 6
!   NG11 = 8
!   NG12 = 8
!   NG13 = 4
!   NG14 = 2
!   NG15 = 2
!   NG16 = 2

!   NGS1  = 10
!   NGS2  = 22
!   NGS3  = 38
!   NGS4  = 52
!   NGS5  = 68
!   NGS6  = 76
!   NGS7  = 88
!   NGS8  = 96
!   NGS9  = 108
!   NGS10 = 114
!   NGS11 = 122
!   NGS12 = 130
!   NGS13 = 134
!   NGS14 = 136
!   NGS15 = 138

! !-------------------------------------------------------------------------------
! !-- configuration with 16 spectral intervals 
! !   and a total of 70 g-points (16 x variable number)

! ELSEIF (NREDGLW == 2) THEN

!   JPGPT  = 70
!   JPGLW  = 70

!   NG1  = 4
!   NG2  = 7
!   NG3  = 8
!   NG4  = 7
!   NG5  = 8
!   NG6  = 4
!   NG7  = 6
!   NG8  = 4
!   NG9  = 6
!   NG10 = 3
!   NG11 = 4
!   NG12 = 4
!   NG13 = 2
!   NG14 = 1
!   NG15 = 1
!   NG16 = 1
!   NGS1  = 4
!   NGS2  = 11
!   NGS3  = 19
!   NGS4  = 26
!   NGS5  = 34
!   NGS6  = 38
!   NGS7  = 44
!   NGS8  = 48
!   NGS9  = 54
!   NGS10 = 57
!   NGS11 = 61
!   NGS12 = 65
!   NGS13 = 67
!   NGS14 = 68
!   NGS15 = 69

! ENDIF

!     -----------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SURRTMCF',1,ZHOOK_HANDLE)
END SUBROUTINE SURRTMCF



