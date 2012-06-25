MODULE YOMCLTC

!****---------------------------------------------------------------------------
! NLONTC,NLATTC : size of the first input grid c931 data (reference SST analysis)
! LAKEFIELD : use a second field to describe some lakes Ts
! NLONTCLK,NLATTCLK : size of the second input grid c931 data (SST over lakes)
!****---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

INTEGER(KIND=JPIM) :: NLONTC , NLATTC , NLONTCLK , NLATTCLK
LOGICAL :: LAKEFIELD

!****---------------------------------------------------------------------------
END MODULE YOMCLTC
