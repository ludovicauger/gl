MODULE TYPE_FPOSBUF

USE PARKIND1  ,ONLY : JPRB
USE YOMFP4L , ONLY : TRQFP

IMPLICIT NONE

SAVE

! Post-prpcessing data derived type :
! =================================

! YRQPHY: fields request
! FPBUF : cache-blocked data array

TYPE FPOSBUF


TYPE(TRQFP)               :: YRQPHY
REAL(KIND=JPRB)    , POINTER :: FPBUF(:,:,:) => NULL()

END TYPE FPOSBUF

END MODULE TYPE_FPOSBUF
