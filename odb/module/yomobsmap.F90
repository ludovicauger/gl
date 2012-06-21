MODULE yomobsmap

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

character(len=4), parameter :: magic_omap = 'OMAP'

INTEGER(KIND=JPIM), parameter :: hdrlen = 10
INTEGER(KIND=JPIM) :: header(hdrlen)

logical bypass_vproc_checking

END MODULE yomobsmap
