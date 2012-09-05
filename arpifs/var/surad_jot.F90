SUBROUTINE SURAD_JOT( KSATGRP, YD_SATGRP_TABLE, CD_OBSTYPE_NAME, YD_JOT, KJOTTSZ )

!**** *SURAD  - Set up the Jo table structures for radiance data 

!     Author: Extracted from SURAD by A. Geer
!     Date  : 03-Jan-2012

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARDIMO  , ONLY : JPXVAR
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSATS  , ONLY : SATGRP_T
USE YOMCOSJO , ONLY : JOT_T, NJOTISZ, NPRTBINS
USE YOMCOCTP,  ONLY : CCMO_LEN
USE YOMNMEV,   ONLY : NODEV1

IMPLICIT NONE

INTEGER(KIND=JPIM),      INTENT(IN)  :: KSATGRP
TYPE(satgrp_t),          INTENT(IN)  :: YD_SATGRP_TABLE(KSATGRP)
CHARACTER(LEN=CCMO_LEN), INTENT(IN)  :: CD_OBSTYPE_NAME
TYPE(JOT_T)       ,      INTENT(OUT) :: YD_JOT
INTEGER(KIND=JPIM),      INTENT(OUT) :: KJOTTSZ

INTEGER(KIND=JPIM) :: J,ICDTYP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SURAD_JOT',0,ZHOOK_HANDLE)

ALLOCATE(YD_JOT%jost(KSATGRP))

YD_JOT%size=KSATGRP
YD_JOT%name=CD_OBSTYPE_NAME
KJOTTSZ = KJOTTSZ + KSATGRP*NJOTISZ

do J=1,KSATGRP

  ALLOCATE(YD_JOT%jost(j)%cost (JPXVAR,NPRTBINS))
  ALLOCATE(YD_JOT%jost(j)%count(JPXVAR,NPRTBINS))
  ALLOCATE(YD_JOT%jost(j)%countall(JPXVAR,NPRTBINS))
  ALLOCATE(YD_JOT%jost(j)%event1(JPXVAR,NODEV1))
  ALLOCATE(YD_JOT%jost(j)%obimpact(JPXVAR,NPRTBINS))

  ICDTYP = YD_SATGRP_TABLE(J)%codetype
  YD_JOT%jost(J)%codetype    = ICDTYP
  YD_JOT%jost(J)%cost(:,:)   = 0.0_JPRB
  YD_JOT%jost(J)%obserr(:)   = 0.0_JPRB
  YD_JOT%jost(J)%bgerr(:)    = 0.0_JPRB
  YD_JOT%jost(J)%obimpact(:,:) = 0.0_JPRB
  YD_JOT%jost(J)%count(:,:)    = 0
  YD_JOT%jost(J)%countall(:,:) = 0
  YD_JOT%jost(J)%status(:,:)   = 0
  YD_JOT%jost(J)%event1(:,:)   = 0
  YD_JOT%jost(J)%sname(1:32) = '                                '
  WRITE(YD_JOT%jost(J)%sname(12:16),'(I5)') YD_SATGRP_TABLE(J)%bufrid  

ENDDO

IF (LHOOK) CALL DR_HOOK('SURAD_JOT',1,ZHOOK_HANDLE)
END SUBROUTINE SURAD_JOT
