SUBROUTINE UPDICETEMP

!**** *UPDCLIETEMP*

!     PURPOSE.
!     --------

!     Updates the ice temperature
!     (ECMWF version, distributed or shared memory)

!**   INTERFACE.
!     ----------

!     CALL updicetemp

!        Explicit arguments :
!        --------------------

!     METHOD.
!     -------

!     If the OASIS coupler is active, SST and sea ice data are taken
!     from OASIS, and not read from the climate files.

!     EXTERNALS.
!     ----------

!     AUTHORS.
!     --------

!         K. Mogensen (ECMWF) Jan 2012.  (from updclie)

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : YRGEM
USE YOMDIM   , ONLY : YRDIM
USE SURFACE_FIELDS_MIX, ONLY : YRSURF
USE YOMMCC   , ONLY : TEMPICE

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JSTGLO, IEND, IST, IBL
REAL(KIND=JPRB) :: ZRCIMIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "surf_inq.h"

!     ------------------------------------------------------------------


!     ------------------------------------------------------------------
ASSOCIATE(NGPTOT=>YRGEM%NGPTOT, &
 & NPROMA=>YRDIM%NPROMA, &
 & SD_VF=>YRSURF%SD_VF, SP_SB=>YRSURF%SP_SB, YSD_VF=>YRSURF%YSD_VF, &
 & YSP_SB=>YRSURF%YSP_SB)
IF (LHOOK) CALL DR_HOOK('UPDICETEMP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------

CALL SURF_INQ(PRCIMIN=ZRCIMIN)  

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------

DO JSTGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IST=1
  IBL=(JSTGLO-1)/NPROMA+1
  DO JROF =1,IEND
     IF((SD_VF(JROF,YSD_VF%YLSM%MP,IBL) <= 0.5_JPRB).AND. &
        &(TEMPICE(JSTGLO+JROF-1) > 0.0_JPRB).AND. &
        &(SD_VF(JROF,YSD_VF%YCI%MP,IBL) > ZRCIMIN)) THEN
        SP_SB(JROF,1,YSP_SB%YTL%MP,IBL)=TEMPICE(JSTGLO+JROF-1)
     ENDIF
  ENDDO
ENDDO

WRITE(NULOUT,*) 'UPDICETEMP finished'
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPDICETEMP',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE UPDICETEMP

