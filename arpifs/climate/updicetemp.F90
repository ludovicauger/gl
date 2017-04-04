SUBROUTINE UPDICETEMP(YDGEOMETRY,YDSURF,YDMCC,YDEPHY)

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
!     F. Vana  05-Mar-2015  Support for single precision

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOEPHY   , ONLY : TEPHY
USE YOMMCC   , ONLY : TMCC

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

TYPE(GEOMETRY),INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)   ,INTENT(INOUT) :: YDSURF
TYPE(TEPHY)   ,INTENT(INOUT) :: YDEPHY
TYPE(TMCC)    ,INTENT(INOUT) :: YDMCC
INTEGER(KIND=JPIM) :: JROF, JSTGLO, IEND, IST, IBL
REAL(KIND=JPRB) :: ZRCIMIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "surf_inq.h"

!     ------------------------------------------------------------------


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPDICETEMP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & YSURF=>YDEPHY%YSURF, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & TEMPICE=>YDMCC%TEMPICE, &
 & SD_VF=>YDSURF%SD_VF, SP_SB=>YDSURF%SP_SB, YSD_VF=>YDSURF%YSD_VF, &
 & YSP_SB=>YDSURF%YSP_SB)
!     ------------------------------------------------------------------

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------

CALL SURF_INQ(YSURF,PRCIMIN=ZRCIMIN)  

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------

DO JSTGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IST=1
  IBL=(JSTGLO-1)/NPROMA+1
  DO JROF =1,IEND
     IF((SD_VF(JROF,YSD_VF%YLSM%MP,IBL) <= 0.5_JPRB).AND.&
        &(TEMPICE(JSTGLO+JROF-1) > 0.0_JPRD).AND.&
        &(SD_VF(JROF,YSD_VF%YCI%MP,IBL) > ZRCIMIN)) THEN
        SP_SB(JROF,1,YSP_SB%YTL%MP,IBL)=REAL(TEMPICE(JSTGLO+JROF-1),JPRB)
     ENDIF
  ENDDO
ENDDO

WRITE(NULOUT,*) 'UPDICETEMP finished'
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPDICETEMP',1,ZHOOK_HANDLE)
END SUBROUTINE UPDICETEMP

