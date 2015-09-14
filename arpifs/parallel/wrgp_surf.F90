SUBROUTINE WRGP_SURF(YDGEOMETRY,PBUF,PGPG,KYPROC,KCOUNTW)

!**** *WRGP_SURF*  - 

!     Purpose.
!     --------
!        To send data -  or gather all data if writting proc

!**   Interface.
!     ----------
!        *CALL* *WRGP_SURF*

!        Explicit arguments :
!        --------------------

!            PBUF    : gridpoint field on one PROC
!            PGPG    : gridpoint field, size NGPTOTG
!                    if writting proc : contain complete field
!                    if not : full of zero.... 
!            KYPROC  :my proc number (usefull for the externalised
!                     surface to know if I am a writting proc!)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!         S.Malardel *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 22-04-04 from WRGP2FA
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : MYPROC, L_GATHERV_WRGP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUF(YDGEOMETRY%YRGEM%NGPTOT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPG(YDGEOMETRY%YRGEM%NGPTOTG) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KYPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNTW 

!     ------------------------------------------------------------------

LOGICAL :: LL_GATHERV
REAL(KIND=JPRB) :: ZBUF(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "diwrgrid_surf_ext.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRGP_SURF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG)

LL_GATHERV = L_GATHERV_WRGP

!     ------------------------------------------------------------------

!     1.    PROC NUMBER TO SEND TO THE SURFACE

KYPROC=MYPROC

!     2.    SEND FIELD!           -----------

IF (MYPROC /= 1) THEN
  ZBUF(1:NGPTOT) = PBUF(1:NGPTOT)
  CALL DIWRGRID_SURF_EXT(YDGEOMETRY,1,KCOUNTW,0,NGPTOT,ZBUF(1),LD_GATHERV=LL_GATHERV)
ENDIF

!     3.    RECIEVE FIELD

IF (MYPROC == 1) THEN
  PGPG(1:NGPTOT)=PBUF(1:NGPTOT)
  CALL DIWRGRID_SURF_EXT(YDGEOMETRY,1,KCOUNTW,1,NGPTOTG,PGPG(1),LD_GATHERV=LL_GATHERV)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRGP_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE WRGP_SURF
