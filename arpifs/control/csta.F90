SUBROUTINE CSTA(YDGEOMETRY,YDGFL,YDGFL5,YDSURF)

!**** *CSTA*  - START OF THE MODEL

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CSTA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    SUINIF - initialize model fields
!     ----------    NOR    - change orography

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad  : June 2006   Possibility to read purely gp ARPEGE files
!      M.Drusch      17-Jan-2007 introduce nconf 302
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : NCONF   ,LARPEGEF_RDGP_INIT
USE YOMSP    , ONLY : SPA3
USE YOMLUN   , ONLY : NULOUT

!      -----------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "suinif.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CSTA',0,ZHOOK_HANDLE)

!      -----------------------------------------------------------

IF (NCONF/100==0.OR.NCONF/100==2.OR.NCONF==302) THEN
  CALL SUINIF(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,0,SPA3,LDRDGRIDSP=LARPEGEF_RDGP_INIT)
  IF (NPRINTLEV >=2) THEN
    WRITE(NULOUT,*) ' CSTA: SUINIF(0) called '
    CALL FLUSH(NULOUT)
  ENDIF
ENDIF

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CSTA',1,ZHOOK_HANDLE)
END SUBROUTINE CSTA
