SUBROUTINE SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDRIP,YDVARBC,YDTCV5,YDTCV_BGC)

!     ------------------------------------------------------------------

!     Purpose.
!     --------
!       Split setup that do not belong to observation object from SUOBS.

!     Author.
!     -------
!      Y. Tremolet
!      Original : 2014-10-13

!     Modifications.
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden       Aug 2016 Changed intent of YDMTRAJ to in

!     --------------

!     ------------------------------------------------------------------

USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMCOSJO , ONLY : LOBSCOR, LOBSCORDIAG
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV
USE TOVSCV_BGC_MOD ,ONLY : TOVSCV_BGC

USE YOMDB
IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(IN)    :: YDMTRAJ
TYPE(TRIP)       ,INTENT(INOUT) :: YDRIP
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV),OPTIONAL,INTENT(INOUT)     :: YDTCV5
TYPE(TOVSCV_BGC),OPTIONAL,INTENT(INOUT) :: YDTCV_BGC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "setup_tovscv.intfb.h"
#include "suobscor.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOBSB',0,ZHOOK_HANDLE)

!*       2.6.1 TOVS CONTROL VARIABLE

CALL SETUP_TOVSCV(YDTCV5,YDTCV_BGC)

!*       2.8      Set-up for observation error correlation

IF (LOBSCOR .OR. LOBSCORDIAG) CALL SUOBSCOR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDRIP)

IF (LHOOK) CALL DR_HOOK('SUOBSB',1,ZHOOK_HANDLE)
END SUBROUTINE SUOBSB
