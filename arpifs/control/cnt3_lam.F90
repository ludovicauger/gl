SUBROUTINE CNT3_LAM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,KINITMONTH)

!**** *CNT3_LAM*  - Shutdown io_serv & deallocate all data

!**   Interface.
!     ----------
!        *CALL* *CNT3_LAM (YDGEOMETRY, YDFIELDS, YDMTRAJ, YDMODEL, YDVARBC)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 15-04-2016

!     Modifications. 
!     --------------
!      K. Yessad (Dec 2016): Prune obsolete options.
!      -----------------------------------------------------------

USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE FIELDS_MOD             , ONLY : FIELDS
USE MTRAJ_MOD              , ONLY : MTRAJ
USE TYPE_MODEL             , ONLY : MODEL
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMCT0                 , ONLY : NCONF
USE YEMCT0                 , ONLY : LEQLIMSAT
USE YOMIAU                 , ONLY : LIAU
USE YOMVAR                 , ONLY : LTEST
USE VARBC_CLASS            , ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE (GEOMETRY)              ,INTENT(INOUT) :: YDGEOMETRY
TYPE (FIELDS)                ,INTENT(INOUT) :: YDFIELDS
TYPE (MTRAJ)                 ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)                  ,INTENT(INOUT) :: YDMODEL
TYPE (CLASS_VARBC), OPTIONAL, INTENT(INOUT) :: YDVARBC
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: KINITMONTH

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "elsac.intfb.h"
#include "sueqlimsat.intfb.h"
#include "suiauinif.intfb.h"
#include "swap73.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNT3_LAM',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

!*     3.2   LAM geometry
  
! * LAM IAU initialization  
IF (LIAU) THEN
  CALL SUIAUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_PHY_SLIN%YREPHLI,YDMODEL%YRML_GCONF, &
 &               YDMODEL%YRML_LBC,YDMODEL%YRML_DYN%YRDYN,YDFIELDS%YRSPEC)
ENDIF
  
! * LAM initial state:
IF (NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 801.OR.&
   & NCONF == 302.OR.NCONF == 501.OR.NCONF == 401.OR.((&
   & NCONF/100==1).AND.(YDMODEL%YRML_GCONF%YRRIP%NSTOP>0)).OR.&
   & NCONF == 601) THEN  
  IF(LTEST.AND.NCONF == 801) CALL SWAP73(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF,YDFIELDS%YRSPEC)
  CALL ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,KINITMONTH)
  IF(LTEST.AND.NCONF == 801) CALL SWAP73(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF,YDFIELDS%YRSPEC)
ENDIF

IF (LEQLIMSAT) CALL SUEQLIMSAT(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
  
!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNT3_LAM',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3_LAM

