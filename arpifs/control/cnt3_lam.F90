SUBROUTINE CNT3_LAM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDEPHLI,YDML_GCONF,YDELBC0B,YDDYN,YDVARBC)

!**** *CNT3_LAM*  - Shutdown io_serv & deallocate all data

!**   Interface.
!     ----------
!        *CALL* *CNT3_LAM (YDGEOMETRY, YDFIELDS, YDMTRAJ, YDVARBC)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 15-04-2016

!     Modifications. 
!     --------------
!      K. Yessad (Dec 2016): Prune obsolete options.
!      -----------------------------------------------------------

USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOEPHLI                , ONLY : TEPHLI
USE ELBC0B_MOD             , ONLY : TELBC0B
USE YOMDYN                 , ONLY : TDYN
USE FIELDS_MOD             , ONLY : FIELDS
USE MTRAJ_MOD              , ONLY : MTRAJ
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
TYPE(TEPHLI)                 ,INTENT(INOUT) :: YDEPHLI
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT) :: YDML_GCONF
TYPE(TELBC0B)                ,INTENT(INOUT) :: YDELBC0B
TYPE(TDYN)                   ,INTENT(INOUT) :: YDDYN
TYPE (CLASS_VARBC), OPTIONAL, INTENT(INOUT) :: YDVARBC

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
  CALL SUIAUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDEPHLI,YDML_GCONF,YDELBC0B,YDDYN,YDFIELDS%YRSPEC)
ENDIF
  
! * LAM initial state:
IF (NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 801.OR.&
   & NCONF == 302.OR.NCONF == 501.OR.NCONF == 401.OR.((&
   & NCONF/100==1).AND.(YDML_GCONF%YRRIP%NSTOP>0)).OR.&
   & NCONF == 601) THEN  
  IF(LTEST.AND.NCONF == 801) CALL SWAP73(YDGEOMETRY,YDML_GCONF%YRDIMF,YDFIELDS%YRSPEC)
  CALL ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  IF(LTEST.AND.NCONF == 801) CALL SWAP73(YDGEOMETRY,YDML_GCONF%YRDIMF,YDFIELDS%YRSPEC)
ENDIF

IF (LEQLIMSAT) CALL SUEQLIMSAT(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSPEC)
  
!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNT3_LAM',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3_LAM

