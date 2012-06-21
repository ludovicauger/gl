SUBROUTINE TASKOB(CDOBJOB,PFJO)
!****-------------------------------------------------------------------
!**** *TASKOB* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOB(CDOBJOB,PFJO)*
!**   ---------   OR *CALL TSKSTART(.,TASKOB,CDOBJOB,ZFJO)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         CDOBJOB: switch to select direct/TL/AD Jo computations
!**         PFJO: table to store the cost function for this task (output).
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS.  SURFACEO - JO FOR SURFACE OBS
!     ----------  SURFACAD - JO FOR SURFACE OBS - ADJOINT
!                 UPPERAIR - JO FOR UPPER AIR OBS
!                 UPPERAAD - JO FOR UPPER AIR OBS - ADJOINT
!                 SATEM    - JO FOR SATEM
!                 SATEMAD  - JO FOR SATEM - ADJOINT
!                 TOVCLR   - JO FOR TOVS CLOUD CLEARED RADIANCES
!                 TOVCLRAD - JO FOR TOVS RADIANCES - ADJOINT
!                 HRETR    - RETRIEVAL, IF SCREENING
!                 HOP      - OBSERVATION OPERATOR, ALL TYPES

!     Author: Jean Pailleux
!     Date  : 90-02-05

!     MODIFICATIONS
!     -------------
!     Erik Andersson:  92-07-01 MAKE TOVS SETS LOOK LIKE ANY OTHER SETS
!     Erik Andersson:  94-03-28 Make Jo accumulation reproducible
!     Mike Fisher   :  95-01-04 Calls to SURFACAD, UPPERAAD, etc.
!     F. Bouttier   :  95-12-28 Introduce CDOBJOB control to manage TL/AD
!     Mike Fisher   :  96-05-10 Leave FJO untouched if config is 'AD'
!     Erik Andersson:  96-01-08 Prepare for RTOVS
!     Erik Andersson:  99-04-01 Merging obs-operators into one routine
!     E. Gerard     :  99-05-05 If NSSMI call tovclr instead if satem
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LCANARI  ,LSCREEN
USE YOMLUN   , ONLY : NULERR
USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMMUL   , ONLY : MCSET
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
           &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
           &NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT
USE YOMMP    , ONLY : MYPROC

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT

REAL_B :: PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
CHARACTER*2, INTENT(IN) :: CDOBJOB
LOGICAL LLOBDI,LLOBTL,LLOBAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY

!        0.        Initialize job configuration
!                  ----------------------------

LLOBDI = .FALSE.
LLOBTL = .FALSE.
LLOBAD = .FALSE.
IF ((CDOBJOB == 'DI').OR.(CDOBJOB == 'DA')) LLOBDI = .TRUE.
IF  (CDOBJOB == 'TA')                       LLOBTL = .TRUE.
IF ((CDOBJOB == 'DA').OR.(CDOBJOB == 'TA')) LLOBAD = .TRUE.
IF(.NOT.(LLOBDI.OR.LLOBTL.OR.LLOBAD)) THEN
  WRITE(NULERR,*) 'ERROR TASKOB : UNKNOWN JO CONF. ',CDOBJOB
  CALL ABOR1('ERROR TASKOB : UNKNOWN JO CONFIGURATION')
ENDIF

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST
100 CONTINUE
ICSET = INCINT(MCSET,-1)

IF (ICSET > 0) THEN

!*       1.1  OBSERVATION TYPE, AND FIRST DIMENSION (SHOULD BE ODD)

  ITYPOB = MOD(MTYPOB(ICSET),100)
  ILEN   = MLNSET(ICSET)
  IF(MOD(ILEN,2) == 0) THEN
    IDLEN  =ILEN+1
  ELSE
    IDLEN  =ILEN
  ENDIF
!            SECOND DIMENSION, COULD BE ZERO.
  IMXBDY = MAX(MMXBDY(ICSET),1)

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  IF(LSCREEN) CALL HRETR(IDLEN,IMXBDY,ICSET)
  IF(MMXBDY(ICSET) == 0) GOTO 100
  IF(LLOBDI) CALL HOP  (IDLEN,IMXBDY,ICSET,PFJO)
  IF(LLOBTL) CALL HOPTL(IDLEN,IMXBDY,ICSET,PFJO)
  IF(LLOBAD) CALL HOPAD(IDLEN,IMXBDY,ICSET)

!*       1.5      NEXT AVAILABLE SET

  GOTO 100
ENDIF

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE TASKOB
