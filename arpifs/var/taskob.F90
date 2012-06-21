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
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LCANARI  ,LSCREEN
USE YOMLUN   , ONLY : NULERR
USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMMUL   , ONLY : MCSET
USE YOMOBSET , ONLY : MTYPOB
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
   &NGTHRB  ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     PFJO is needed for the multi-tasking (one per task)
!     ZFJO is needed for reproducibility (zeroed once per set)
REAL_B :: PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
REAL_B :: ZFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
CHARACTER*2, INTENT(IN) :: CDOBJOB
LOGICAL LLOBDI,LLOBTL,LLOBAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDTYPE, ICSET, ITYPOB, JARE, JOBT, JSTP, JVAR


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

!*       1.1  OBSERVATION TYPE

  ITYPOB = MOD(MTYPOB(ICSET),100)

!*       1.2  ZERO ZFJO

  DO JARE=1,NMXAREA
    DO JVAR=1,NMXVAR
      DO JSTP=1,NMXSOBT
        DO JOBT=1,NMXOTP
          ZFJO(1,JOBT,JSTP,JVAR,JARE)=_ZERO_
          ZFJO(2,JOBT,JSTP,JVAR,JARE)=MIN(_ZERO_,PFJO(2,JOBT,JSTP,JVAR,JARE))
        ENDDO
      ENDDO
    ENDDO
  ENDDO

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  IF (ITYPOB == NSYNOP .OR. ITYPOB == NDRIBU .OR.&
   &ITYPOB == NPAOB  .OR. ITYPOB == NSCATT     ) THEN
    IF(LLOBDI) CALL SURFACEO(ICSET,ZFJO)
    IF(LLOBTL) CALL SURFACTL(ICSET,ZFJO)
    IF(LLOBAD) CALL SURFACAD(ICSET,ZFJO)
  ELSEIF (ITYPOB == NAIREP .OR. ITYPOB == NSATOB .OR.&
   &ITYPOB == NTEMP  .OR. ITYPOB == NPILOT) THEN
    IF(LLOBDI) CALL UPPERAIR(ICSET,ZFJO)
    IF(LLOBTL) CALL UPPERATL(ICSET,ZFJO)
    IF(LLOBAD) CALL UPPERAAD(ICSET,ZFJO)
  ELSEIF (ITYPOB == NSATEM) THEN
    ICDTYPE = MOD(MTYPOB(ICSET)/100,1000)
    IF(ICDTYPE == NSSMI) THEN
      IF(LSCREEN) THEN
        CALL TOVCLR(ICSET,ZFJO)
      ELSE
        IF(LLOBDI) CALL SATEM  (ICSET,ZFJO)
        IF(LLOBTL) CALL SATEMTL(ICSET,ZFJO)
        IF(LLOBAD) CALL SATEMAD(ICSET,ZFJO)
      ENDIF
    ELSE
      IF (LCANARI .OR.ICDTYPE == NSTOVS .OR. ICDTYPE == NSTMCD ) THEN
        IF(LLOBDI) CALL SATEM  (ICSET,ZFJO)
        IF(LLOBTL) CALL SATEMTL(ICSET,ZFJO)
        IF(LLOBAD) CALL SATEMAD(ICSET,ZFJO)
      ELSEIF ( ICDTYPE == NGTHR1.OR.&
       &ICDTYPE == NGTHR2.OR. &
       &ICDTYPE == NGTHRB  ) THEN
        IF(LLOBDI) CALL TOVCLR  (ICSET,ZFJO)
        IF(LLOBTL) CALL TOVCLRTL(ICSET,ZFJO)
        IF(LLOBAD) CALL TOVCLRAD(ICSET,ZFJO)
      ENDIF
    ENDIF
  ENDIF

!*       1.4      SUM UP TOTAL (DIAGNOSTIC) JO OF THIS OBSERVATION SET
!                 (JO is not computed by the adjoint routines)


  DO JARE=1,NMXAREA
    DO JVAR=1,NMXVAR
      DO JSTP=1,NMXSOBT
        DO JOBT=1,NMXOTP
          IF(PFJO(2,JOBT,JSTP,JVAR,JARE) >= _ZERO_) THEN
            PFJO(1,JOBT,JSTP,JVAR,JARE)=&
             &PFJO(1,JOBT,JSTP,JVAR,JARE)&
             &+ZFJO(1,JOBT,JSTP,JVAR,JARE)
            PFJO(2,JOBT,JSTP,JVAR,JARE)=&
             &PFJO(2,JOBT,JSTP,JVAR,JARE)&
             &+ZFJO(2,JOBT,JSTP,JVAR,JARE)
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDDO

!*       1.5      NEXT AVAILABLE SET

  GOTO 100
ENDIF
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE TASKOB
