SUBROUTINE TASKOBTL(PFJO)
!****-------------------------------------------------------------------
!**** *TASKOBTL* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBTL(PFJO)*
!**   ---------   OR *CALL TSKSTART(.,TASKOBTL,ZFJO)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         PFJO: table to store the cost function for this task (output).
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS. 
!     ----------  SURFACTL - JO FOR SURFACE OBS - T.L.
!                 UPPERATL - JO FOR UPPER AIR OBS - T.L.
!                 SATEMTL  - JO FOR SATEM - T.L
!                 TOVCLRTL - JO FOR TOVS RADIANCES - T.L.

!     Author: Mats Hamrud 
!     Date  : 97-02-21   (from TASKOB, tangent linear option)

!     MODIFICATIONS
!     -------------
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMMUL   , ONLY : MCSET
USE YOMOBSET , ONLY : MTYPOB
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
            &NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,NGTHR1   ,&
            &NGTHRB


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     PFJO is needed for the multi-tasking (one per task)
!     ZFJO is needed for reproducibility (zeroed once per set)
REAL_B :: PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
REAL_B :: ZFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDTYPE, ICSET, ITYPOB, JARE, JOBT, JSTP, JVAR


!        0.        Initialize job configuration
!                  ----------------------------


!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST
DO
  ICSET = INCINT(MCSET,-1)

  IF (ICSET <= 0) EXIT

!*       1.1  OBSERVATION TYPE

  ITYPOB = MOD(MTYPOB(ICSET),100)

!*       1.2  ZERO ZFJO

  ZFJO(1,:,:,:,:) = _ZERO_
  ZFJO(2,:,:,:,:) = MIN(_ZERO_,PFJO(2,:,:,:,:))

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  IF (ITYPOB == NSYNOP .OR. ITYPOB == NDRIBU .OR.&
   &ITYPOB == NPAOB  .OR. ITYPOB == NSCATT     ) THEN
    CALL SURFACTL(ICSET,ZFJO)
  ELSEIF (ITYPOB == NAIREP .OR. ITYPOB == NSATOB .OR.&
   &ITYPOB == NTEMP  .OR. ITYPOB == NPILOT) THEN
    CALL UPPERATL(ICSET,ZFJO)
  ELSEIF (ITYPOB == NSATEM) THEN
    ICDTYPE = MOD(MTYPOB(ICSET)/100,1000)
    IF (ICDTYPE == NSSMI .OR.ICDTYPE == NSTOVS .OR. ICDTYPE == NSTMCD ) THEN
      CALL SATEMTL(ICSET,ZFJO)
    ELSEIF (ICDTYPE == NGTHR1.OR.&
     &ICDTYPE == NGTHR2.OR. ICDTYPE == NGTHRB) THEN
      CALL TOVCLRTL(ICSET,ZFJO)
    ENDIF
  ENDIF

!*       1.4      SUM UP TOTAL (DIAGNOSTIC) JO OF THIS OBSERVATION SET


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

ENDDO
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE TASKOBTL
