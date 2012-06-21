SUBROUTINE TASKOBAD(PFJO)
!****-------------------------------------------------------------------
!**** *TASKOBAD* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBAD(PFJO)*
!**   ---------   OR *CALL TSKSTART(.,TASKOB,CDOBJOB,ZFJO)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         PFJO: table to store the cost function for this task (output).
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS. 
!     ----------  SURFACAD - JO FOR SURFACE OBS - ADJOINT
!                 UPPERAAD - JO FOR UPPER AIR OBS - ADJOINT
!                 SATEMAD  - JO FOR SATEM - ADJOINT
!                 TOVCLRAD - JO FOR TOVS RADIANCES - ADJOINT

!     Author: Mats Hamrud 
!     Date  : 97-02-21   (from TASKOB adjoint option)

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
INTEGER_M :: ICDTYPE, ICSET, ITYPOB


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
    CALL SURFACAD(ICSET,ZFJO)
  ELSEIF (ITYPOB == NAIREP .OR. ITYPOB == NSATOB .OR.&
   &ITYPOB == NTEMP  .OR. ITYPOB == NPILOT) THEN
    CALL UPPERAAD(ICSET,ZFJO)
  ELSEIF (ITYPOB == NSATEM) THEN
    ICDTYPE = MOD(MTYPOB(ICSET)/100,1000)
    IF (ICDTYPE == NSSMI .OR.ICDTYPE == NSTOVS .OR. ICDTYPE == NSTMCD ) THEN
      CALL SATEMAD(ICSET,ZFJO)
    ELSEIF (ICDTYPE == NGTHR1.OR.&
     &ICDTYPE == NGTHR2.OR. ICDTYPE == NGTHRB) THEN
      CALL TOVCLRAD(ICSET,ZFJO)
    ENDIF
  ENDIF

!*       1.4      SUM UP TOTAL (DIAGNOSTIC) JO OF THIS OBSERVATION SET
!                 (JO is not computed by the adjoint routines)


!*       1.5      NEXT AVAILABLE SET

ENDDO
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE TASKOBAD
