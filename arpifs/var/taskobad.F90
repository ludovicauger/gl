SUBROUTINE TASKOBAD
!****-------------------------------------------------------------------
!**** *TASKOBAD* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBAD*
!**   ---------   OR *CALL TSKSTART(.,TASKOB)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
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
!     E. Gerard     :  99-05-05 If NSSMI call tovclrad instead if satemad
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY   ,NSETOT
USE YOMGSTATS, ONLY : JPOBCOUNT_BASE

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,JSET,IOBCOUNT, &
           & ITYPOBPREV,ITYPOBNEXT

!        0.        Initialize job configuration
!                  ----------------------------

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

ITYPOBPREV=-999
DO JSET=NSETOT,1,-1

  ICSET = JSET

!*       1.1  OBSERVATION TYPE

  ITYPOB = MOD(MTYPOB(ICSET),100)

!      switch on counter for first ob of this type
  IOBCOUNT=MIN(ITYPOB,10)+JPOBCOUNT_BASE-1
  IF(ITYPOB /= ITYPOBPREV) THEN
    CALL GSTATS(IOBCOUNT,0)
    ITYPOBPREV=ITYPOB
  ENDIF

  ILEN   = MLNSET(ICSET)
  IF(MOD(ILEN,2) == 0) THEN
    IDLEN  =ILEN+1
  ELSE
    IDLEN  =ILEN
  ENDIF
!            SECOND DIMENSION, COULD BE ZERO.
  IMXBDY = MAX(MMXBDY(ICSET),1)

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  CALL HOPAD(IDLEN,IMXBDY,ICSET)

!      switch off counter for last ob of this type
  IF(ICSET > 1 ) THEN
    ITYPOBNEXT=MOD(MTYPOB(ICSET-1),100)
  ELSE
    ITYPOBNEXT=-999
  ENDIF
  IF(ITYPOB /= ITYPOBNEXT) THEN
    CALL GSTATS(IOBCOUNT,1)
  ENDIF

!*       1.5      NEXT AVAILABLE SET

ENDDO
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE TASKOBAD
