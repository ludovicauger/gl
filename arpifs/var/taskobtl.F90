SUBROUTINE TASKOBTL
!****-------------------------------------------------------------------
!**** *TASKOBTL* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBTL*
!**   ---------   OR *CALL TSKSTART(.,TASKOBTL)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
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
!     E. Gerard     :  99-05-05 If NSSMI call tovclrtl instead if satemtl
!****-------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY   ,NSETOT
USE YOMOML

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,JSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "hoptl.intfb.h"

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

!ss: Lines with "!ss:" have been commented out as 'suspecious' for OPENMP-runs (23r4+).
!ss: Please remove these comments, when their function under OPENMP is understood properly.

IF (LHOOK) CALL DR_HOOK('TASKOBTL',0,ZHOOK_HANDLE)
CALL GSTATS(1061,0)
!$ CALL OML_INIT_LOCK()

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,ILEN,IDLEN,IMXBDY)
!ss:ITYPOBPREV=-999
DO JSET=NSETOT,1,-1

  ICSET = JSET

!*       1.1  OBSERVATION TYPE

  ITYPOB = MOD(MTYPOB(ICSET),100)

!      switch on counter for first ob of this type
!ss:  IOBCOUNT=MIN(ITYPOB,10)+JPOBCOUNT_BASE-1
!ss:  IF(ITYPOB /= ITYPOBPREV .AND. MMXBDY(ICSET) /= 0) THEN
!ss:    CALL GSTATS(IOBCOUNT,0)
!ss:    ITYPOBPREV=ITYPOB
!ss:  ENDIF

  ILEN   = MLNSET(ICSET)
  IF(MOD(ILEN,2) == 0) THEN
    IDLEN  =ILEN+1
  ELSE
    IDLEN  =ILEN
  ENDIF
!            SECOND DIMENSION, COULD BE ZERO.
  IMXBDY = MAX(MMXBDY(ICSET),1)

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  CALL HOPTL(IDLEN,IMXBDY,ICSET)

!*       1.5      NEXT AVAILABLE SET

!      switch off counter for last ob of this type
!ss:  IF(ICSET > 1 ) THEN
!ss:    ITYPOBNEXT=MOD(MTYPOB(ICSET-1),100)
!ss:  ELSE
!ss:    ITYPOBNEXT=-999
!ss:  ENDIF
!ss:  IF(ITYPOB /= ITYPOBNEXT) THEN
!ss:    CALL GSTATS(IOBCOUNT,1)
!ss:  ENDIF

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1061,1)

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TASKOBTL',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOBTL
