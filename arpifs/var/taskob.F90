SUBROUTINE TASKOB(CDOBJOB)
!****-------------------------------------------------------------------
!**** *TASKOB* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOB(CDOBJOB)*
!**   ---------   OR *CALL TSKSTART(.,TASKOB,CDOBJOB)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         CDOBJOB: switch to select direct/TL/AD Jo computations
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
!     Erik Andersson:  96-01-08 Prepare for RTOVS
!     Erik Andersson:  99-04-01 Merging obs-operators into one routine
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LCANARI  ,LSCREEN
USE YOMLUN   , ONLY : NULERR
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY
USE YOMMP    , ONLY : MYPROC
USE YOMOBSET , ONLY : NSETOT
USE YOMGSTATS, ONLY : JPOBCOUNT_BASE

IMPLICIT NONE

CHARACTER*2, INTENT(IN) :: CDOBJOB
LOGICAL LLOBDI,LLOBTL,LLOBAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,JSET,IOBCOUNT, &
           & ITYPOBPREV,ITYPOBNEXT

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

!ss: Lines with "!ss:" have been commented out as 'suspecious' for OPENMP-runs (23r4+).
!ss: Please remove these comments, when their function under OPENMP is understood properly.

!$OMP PARALLEL PRIVATE(JSET,ICSET,ITYPOB,ILEN,IDLEN,IMXBDY)
!$OMP DO SCHEDULE(RUNTIME)
!ss:ITYPOBPREV=-999
DO JSET=NSETOT,1,-1
!$  write(*,*)'TASKOB: MYPROC, TID, JSET=',MYPROC,OMP_GET_THREAD_NUM()+1,JSET
  ICSET = JSET

!*       1.1  OBSERVATION TYPE, AND FIRST DIMENSION (SHOULD BE ODD)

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

  IF(LSCREEN) CALL HRETR(IDLEN,IMXBDY,ICSET)
  IF(MMXBDY(ICSET) /= 0) THEN
    IF(LLOBDI) CALL HOP  (IDLEN,IMXBDY,ICSET)
    IF(LLOBTL) CALL HOPTL(IDLEN,IMXBDY,ICSET)
    IF(LLOBAD) CALL HOPAD(IDLEN,IMXBDY,ICSET)

!      switch off counter for last ob of this type
!ss:    IF(ICSET > 1 ) THEN
!ss:      ITYPOBNEXT=MOD(MTYPOB(ICSET-1),100)
!ss:    ELSE
!ss:      ITYPOBNEXT=-999
!ss:    ENDIF
!ss:    IF(ITYPOB /= ITYPOBNEXT) THEN
!ss:      CALL GSTATS(IOBCOUNT,1)
!ss:    ENDIF
  ENDIF
ENDDO
!$OMP END DO
!$OMP END PARALLEL

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE TASKOB
