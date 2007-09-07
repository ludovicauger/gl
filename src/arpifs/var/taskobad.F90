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
!     Paul Burton   :  10-Sep-2004 Reproducible sat. bias parameters  
!     Sean Healy    :  14-03-2005 Changes for 2d operators
!****-------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB,    JPIB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY   ,NSETOT
USE YOMOML
USE YOMVARBC , ONLY : YVARBC, NOBGROUP
USE YOMVAR   , ONLY : LVARBC, LREPRO4DVAR
USE YOMECTAB , ONLY : NOBSPROFS
USE MPL_MODULE


IMPLICIT NONE

INTEGER(KIND=JPIM) :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,JSET,JBGRP,IHORIZ  !sbh
INTEGER(KIND=JPIM) :: I
INTEGER(KIND=JPIB) :: ITEMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZMAX

#include "hopad.intfb.h"

IF (LHOOK) CALL DR_HOOK('TASKOBAD',0,ZHOOK_HANDLE)

!        0.        Initialize job configuration
!                  ----------------------------
! Allocate space to the component parts of the satellite bias
! parameters (YVARBC%PARCOM) which will be summed in a 
! reproducible manner after the JSET loop

IF (LVARBC) THEN
  DO JBGRP=1,NOBGROUP
    IF ((YVARBC(JBGRP)%NPARAM > 0) .AND. (NSETOT > 0)) THEN
      IF(.NOT.LREPRO4DVAR)THEN
        ALLOCATE(YVARBC(JBGRP)%APARCOM(YVARBC(JBGRP)%NPARAM,NSETOT))
        YVARBC(JBGRP)%APARCOM(:,:)=0.0_JPRB
      ELSE
        ALLOCATE(YVARBC(JBGRP)%IPARCOM(YVARBC(JBGRP)%NPARAM,NSETOT))
        YVARBC(JBGRP)%IPARCOM(:,:)=0
      ENDIF
    ENDIF
  ENDDO
ENDIF

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

!ss: Lines with "!ss:" have been commented out as 'suspecious' for OPENMP-runs (23r4+).
!ss: Please remove these comments, when their function under OPENMP is understood properly.


CALL GSTATS(1062,0)
!$ CALL OML_INIT_LOCK()

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,IHORIZ)
!ss:ITYPOBPREV=-999
DO JSET=NSETOT,1,-1

  ICSET = JSET

!*       1.1  OBSERVATION TYPE

  ITYPOB = MOD(MTYPOB(ICSET),100)

!      switch on counter for first ob of this type
!ss:  IOBCOUNT=MIN(ITYPOB,10)+JPOBCOUNT_BASE-1
!ss:  IF(ITYPOB /= ITYPOBPREV) THEN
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

! How many vertical profiles are required per observation

  IHORIZ = NOBSPROFS(ITYPOB) 

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  CALL HOPAD(IDLEN,IMXBDY,ICSET,IHORIZ)

!      switch off counter for last ob of this type
!ss:  IF(ICSET > 1 ) THEN
!ss:    ITYPOBNEXT=MOD(MTYPOB(ICSET-1),100)
!ss:  ELSE
!ss:    ITYPOBNEXT=-999
!ss:  ENDIF
!ss:  IF(ITYPOB /= ITYPOBNEXT) THEN
!ss:    CALL GSTATS(IOBCOUNT,1)
!ss:  ENDIF

!*       1.5      NEXT AVAILABLE SET

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1062,1)

IF (LVARBC) THEN
  
  ! Sum the components of the bias parameters
  DO JBGRP=1,NOBGROUP
    IF (YVARBC(JBGRP)%NPARAM > 0) THEN
      IF(.NOT.LREPRO4DVAR)THEN
        DO JSET=1,NSETOT
          YVARBC(JBGRP)%APARAMS(1:YVARBC(JBGRP)%NPARAM)= &
           & YVARBC(JBGRP)%APARAMS(1:YVARBC(JBGRP)%NPARAM) &
           & +YVARBC(JBGRP)%APARCOM(1:YVARBC(JBGRP)%NPARAM,JSET)
        ENDDO
      ELSE
!
! For bit reproducible sum we do sum's in 64-bit integers - to guard
! against integer overflow we check in reals first. The reals have
! been scaled by 10**6 before summing.
!
        ZMAX=2*(1024_JPIB**6-1)
        DO I=1,YVARBC(JBGRP)%NPARAM
          ITEMP=0
          DO JSET=1,NSETOT
            IF(REAL(ITEMP)+REAL(YVARBC(JBGRP)%IPARCOM(I,JSET))  &
                                & > ZMAX .OR. &
             & REAL(ITEMP)+REAL(YVARBC(JBGRP)%IPARCOM(I,JSET))  &
                                & < -ZMAX ) THEN
              CALL ABOR1('TASKOBAD:SUM MAY EXCEED 64bit INTEGER LIMIT')
            ENDIF
            ITEMP=ITEMP+YVARBC(JBGRP)%IPARCOM(I,JSET)
          ENDDO
          CALL MPL_ALLREDUCE(ITEMP,'sum',ldreprod=.false.,CDSTRING='TASKOBAD:')
          YVARBC(JBGRP)%APARAMS(I)= &
             & YVARBC(JBGRP)%APARAMS(I) + 0.000001_JPRB*ITEMP
        ENDDO
      ENDIF
    ENDIF
  ENDDO

  DO JBGRP=1,NOBGROUP
    IF(.NOT. LREPRO4DVAR)THEN
      IF ((YVARBC(JBGRP)%NPARAM > 0) .AND. (NSETOT > 0)) THEN
        DEALLOCATE(YVARBC(JBGRP)%APARCOM)
      ENDIF
    ELSE
      IF ((YVARBC(JBGRP)%NPARAM > 0) .AND. (NSETOT > 0)) THEN
        DEALLOCATE(YVARBC(JBGRP)%IPARCOM)
      ENDIF
    ENDIF
  ENDDO
ENDIF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOBAD',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOBAD
