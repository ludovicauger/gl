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
!     S. Saarinen   :  26-Sep-2007 Obs. group based Dr.Hook'ing in KSET-loop
!****-------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB,    JPIB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY   ,NSETOT
USE YOMOML
USE YOMVARBC , ONLY : YVARBC, NOBGROUP
USE YOMVAR   , ONLY : LVARBC, LREPRO4DVAR
USE YOMECTAB , ONLY : NOBSPROFS
USE MPL_MODULE,ONLY : MPL_ALLREDUCE
USE YOMTVRAD , ONLY : SATGRP_TABLE  ,NSATGRP  , CHSENSOR, MXSENSOR, &
                    & SATOBGRP_TABLE,NSATOBGRP, CHMETHOD, MXMETHOD

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,JSET,JBGRP,IHORIZ
INTEGER(KIND=JPIM) :: IGRP,ISENSOR,IMETHOD,ICODETYPE,ISATID
INTEGER(KIND=JPIM) :: I
INTEGER(KIND=JPIB) :: ITEMP
REAL(KIND=JPRB) :: ZMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_KSET_LOOP
REAL(KIND=JPRB) :: ZHOOK_JSET
CHARACTER(LEN=40) :: CLOBSGRP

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

CALL GSTATS(1062,0)
!$ CALL OML_INIT_LOCK()

1000 FORMAT(A,A,":",I5.5,".",I2.2,".",I3.3,".",I2.2)

!$OMP PARALLEL &
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,IHORIZ, &
!$OMP&        ZHOOK_KSET_LOOP,ZHOOK_JSET,CLOBSGRP,IGRP,ISENSOR,IMETHOD,ICODETYPE,ISATID)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JSET=NSETOT,1,-1
  IF (LHOOK) CALL DR_HOOK('TASKOBAD>KSET_LOOP',0,ZHOOK_KSET_LOOP)
  ICSET = JSET

!*       1.1  OBSERVATION TYPE

  ITYPOB = MOD(MTYPOB(ICSET),100)
  IF (ITYPOB == 7) THEN ! ATOVS
    IGRP = MTYPOB(ICSET)/100
    ISENSOR = SATGRP_TABLE(IGRP)%SENSOR
    ICODETYPE = SATGRP_TABLE(IGRP)%CODETYPE
    ISATID = SATGRP_TABLE(IGRP)%BUFRID
    IF (ISENSOR >= 0 .AND. ISENSOR <= MXSENSOR) THEN
      WRITE(CLOBSGRP,1000) &
           & 'TASKOBAD>OBSGRP=',TRIM(CHSENSOR(ISENSOR)),ISATID,ISENSOR,ICODETYPE,ITYPOB
    ELSE
      WRITE(CLOBSGRP,1000) &
           & 'TASKOBAD>OBSGRP=','<UNDEF>',ISATID,ISENSOR,ICODETYPE,ITYPOB
    ENDIF
  ELSE IF (ITYPOB == 3) THEN ! SATOB
    IGRP = MTYPOB(ICSET)/100
    IMETHOD = SATOBGRP_TABLE(IGRP)%METHOD
    ICODETYPE = SATOBGRP_TABLE(IGRP)%CODETYPE
    ISATID = SATOBGRP_TABLE(IGRP)%BUFRID
    IF (IMETHOD >= 0 .AND. IMETHOD <= MXMETHOD) THEN
      WRITE(CLOBSGRP,1000) &
           & 'TASKOBAD>OBSGRP=',TRIM(CHMETHOD(IMETHOD)),ISATID,IMETHOD,ICODETYPE,ITYPOB
    ELSE
      WRITE(CLOBSGRP,1000) &
           & 'TASKOBAD>OBSGRP=','<UNDEF>',ISATID,IMETHOD,ICODETYPE,ITYPOB
    ENDIF
  ELSE ! ANY OTHER OBS.TYPE
    WRITE(CLOBSGRP,'(A,I2.2)') 'TASKOBAD>OBSGRP=',ITYPOB
  ENDIF
  IF (LHOOK) CALL DR_HOOK(CLOBSGRP,0,ZHOOK_JSET)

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

!*       1.5      NEXT AVAILABLE SET

  IF (LHOOK) CALL DR_HOOK(CLOBSGRP,1,ZHOOK_JSET)
  IF (LHOOK) CALL DR_HOOK('TASKOBAD>KSET_LOOP',1,ZHOOK_KSET_LOOP)
ENDDO
!$OMP END DO
!$OMP END PARALLEL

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
