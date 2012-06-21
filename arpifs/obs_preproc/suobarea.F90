SUBROUTINE SUOBAREA(KTSLOTNO,KOBTOT)

!**** *SUOBAREA* - Set up AREA in CMA-file

!     Purpose.
!     -------
!           Assign each observation to an 'AREA' and store the value
!     in CMA. The sub-division into areas is done in different ways
!     for different observation types. For most types, AREA can be one of
!     three latitude bands. For satellite observations AREA may depend
!     on land/sea mask and sea-ice boundary. Sea-ice is determined from
!     Ts (surface temperature) of the background-field.

!**   Interface.
!**   ---------
!**   *CALL* * SUOBAREA *
!**         The common YOMOBA is an implicit INPUT and OUTPUT of SUOBAREA.

!     Author: Erik Andersson
!     Date  : 92-03-04

!     Modifications
!     -------------
!     EA920622 - Introduce SATEM and SSM/I
!     Heikki Jarvinen  15/Sep/95  New CMA- file format
!     E.Andersson 960201 : Incorporating Scat in SURFACEO
!     E.Andersson 960304 : Merging TOVS DZ and PWC with RAD-reports
!     E.Andersson 960806 : TOVS AREA has to be reset on each processor
!     E.Andersson 961017 : TOVS data usage managed through blacklist
!     E.Andersson 970108 : Prepare for RTOVS
!     E.Andersson 970214 : Additional SATOB sat id numbers
!     Rose Munro  971126 : Modify to accomodate multiple satellite
!                          series, id's and later subtypes
!     JN.Thepaut  971113 : Setup for CANARI
!     R.Randriamampianina: 970417 : 3DVAR ALADIN
!     E.Andersson 001013 : Area concept redundant, except for SATEM data
!     E.Holm      000508 : Add retrieved ozone layers NSTRO3
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC   ,NINSTBP  ,NINSTOC  ,&
 & NRETTBP  ,NRETTOC  ,NARETBP    
USE YOMTVRAD , ONLY : NSATGRP  ,SATGRP_TABLE   ,NSATOBGRP  ,SATOBGRP_TABLE
USE YOMDB
USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULERR   ,NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KTSLOTNO ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBTOT 
INTEGER(KIND=JPIM) :: ICDTYP,IOBSCHAR,ISATID,ISENSOR,II4,IIC,IOBSCHAR_OUT
INTEGER(KIND=JPIM) :: IRET,IRET_SAT,IRET_SATOB,INFO(1),IOBTOT,JGRP,JOBS,IAREA1,IMETHOD
INTEGER(KIND=JPIM), ALLOCATABLE :: IAREA(:)

REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"

#include "openmp_obs.h"
!     -------------------------------------------------------------
!*       1. INITIALIZE
!*          ----------

IF (LHOOK) CALL DR_HOOK('SUOBAREA',0,ZHOOK_HANDLE)
IF (KTSLOTNO >= 1) THEN
  IOBTOT = KOBTOT
ELSE
  IOBTOT = NOBTOT
ENDIF

!     -------------------------------------------------------------
!*       2. GET NON-SATELLITE DATA
!*          ----------------------
IRET = 0
CALL GETDB('SUOBAREA', 0, IRET, INFO, 0,ZINFO,0, &
 & -1, KTSLOTNO, -1, -1, -1, -1)  
WRITE(NULOUT,*) ' SUOBAREA: ',IRET

!*          2.1   Set AREA=1

IAREA1=1
DO JOBS = 1,IRET
  IOBSCHAR = ROBSU(JOBS,MDBOCH)
  ICDTYP = IBITS(IOBSCHAR, NCDTBP , NCDTOC)
  II4    = IBITS(IOBSCHAR, NRETTBP, NRETTOC)
  IIC    = IBITS(IOBSCHAR, NINSTBP, NINSTOC)
  IOBSCHAR_OUT = 0
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT,IAREA1,NARETBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT,II4   ,NRETTBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT,IIC   ,NINSTBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT,ICDTYP,NCDTBP )
  ROBSU(JOBS,MDBOCH) = IOBSCHAR_OUT
ENDDO

!*          2.2   Store in ODB

CALL PUTDB('SUOBAREA', 0, IRET, INFO, 0,ZINFO, 0)

!     -------------------------------------------------------------
!*       3. GET SATELLITE DATA - All are NSATEM
!*          -----------------------------------

IRET_SAT = 0
CALL GETDB('SUOBAREA_SAT', 0, IRET_SAT, INFO, 0, ZINFO,0,&
 & -1, KTSLOTNO, -1, -1, -1, -1)  
WRITE(NULOUT,*) ' SUOBAREA_SAT: ',IRET_SAT

!*       4. Loop CMA observation array
!           --------------------------

!*          4.1   Allocate and set default value
ALLOCATE(IAREA(IRET_SAT))
IAREA(:)=0

!*          4.2   For SATEM data we pick up the 'Sat data group number'.
DO JGRP=1,NSATGRP
  DO JOBS = 1,IRET_SAT
    IOBSCHAR = ROBSU(JOBS,MDBOCH)
    ICDTYP = IBITS(IOBSCHAR, NCDTBP , NCDTOC)
    ISATID = ROBSU(JOBS,MDB_SATID_AT_SAT)
    ISENSOR= ROBSU(JOBS,MDBSSIA)

! Satellite data groups are defined by their (bufrid,codetype,sensor)-triplet.

    IF(ISATID   == SATGRP_TABLE(JGRP)%bufrid   .AND. &
       & ICDTYP   == SATGRP_TABLE(JGRP)%codetype .AND. &
       & ISENSOR  == SATGRP_TABLE(JGRP)%sensor           ) THEN  
      IAREA(JOBS)=JGRP
    ENDIF

  ENDDO
ENDDO
IF(COUNT(IAREA(:)==0) /= 0) CALL ABOR1('SUOBAREA_SAT, SOME NOT SET to GRP-No')

!*          4.3   Put AREA in CMA
DO JOBS = 1,IRET_SAT
  IOBSCHAR = ROBSU(JOBS,MDBOCH)
  ICDTYP = IBITS(IOBSCHAR, NCDTBP , NCDTOC)
  II4    = IBITS(IOBSCHAR, NRETTBP, NRETTOC)
  IIC    = IBITS(IOBSCHAR, NINSTBP, NINSTOC)
  IOBSCHAR_OUT = 0
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT,IAREA(JOBS),NARETBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT ,II4     ,NRETTBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT ,IIC     ,NINSTBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT ,ICDTYP  ,NCDTBP )
  ROBSU(JOBS,MDBOCH) = IOBSCHAR_OUT
ENDDO

!*          4.4   Put back in ODB

DEALLOCATE(IAREA)
CALL PUTDB('SUOBAREA_SAT', 0, IRET_SAT, INFO, 0, ZINFO, 0)

!     -------------------------------------------------------------
!*       5. GET SATELLITE DATA - All are NSATOB
!*          -----------------------------------

IRET_SATOB = 0
CALL GETDB('SUOBAREA_SATOB', 0, IRET_SATOB, INFO, 0, ZINFO, 0,&
 & -1, KTSLOTNO, -1, -1, -1, -1)  
WRITE(NULOUT,*) ' SUOBAREA_SATOB: ',IRET_SATOB

IF (IRET+IRET_SAT+IRET_SATOB /= IOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)'Expecting IOBTOT=',IOBTOT,&
   & ' but got =',IRET,IRET_SAT,IRET_SATOB  
  CALL ABORTDB('SUOBAREA','INCONSISTENCIES FROM GETDB',IRET+IRET_SAT+IRET_SATOB)
ENDIF

!*       4. Loop CMA observation array
!           --------------------------

!*          4.1   Allocate and set default value
ALLOCATE(IAREA(IRET_SATOB))
IAREA(:)=0

!*          4.2   For SATOB data we pick up the 'Sat data group number'.
DO JGRP=1,NSATOBGRP
  DO JOBS = 1,IRET_SATOB
    IOBSCHAR = ROBSU(JOBS,MDBOCH)
    ICDTYP = IBITS(IOBSCHAR, NCDTBP , NCDTOC)
    ISATID = ROBSU(JOBS,MDB_SATID_AT_SAT)
    IMETHOD= ROBSU(JOBS,MDBSBCMM)

! SATOB data groups are defined by their (bufrid,codetype,method)-triplet.

    IF(ISATID   == SATOBGRP_TABLE(JGRP)%bufrid   .AND. &
       & ICDTYP   == SATOBGRP_TABLE(JGRP)%codetype .AND. &
       & IMETHOD  == SATOBGRP_TABLE(JGRP)%method           ) THEN  
      IAREA(JOBS)=JGRP
    ENDIF

  ENDDO
ENDDO
IF(COUNT(IAREA(:)==0) /= 0) CALL ABOR1('SUOBAREA_SATOB, SOME NOT SET to GRP-No')

!*          4.3   Put AREA in CMA
DO JOBS = 1,IRET_SATOB
  IOBSCHAR = ROBSU(JOBS,MDBOCH)
  ICDTYP = IBITS(IOBSCHAR, NCDTBP , NCDTOC)
  II4    = IBITS(IOBSCHAR, NRETTBP, NRETTOC)
  IIC    = IBITS(IOBSCHAR, NINSTBP, NINSTOC)
  IOBSCHAR_OUT = 0
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT,IAREA(JOBS),NARETBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT ,II4     ,NRETTBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT ,IIC     ,NINSTBP)
  IOBSCHAR_OUT = INSERT(IOBSCHAR_OUT ,ICDTYP  ,NCDTBP )
  ROBSU(JOBS,MDBOCH) = IOBSCHAR_OUT
ENDDO

!*          4.4   Put back in ODB

DEALLOCATE(IAREA)
CALL PUTDB('SUOBAREA_SATOB', 0, IRET_SATOB, INFO, 0, ZINFO, 0)

IF (LHOOK) CALL DR_HOOK('SUOBAREA',1,ZHOOK_HANDLE)
END SUBROUTINE SUOBAREA
