SUBROUTINE POST_OBSHORTL(LDMVO5)

!     *OBSHOR* - Horizontal interpolation of the model variables
!                from grid points to observation points.

!     Purpose.
!     -------
!        To prepare use of semi-lagrangian interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHOR(...)

!     Explicit arguments.
!     ------------------

!     Externals.
!     ---------
!        MPOBSEQ - MESSAGE PASSING OF GOM ARRAYS

!     Modifications.
!     -------------
!       J. Hague: 21-Mar-2011 YGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULERR
USE YOMECTAB , ONLY : YECVAR, NTSLTOB
USE GOMS_MIX , ONLY : YGOM
USE YOMDB
USE OBSHOR_CACHE_MIX

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDMVO5 


INTEGER(KIND=JPIM) :: ITS, JOBS
INTEGER(KIND=JPIM) :: IRET, INFO(0),JTSLOT,IPROMBMP

REAL(KIND=JPRB) :: ZINFO(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"
#include "qabitu.h"

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "mpobseqtl.intfb.h"

#include "openmp_obs.h"

!    --------------------------------------------------------------------
!*       1. PRESET.
!           ------

IF (LHOOK) CALL DR_HOOK('POST_OBSHORTL',0,ZHOOK_HANDLE)

IF(YGOM%YGLOB%LPREMPOBS) THEN

  CALL GSTATS(43,0)
  
  !*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS
  
  DO JTSLOT=1,NACTIM
    YECVAR%NTSLOTNO=JTSLOT
    ITS = YECVAR%NTSLOTNO
  
    IPROMBMP = NTSLTOB(ITS)
  
    CALL OBSHOR_CACHE_ALLOC('OBSHOR', ITS, IPROMBMP)
  
  
    IF (.NOT.OBSHOR_CACHE(ITS)%PROCESSED) THEN
      IRET = 0
      CALL GSTATS(1739,0)
      CALL GETDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0,   &! Get ROBSU
       & -1, ITS, -1, -1, -1, -1)  
      CALL GSTATS(1739,1)
  
      IF (IRET /= IPROMBMP) THEN
        WRITE(NULERR,*) '*** Error in POST_OBSHORTL: INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'
        WRITE(NULERR,*) 'For timeslot=',ITS,' expecting =',IPROMBMP,', but got =',IRET
        CALL ABORTDB('POST_OBSHORTL','INCONSISTENCIES FROM GETDB',IRET)
      ENDIF
  
  ! Note: Group needed for Rain Assimilation
  
      IF (IPROMBMP > 0) THEN
        DO JOBS=1,IPROMBMP
          OBSHOR_CACHE(ITS)%OBSTYPE(JOBS) = ROBSU(JOBS, MDBOTP)
          OBSHOR_CACHE(ITS)%OBSGRP(JOBS)  = ROBSU(JOBS, MDB_AREATYPE_AT_HDR)
          OBSHOR_CACHE(ITS)%MAPOMM(JOBS)  = ROBSU(JOBS, MDB_MAPOMM_AT_INDEX)
          OBSHOR_CACHE(ITS)%ABNOB(JOBS)   = ROBSU(JOBS, MDB_ABNOB_AT_INDEX)
        ENDDO
      ENDIF
  
      CALL GSTATS(1739,0)
      CALL PUTDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0)
      CALL GSTATS(1739,1)
  
      OBSHOR_CACHE(ITS)%PROCESSED = .TRUE.
    ENDIF
  ENDDO
  
  CALL GSTATS(43,1)
  
  !    -------------------------------------------------------------------
  !*        3. INSERT INTERPOLATED VARIABLES IN GOMU ETC.
  !            ------------------------------------------
  
  CALL GSTATS(93,0)
  ! No worries : We quarantee at least one element allocation for IOB*() in OBSHOR_CACHE_MIX !
    CALL MPOBSEQTL(LDMVO5,&
     & YGOM%YUA,YGOM%YS,YGOM%YUA_2D,YGOM%YS_2D,YGOM%YGLOB,YGOM,YECVAR)
  CALL GSTATS(93,1)

ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('POST_OBSHORTL',1,ZHOOK_HANDLE)
END SUBROUTINE POST_OBSHORTL
