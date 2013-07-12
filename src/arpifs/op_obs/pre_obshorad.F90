SUBROUTINE PRE_OBSHORAD

!     *PRE_OBSHORAD* - Horizontal interpolation of the model variables
!                  from grid points to observation points (adjoint part)

!     Purpose.
!     -------
!        To prepare use of semi-lagrangian interpolation routines.

!     Interface.
!     ---------
!        CALL PRE_OBSHORAD(...)

!     Explicit arguments :
!     --------------------
!            KIBUFP1  = S/L BUFFERS TABLE
!            POBB1    = S/L BUFFER

!     Externals
!     ---------
!        SLINTAD - S/L INTERPOLATOR

!     Author
!     ------
!        Drasko Vasiljevic *ECMWF*

!**   AUTHOR
!     -------
!     90-05-19 Original by D. Vasiljevic

!     Modifications
!     -------------
!     02-06-19 S.Saarinen  : CALL GETDB to get ABNOB, MAPOMM & OBSTYPE
!     02-03-27 C. Fischer  : Modified correction of compas (adapted from P Moll)
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     J.Hague       21-Mar-2011 YGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMECTAB , ONLY : YECVAR, NTSLTOB
USE YOMDB
USE YOMLUN   , ONLY : NULERR
USE OBSHOR_CACHE_MIX
USE GOMS_MIX, ONLY  : YGOM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ITS, JOBS, IRET, INFO(0),JTSLOT, IPROMBMP

REAL(KIND=JPRB) :: ZINFO(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "mpobseqad.intfb.h"

#include "openmp_obs.h"

!    --------------------------------------------------------------------
!*       1. PRESET
!           ------

IF (LHOOK) CALL DR_HOOK('PRE_OBSHORAD',0,ZHOOK_HANDLE)
IF(YGOM%YGLOB%LPREMPOBS) THEN
  
  CALL GSTATS(94,0)
  
  
  DO JTSLOT=1,NACTIM
    YECVAR%NTSLOTNO=JTSLOT
    ITS = YECVAR%NTSLOTNO
  
    CALL GSTATS(1861,0)
    IPROMBMP = NTSLTOB(ITS)
  
    CALL OBSHOR_CACHE_ALLOC('PRE_OBSHORAD', ITS, IPROMBMP)
    CALL GSTATS(1861,1)
  
    IF (.NOT.OBSHOR_CACHE(ITS)%PROCESSED) THEN
      IRET = 0
      CALL GETDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0,   &! Get ROBSU
       & -1, ITS, -1, -1, -1, -1)  
      
      IF (IRET /= IPROMBMP) THEN
        WRITE(NULERR,*) '*** Error in PRE_OBSHORAD: INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'
        WRITE(NULERR,*) 'For timeslot=',ITS,' expecting =',IPROMBMP,', but got =',IRET
        CALL ABORTDB('PRE_OBSHORAD','INCONSISTENCIES FROM GETDB',IRET)
      ENDIF
  
      IF (IPROMBMP > 0) THEN
        DO JOBS=1,IPROMBMP
          OBSHOR_CACHE(ITS)%OBSTYPE(JOBS) = ROBSU(JOBS, MDBOTP)
          OBSHOR_CACHE(ITS)%MAPOMM(JOBS)  = ROBSU(JOBS, MDB_MAPOMM_AT_INDEX)
          OBSHOR_CACHE(ITS)%ABNOB(JOBS)   = ROBSU(JOBS, MDB_ABNOB_AT_INDEX)
        ENDDO
        
      ENDIF
  
      CALL PUTDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0)
  
      OBSHOR_CACHE(ITS)%PROCESSED = .TRUE.
    ENDIF
  
  ENDDO
  
  !    -------------------------------------------------------------------
  !*       2. TAKE INTERPOLATED VARIABLES FROM GOMU ETC.
  !           ------------------------------------------
  
  ! No worries : We quarantee at least one element allocation for IOB*() in OBSHOR_CACHE_MIX !
  
  !*      2.2  EXCHANGE OBS.EQ.
  
  
  CALL MPOBSEQAD(YGOM%YGLOB,YGOM,YECVAR)
    
  CALL GSTATS(94,1)

ENDIF

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PRE_OBSHORAD',1,ZHOOK_HANDLE)
END SUBROUTINE PRE_OBSHORAD
