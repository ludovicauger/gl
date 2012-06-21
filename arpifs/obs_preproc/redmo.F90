SUBROUTINE REDMO(KLEN)

!**** SUBROUTINE REDMO - REDUNDANT MASS OBSERVATION

!          HEIKKI JARVINEN   ECMWF          15/OCT/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        IN SYNOP AND PAOB OBSERVATIONS, THERE MAY BE BOTH THE SURFACE
!     PRESSURE AND GEOPOTENTIAL.  ONE OF THESE IS MADE REDUNDANT. (IN THE
!     IFS THE PREFERENCE IS ON SURFACE PRESSURE.)

!**   INTERFACE
!     ---------

!        CALL REDMO(KLEN)
!     WHERE KLEN    = DB LEN

!        REDMO IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------


!*    EXTERNALS
!     ---------

!        NGEDSTA - GET DATUM STATUS

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMDB
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMSCC   , ONLY : LSCDPR

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEN

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IIPS,&
             &IIZ, ILEV, JNLV, ILEN, JOBS
INTEGER_M :: IDSTA(4)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLPS, LLZ

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

IF(LSCDPR) WRITE(NULOUT,'(''     REDUNDANT MASS OBS'')')

!*
!     ------------------------------------------------------------------

!        2.       USE ONLY ONE MASS OBSERVATION
!                 -----------------------------
!*
!           2.1   LOOP OVER ALL REPORTS

ILEN = KLEN
ALLREP_LOOP: DO JOBS = 1 , ILEN
  LLPS = .FALSE.
  LLZ  = .FALSE.
!*
!           2.1   LOOP OVER THE REPORT

  ONE_REP_LOOP: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
    ILEV = JNLV
!*
!           2.2   ACTIVE GEOPOTENTIAL OBSERVATION

    IF((MOBODY(ILEV,MDBVNM)) == NVNUMB( 3)) THEN
      CALL NGEDSTA(MOBODY(ILEV,MDBDSTA),ICOUNT,IDSTA)
      IF(IDSTA(2) == 1.OR. IDSTA(3) == 1.OR.&
       &IDSTA(4) == 1                       ) CYCLE ALLREP_LOOP
      LLZ = .TRUE.
      IIZ = JNLV
!*
!           2.3   ACTIVE SURFACE PRESSURE OBSERVATION

    ELSEIF((MOBODY(ILEV,MDBVNM)) == NVNUMB(47)) THEN
      CALL NGEDSTA(MOBODY(ILEV,MDBDSTA),ICOUNT,IDSTA)
      IF(IDSTA(2) == 1.OR. IDSTA(3) == 1.OR.&
       &IDSTA(4) == 1                       ) THEN
        IF(LLPS)  CYCLE ONE_REP_LOOP
      ELSE
       LLPS = .TRUE.
       IIPS = JNLV
      ENDIF
    ENDIF
  ENDDO ONE_REP_LOOP
!*
!           2.4   REJECT ONE MASS OBSERVATION (Z)
 240 CONTINUE
  IF(LLZ) THEN
    IF(LLPS) THEN
      MOBODY(IIZ ,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IIZ ,MDBDSTA))
      MOBODY(IIZ ,MDBDEV1) = ICHEV1( MOBODY(IIZ ,MDBDEV1),ND1EVENT(13))
    ENDIF
  ENDIF
ENDDO ALLREP_LOOP
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
RETURN
END SUBROUTINE REDMO
