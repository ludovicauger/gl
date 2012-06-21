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
USE YOMDB    , ONLY : MLNKH2B  ,MOBODY   ,MOBHDR   ,MDBOTP   ,&
            &         MDBVNM   ,MDBDSTA  ,MDBDEV1
USE YOMLUN   , ONLY : NULOUT   ,NULERR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEN




INTEGER_M :: IDSTA(4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IIPS,&
             &IIZ, ILEV, JNLV, ILEN, JOBS


!     LOCAL LOGICAL SCALARS
LOGICAL :: LLPS, LLZ


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

WRITE(NULOUT,'(''     REDUNDANT MASS OBS'')')

!*          1.1   FIND OUT OBSERVATION POINTER TO THE REPORT

!*
!           1.2   COLLECT HEADER INFORMATION OF REFERENCE REPORT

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

  DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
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
       &IDSTA(4) == 1                       ) CYCLE ALLREP_LOOP
      LLPS = .TRUE.
      IIPS = JNLV
    ENDIF
  ENDDO
!*
!           2.4   REJECT ONE MASS OBSERVATION (Z)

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
