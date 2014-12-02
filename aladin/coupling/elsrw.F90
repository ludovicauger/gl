SUBROUTINE ELSRW(LDIFI, LDREADCOU)

!**** *ELSRW* - Control of time events for large scale fields

!     Purpose :   For some time steps: Swap ,
!     -------     read   in GT3BUF the large scale field

!** Interface :
!   ----------
!              *CALL* *ELSRW

!              Explicit arguments :   LDIFI: true if called from dfi session
!              -------------------

!              Implicit arguments :  None
!              -------------------

!     Method.
!     ------

!     Externals.
!     ---------
!            ERLBC : Read  and write into buffer for time NETLS2

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      V. Ducrocq     *CNRM/GMAP*   METEO-FRANCE
!      Original : 92-04-24

!     Modifications.
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      B. Bochenek (Oct 2013): EWB1, EWB2 removed, LLSWAP -> LLREADCOU
!      P.Marguinaud(Oct 2014): Read coupling files from IO server
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NSTOP
USE YOMCT2   , ONLY : NSTAR2
USE YOMCT3   , ONLY : NSTEP
USE YOMINI   , ONLY : LDFI
USE YOMDFI   , ONLY : NEDFI    ,NSTDFI
USE ELBC0A_MOD,ONLY : LCCPL
USE ELBC0B_MOD,ONLY : NEFRCL
USE ELBC3_MOD, ONLY : NETLS1   ,NETLS2
!----------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDIFI
LOGICAL, OPTIONAL ,INTENT(OUT)   :: LDREADCOU

!----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFILE

LOGICAL :: LLREADCOU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "erlbc.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSRW',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------
!*    1. Fist time step
!      ----------------

IF (NSTEP == NSTAR2) THEN
  NETLS1=NSTEP
  NETLS2=NETLS1+NEFRCL
ENDIF
!-----------------------------------------------------------------
!*    2. Read LBC time step
!      ---------------------

IF (LDFI.AND.NEDFI == 6) THEN
  LLREADCOU = (LDIFI.AND.(NSTEP == NETLS2).AND.(NSTEP /= NSTOP))&
   & .OR.((.NOT.LDIFI).AND.(NSTEP+NSTDFI == NETLS2).AND.&
   & (NSTEP /= NSTOP))
ELSE
  LLREADCOU=((NSTEP == NETLS2).AND.(NSTEP /= NSTOP))
ENDIF
IF (LLREADCOU) THEN
  NETLS1=NETLS2
  NETLS2=NETLS1+NEFRCL
  IF (LCCPL) THEN
    IFILE = (NETLS2-NSTAR2)/NEFRCL + 2
  ELSE
    IFILE = (NETLS2-NSTAR2)/NEFRCL + 1
  ENDIF
  CALL ERLBC(IFILE)
ENDIF

IF (PRESENT (LDREADCOU)) LDREADCOU = LLREADCOU

!-----------------------------------------------------------------
!*    3. Compute the weight EWB1 and EWB2
!        --------------------------------
!     B. Bochenek (Oct 2013)
!     Moved to elbc0b_mod
!     New management for coupling
!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSRW',1,ZHOOK_HANDLE)
END SUBROUTINE ELSRW
