SUBROUTINE SUPPDATE(KDTIME,KPPDATE)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NINISH
USE YOMCT0   , ONLY : NCONF
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMINI   , ONLY : NEINI
USE YOMOP    , ONLY : CFNISH
USE YOMCST   , ONLY : RDAY

#ifdef DOC

!**** *SUPPDATE*  - Setup post-processind date

!     Purpose.
!     --------
!           To initialize the date to write out on an output file
!           (historical file or post-processing file)

!**   Interface.
!     ----------
!        *CALL* *SUPPDATE(...)*

!        Explicit arguments :
!        ------------------
!         KDTIME   - kind of date for the file : 
!                    0 <=> date of the model
!                    1 <=> date of the starting file + model forecast range
!                   (resulting date will differ if the starting file is already
!                    a forecast)
!         KPPDATE  - date in output file

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        ABOR1

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 99-07-20 from NEWFA
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KDTIME
INTEGER_M, INTENT(OUT) :: KPPDATE(11)

! ISEC0 : forecast time range in the initial file (in hours)
! IDATEF: date in starting file (if KDTIME=1 only) 

INTEGER_M :: IDATEF(11)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISEC, ISEC0, INBARI, IREP

CHARACTER*16 CLLEC

#include "fcttim.h"

!     ------------------------------------------------------------------

!*    1.    DECIDE SUITABLE DATE
!           --------------------

IF (KDTIME == 0) THEN

! Year : 
  KPPDATE(1) = NCCAA(NINDAT)
! Month : 
  KPPDATE(2) = NMM(NINDAT)
! Day : 
  KPPDATE(3) = NDD(NINDAT)
! Hour in the day (0 or 12) : 
  KPPDATE(4) = NSSSSS / 3600
! Minute in the hour (0) : 
  KPPDATE(5) = 0
! Others : 
  KPPDATE(10) = 0
  KPPDATE(11) = 0
  ISEC0=0

ELSEIF(KDTIME == 1) THEN

CLLEC='CADRE LECTURE   '
INBARI=0
CALL FAITOU(IREP,NINISH,.TRUE.,CFNISH,'OLD',.TRUE.,.TRUE.,1,1,INBARI,CLLEC)
CALL LFIMST(IREP,NINISH,.FALSE.)
CALL FADIES(IREP,NINISH,IDATEF)
CALL FAIRME(IREP,NINISH,'UNKNOWN')
! Year : 
  KPPDATE(1) = IDATEF(1)
! Month : 
  KPPDATE(2) = IDATEF(2)
! Day : 
  KPPDATE(3) = IDATEF(3)
! Hour in the day (0 or 12) : 
  KPPDATE(4) = IDATEF(4)
! Minute in the hour (0) : 
  KPPDATE(5) = IDATEF(5)
! Others : 
  KPPDATE(10) = IDATEF(10)
  KPPDATE(11) = IDATEF(11)
  IF (IDATEF(7) == 0) THEN
!   Analysis : 
    ISEC0=0
  ELSE
!   forecast : 
    IF (IDATEF(6) == 1) THEN
      ISEC0=IDATEF(7)*3600
    ELSEIF(IDATEF(6) == 2) THEN
      ISEC0=IDATEF(7)*3600*24
    ELSE
      CALL ABOR1 (' SUPPDATE : UNKNOWN VALUE IDATEF(6)')
    ENDIF
  ENDIF

ELSE

  CALL ABOR1('SUPPDATE : UNKNOWN VALUE KDTIME')

ENDIF



IF (NCONF == 701) THEN

! Uninitialised analysis :
  KPPDATE(6) = 1
  KPPDATE(7) = 0
  KPPDATE(8) = 0
  KPPDATE(9) = 0

ELSE

  ISEC=(ISEC0+NINT(REAL(NSTEP,JPRB)*TSTEP))/3600
  IF (ISEC <= 0) THEN
!   Analysis : 
    IF (KDTIME == 0) THEN
      KPPDATE(6) = 1
      KPPDATE(7) = 0
      KPPDATE(8) = 0
    ELSE
      KPPDATE(6) = IDATEF(6)
      KPPDATE(7) = IDATEF(7)
      KPPDATE(8) = IDATEF(8)
    ENDIF
    IF (NEINI == 0) THEN
      IF (KDTIME == 0) THEN
!       Uninitialised analysis :
        KPPDATE(9) = 0
      ELSE
        KPPDATE(9) = IDATEF(9)
      ENDIF
    ELSE
!     Initialised analysis in any case : 
      KPPDATE(9) = 1
    ENDIF
  ELSE
!   Forecast : 
    IF (ISEC < 65000) THEN
!     In hours : 
      KPPDATE(6) = 1
      KPPDATE(7) = ISEC
    ELSE
!     In days :
      KPPDATE(6) = 2
      KPPDATE(7) = ISEC/24
    ENDIF
    KPPDATE(8) = 0
    KPPDATE(9) = 10
  ENDIF

ENDIF


RETURN
END SUBROUTINE SUPPDATE
