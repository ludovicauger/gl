SUBROUTINE OBSPREP(CDCONF)

!**** *OBSPREP* - PREPARATION OF OBSERVATIONS

!     Purpose.
!     --------

!        PREPARATION OF OBSERVATIONS

!**   Interface.
!     ----------
!        *CALL* *OBSPREP(CDCONF)

!        Explicit arguments :
!        --------------------
!        CDCONF : CONFIGURATION OF WORK

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        OBATABS- OBS. PARAMETERS
!        HORCST - HORIZONTAL INTERPOLATION OF CONSTANT FIELDS
!        READOBA- READ IN OBSERVATIONS

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Drasko Vasiljevic *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-03-04
!        M.Hamrud : 95-09-20 New CMA format
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE YOMDIMO  , ONLY : NOBTOT
USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
            &NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,&
            &NTSLOTNO
USE YOMLUN   , ONLY : NULOUT   ,NULERR


IMPLICIT NONE

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ITSLOTNO, IOBNTV, IOBSCA, IOBTOT, IOBTOV
INTEGER_M :: IOFFNTV, IOFFSCA, IOFFTOT, IOFFTOV
LOGICAL :: LLAMTOVS
!     ------------------------------------------------------------------

LLAMTOVS=.FALSE.

!*       1.    VAR AND OI ANALYSIS
!              -------------------

IF(CDCONF == 'C'.OR.CDCONF == 'V') THEN
  IF(CDCONF == 'C') THEN
    IF(NOBTOT /= 0) THEN
      CALL HORCST
    ENDIF
  ELSEIF(CDCONF == 'V') THEN
    ITSLOTNO = NTSLOTNO
!   IADDR = NTSLPT (NTSLOTNO)
    IOBTOT  = NTSLTOB(NTSLOTNO)
    IOFFTOT = NTSLTOBOFF(NTSLOTNO)
    IOBTOV  = NTSLTOV(NTSLOTNO)
    IOFFTOV = NTSLTOVOFF(NTSLOTNO)
    IOBNTV  = NTSLNTV(NTSLOTNO)
    IOFFNTV = NTSLNTVOFF(NTSLOTNO)
    IOBSCA  = NTSLSCA(NTSLOTNO)
    IOFFSCA = NTSLSCAOFF(NTSLOTNO)
    IF(IOBTOT /= 0) THEN
      CALL OBATABS(ITSLOTNO,&
       &IOBTOT ,IOBTOV ,IOBNTV ,IOBSCA ,&
       &IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA,&
       &LLAMTOVS)
    ENDIF
  ENDIF
ELSE
  WRITE(NULERR,'('' ** ERROR IN OBSPREP; BAD CDCONF '',A)')CDCONF
  CALL ABOR1('OBSPREP:BAD CDCONF')
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE OBSPREP


