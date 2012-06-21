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

USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : LOBSIO
USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
            &NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,&
            &NTSLOTNO
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL   ,NULERR
USE YOMCUN   , ONLY : CMAFILES


IMPLICIT NONE

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDR, IADDRC, IOBNTV, IOBSCA, IOBTOT, IOBTOV,&
             &IOFFNTV, IOFFSCA, IOFFTOT, IOFFTOV
LOGICAL :: LLAMTOVS
!     ------------------------------------------------------------------

LLAMTOVS=.FALSE.

!*       1.    VAR AND OI ANALYSIS
!              -------------------

IF(CDCONF == 'C'.OR.CDCONF == 'V') THEN
  IF(CDCONF == 'C')                  THEN
    IF(NOBTOT /= 0)                    THEN
      CALL HORCST
    ENDIF
  ELSEIF(CDCONF == 'V')             THEN
    IF(LOBSIO)            THEN
      WRITE(NULOUT,'('' ** READ OBS. (CMA) '')')
      WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)')NCMAFL  (NTSLOTNO)
      WRITE(NULOUT,'(''    FILE NAME    : '',A)')CMAFILES(NTSLOTNO)
      IADDRC=NTSLPT(NTSLOTNO)+1
      CALL READOBA(NCMAFL(NTSLOTNO),CMAFILES(NTSLOTNO),NTSLOTNO,IADDRC)
    ENDIF
    IADDR = NTSLPT (NTSLOTNO)
    IOBTOT  = NTSLTOB(NTSLOTNO)
    IOFFTOT = NTSLTOBOFF(NTSLOTNO)
    IOBTOV  = NTSLTOV(NTSLOTNO)
    IOFFTOV = NTSLTOVOFF(NTSLOTNO)
    IOBNTV  = NTSLNTV(NTSLOTNO)
    IOFFNTV = NTSLNTVOFF(NTSLOTNO)
    IOBSCA  = NTSLSCA(NTSLOTNO)
    IOFFSCA = NTSLSCAOFF(NTSLOTNO)
    CALL OBATABS(IADDR,IOBTOT,IOBTOV,IOBNTV,IOBSCA,&
     &IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA,LLAMTOVS)
  ENDIF
ELSE
  WRITE(NULERR,'('' ** ERROR IN OBSPREP; BAD CDCONF '',A)')CDCONF
  CALL ABOR1('OBSPREP:BAD CDCONF')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE OBSPREP


