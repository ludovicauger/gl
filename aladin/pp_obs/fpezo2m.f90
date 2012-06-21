SUBROUTINE FPEZO2M(CDCONF,LDLAG,PCIBUF1,KLENBUF,KDIM,KNUMSEG,KIO)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMFPEZO , ONLY : NSTREFP
USE YOMMUL   , ONLY : MLAT
USE YOMMP    , ONLY : MYPROC


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KIO
INTEGER_M :: KLENBUF
INTEGER_M :: KNUMSEG

!     DUMMY LOGICAL SCALARS
LOGICAL LDLAG



REAL_B :: PCIBUF1(KLENBUF)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMLAT


#ifdef DOC
! FPEZO2M:  Multitasking interface for ezone computations

! **      Purpose:
!         --------
!           looping call of EPOS/ENDEPOS



!**      Interface.
!        ----------
!        *CALL* *FPEZO2M(CDCONF,LDLAG,PCIBUF1,KLENBUF,KDIM,KNUMSEG,KIO)

!        Explicit arguments :  CDCONF   'P' or 'D' for phys. or dyn.
!        ------------------    LDLAG    .F. for EPOS and its post events out of
!                                               multitasking loops
!                                       .T. for ENDEPOS
!                              PCIBUF1   C+I zone buffer (only for epos)
!                              KLENBUF   buffer length          "
!                              KDIM      max number of buffer fields
!                              KNUMSEG   number of segments
!                              KIO       I/O scheme unit number
!        Implicit arguments :  see USE above
!        --------------------

!        Externals: EPOS, ENDEPOS
!        ---------
!     Author.
!     -------
!        G. Radnoti

!     Modifications.
!     --------------
!        Original : 98-09-29
#endif
! Multitasking loop (both for EPOS and for ENDEPOS)

IMLAT=0
DO WHILE (IMLAT < KNUMSEG)
  IMLAT=INCINT(MLAT,1)
  IF (.NOT.LDLAG) THEN
    CALL EPOS(IMLAT,CDCONF,PCIBUF1,KDIM,KLENBUF,KIO)
  ELSE
    IF (MYPROC <= NSTREFP) THEN
      CALL ENDEPOS(IMLAT,CDCONF)
    ENDIF
  ENDIF
ENDDO

RETURN
END SUBROUTINE FPEZO2M
