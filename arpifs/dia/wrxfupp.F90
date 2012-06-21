SUBROUTINE WRXFUPP


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULUSR2
USE YOMCT0   , ONLY : CNMEXP
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMOP    , ONLY : CNMCA    ,LINC
USE YOMMP    , ONLY : MYPROC   ,NSTROUT
USE YOMXFU   , ONLY : NFDXFU   ,NXFUTS   ,NFRXFU, JPFUXT

#ifdef doc

!**** * WRXFUPP * - ROUTINE TO WRITE SPECIFIC FILE FOR INSTANTANEOUS FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMXFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRXFUPP*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMXFU

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!         SUPPDATE
!         NEWFA
!         FANOUV
!         FAIRNO
!         FAIRME
!         LFILAF
!         WRXFUDM

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        O.CLARY

!        ORIGINAL : 06/92
!        97-03-13 : JPh. Piedelievre (Distributed Memory)
!        01-08-06 : R. El khatib modularization + debug
!----------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=3) :: CLIDEN
CHARACTER(LEN=16) :: CLFNSH
INTEGER_M :: IDATEF(11)
INTEGER_M :: IINC, INBARI, INBARP, INIMES, IREP, IDTIME
LOGICAL :: LLIMST

!     -------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------

WRITE(NULOUT,*) ' START  WRXFUPP  '

INBARP=NFDXFU
LLIMST=.TRUE.
INIMES=1
IDTIME=0
CLIDEN='ARP'
IF (NSTEP >= 0 .AND. LINC) THEN
  IINC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
ELSE
  IINC=NSTEP
ENDIF
WRITE(CLFNSH,'(''ICMXF'',A4,''+'',I4.4)') CNMEXP(1:4),IINC

!*       2.    OPEN FILE
!              ---------

IF (MYPROC == 1) THEN
  CALL SUPPDATE(IDTIME,NXFUTS,JPFUXT,NFRXFU,IDATEF)
  CALL NEWFA(INBARP,CNMCA,NULUSR2,CLFNSH,LLIMST,INIMES,CLIDEN,IDATEF)
ELSEIF (MYPROC <= NSTROUT) THEN
  CALL FANOUV(IREP,NULUSR2,.FALSE.,CLFNSH,'NEW',.TRUE.,LLIMST,INIMES,INBARP,&
   &INBARI,CNMCA)
ENDIF 

!*       3.  WRITE GRID POINT FIELDS ON *FA* FILE
!            -------------------------------------

CALL WRXFUDM(NULUSR2)

!*       4.    CLOSE FILE
!              ----------

IF (MYPROC == 1) THEN
  IF (LRFILAF) THEN
    CALL LFILAF(IREP,NULUSR2,.FALSE.)
  ENDIF
  CALL FAIRME(IREP,NULUSR2,'UNKNOWN')
ELSEIF (MYPROC <= NSTROUT) THEN
  CALL FAIRNO(IREP,NULUSR2,'DELETE')
ENDIF


RETURN
END SUBROUTINE WRXFUPP
