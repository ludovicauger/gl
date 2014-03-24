SUBROUTINE WRXFUPP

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
!         WRXFU
!         SUMPIOH

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      O.CLARY
!      ORIGINAL : 06/92

!     MODIFICATIONS.
!     --------------
!      01-08-06 : R. El khatib modularization + debug
!      R. El Khatib : 05-02-21 specific frequency array to reset instantaneous fluxes
!      P.Marguinaud : 28-05-10 Use SUMPIOH to test wether current proc will be doing IO
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULUSR2
USE YOMCT0   , ONLY : CNMEXP
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMOPH   , ONLY : CNMCA, LINC
USE YOMMP0   , ONLY : MYPROC, NSTROUT, NPROC
USE YOMXFU   , ONLY : NFDXFU, NRAZTS, NFRRAZ, JPFUXT, N1RAZ

IMPLICIT NONE

CHARACTER(LEN=3) :: CLIDEN
CHARACTER(LEN=16) :: CLFNSH
INTEGER(KIND=JPIM) :: IDATEF(11)
INTEGER(KIND=JPIM) :: IINC, INBARI, INBARP, INIMES, IREP, IDTIME
LOGICAL :: LLIMST
LOGICAL :: LLISIO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "newfa.intfb.h"
#include "suppdate.intfb.h"
#include "wrxfu.intfb.h"
#include "sumpioh.intfb.h"


!     -------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------

IF (LHOOK) CALL DR_HOOK('WRXFUPP',0,ZHOOK_HANDLE)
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


CALL SUMPIOH(NPROC,NSTROUT,LDISIO=LLISIO,KMYPROC=MYPROC)

!*       2.    OPEN FILE
!              ---------

IF (MYPROC == 1) THEN
  CALL SUPPDATE(IDTIME,NRAZTS,JPFUXT,NFRRAZ,N1RAZ,IDATEF)
  CALL NEWFA(INBARP,CNMCA,NULUSR2,CLFNSH,LLIMST,INIMES,CLIDEN,IDATEF)
ELSEIF (LLISIO) THEN
  CALL FANOUV(IREP,NULUSR2,.FALSE.,CLFNSH,'NEW',.TRUE.,LLIMST,INIMES,INBARP,&
   & INBARI,CNMCA)  
ENDIF 

!*       3.  WRITE GRID POINT FIELDS ON *FA* FILE
!            -------------------------------------

CALL WRXFU(NULUSR2)

!*       4.    CLOSE FILE
!              ----------

IF (MYPROC == 1) THEN
  IF (LRFILAF) THEN
    CALL LFILAF(IREP,NULUSR2,.FALSE.)
  ENDIF
  CALL FAIRME(IREP,NULUSR2,'UNKNOWN')
ELSEIF (LLISIO) THEN
  CALL FAIRNO(IREP,NULUSR2,'DELETE')
ENDIF

IF (LHOOK) CALL DR_HOOK('WRXFUPP',1,ZHOOK_HANDLE)
END SUBROUTINE WRXFUPP
