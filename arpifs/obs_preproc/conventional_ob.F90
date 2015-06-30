SUBROUTINE CONVENTIONAL_OB(KTSLOT, KPOOLNO)

!**** SUBROUTINE CONVENTIONAL_OB - PROCESS CONVENTIONAL OBS (NO SATOB)

!          DRASKO VASILJEVIC ECMWF          01/MAR/2001

!*    METHOD
!     ------

!        THE ODB IS SCANNED FOR ALL CONV OBSERVATIONS AND MAKECMA FUNCTIONS
!     ARE CARRIED OUT.

!*    INTERFACE
!     ---------

!     ***CALL*CONVENTIONAL_OB(KTSLOT)
!     WHERE KTSLOT = TIME SLOT

!*    EXTERNALS
!     ---------

!        GETDB    - GET DB
!        PUTDB    - STORE DB
!        CMOCTMAP - GET OBS./CODE TYPE SEQUENCE NO.s
!        TEMPINMF - PROCESS INPUT TEMPs
!        ABOR1    - ABNORMAL TERMINATION

!        CONVENTIONAL_OB IS CALLED BY SUBROUTINE MKCMARPL

!**   MODIFICATIONS
!     -------------

!     22-Jan-2007 : Sami Saarinen, ECMWF : Testing GETDB's new variable argument list
!     03-Apr-2007 : Chris Payan, MF : access to subroutines under LMKCMARPL 2D
!         LMKCMARPL(CDTYPSQ,OBTYPSQ)==previous(.NOT.LLNOPROC)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMCOCTP , ONLY : NSYNOP  ,NAIREP ,NDRIBU    &
 & ,NTEMP      ,NPILOT    ,NPAOB     &
 & ,NLDPCD     ,NSHPCD    ,NWPPCD     ,NEWPPCD   &
 & ,NDWLPCD    ,NJWPPCD   ,NBLDPCD    ,NBSHPCD   &     
 & ,NSYNOPSQ   ,NAIREPSQ  ,NDRIBUSQ              &
 & ,NTEMPSQ    ,NPILOTSQ  ,NPAOBSQ
USE YOMLUN   , ONLY : NULOUT   
USE YOMOBS   , ONLY : LMKCMARPL ,LMFSCRE

IMPLICIT NONE

INTEGER(KIND=JPIM) ,INTENT(IN) :: KTSLOT 
INTEGER(KIND=JPIM) ,INTENT(IN) :: KPOOLNO
INTEGER(KIND=JPIM) :: INFO(1), IRET

INTEGER(KIND=JPIM) :: ILEN, IOBTYP, ICDTYPE, IOBS
INTEGER(KIND=JPIM) :: IOBSQNO,ICDSQNO
INTEGER(KIND=JPIM) ::  JOBS

LOGICAL :: LLMESAGE, LLTAKEN

REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "cmoctmap.intfb.h"
#include "tempinmf.intfb.h"

#include "openmp_obs.h"

!*       1.       CONVENTIONAL OBS
!                 ----------------

!          1.1   INITIALIZE DB (LOCALL; ALL CONV REPs)

IF (LHOOK) CALL DR_HOOK('CONVENTIONAL_OB',0,ZHOOK_HANDLE)
IRET = 0
CALL GETDB('CONVENTIONAL',1,IRET,INFO,0,ZINFO,0,&
 & -1, KTSLOT, KPOOLNO, -1, -1, -1, &
!-- Replacing in SQLs' WHERE obstype IN ($synop, $airep, $dribu, $temp, $pilot, $paob) :
!   See SQLs : odb/ddl/conventional_rob(hdr|ody)_1.sql
 &  KOBSTYPE_V = (/NTEMP/))

IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO REPORTS (CONVENTIONAL) AVAILABLE '')')
ELSE
  WRITE(NULOUT,'(''     REPORTS (CONVENTIONAL) FOUND: '',I10)') IRET
ENDIF
CALL FLUSH(NULOUT)
ILEN = IRET

!*          1.2   LOOP OVER ALL THE CONV OBSERVATIONS

OBS_LOOP_CONV: DO JOBS = 1, ILEN
  IOBS = JOBS
  IOBTYP  = ROBHDR(IOBS,MDBOTP)
  ICDTYPE = ROBHDR(IOBS,MDB_CODETYPE_AT_HDR)
  LLMESAGE= .FALSE.
  LLTAKEN = .FALSE.
  CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYPE,IOBSQNO,ICDSQNO)

  IF(IOBTYP == NTEMP)     THEN
    IF(LMKCMARPL(ICDSQNO,NTEMPSQ)) THEN
      IF(LMFSCRE(NTEMP))              THEN
        CALL TEMPINMF (IOBS,&
                     & IOBTYP,ICDTYPE,IOBSQNO,ICDSQNO,&
                     & LLMESAGE,LLTAKEN)
      ENDIF
    ENDIF
  ENDIF

ENDDO OBS_LOOP_CONV

!           1.3   PUT THE DB AWAY

CALL PUTDB('CONVENTIONAL',1,IRET,INFO,0,ZINFO,0)

!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

IF (LHOOK) CALL DR_HOOK('CONVENTIONAL_OB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CONVENTIONAL_OB
