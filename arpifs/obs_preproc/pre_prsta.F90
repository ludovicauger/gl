SUBROUTINE PRE_PRSTA(KSLOT,LDFIRST,KLEN)

!**** *PRE_PRSTA*  -  Collect and print ifs observation screening statistics

!     Purpose.
!     --------
!           Collect and print ifs observation screening statistics.

!**   Interface.
!     ----------
!        *CALL* *PRE_PRSTA

!        Explicit arguments : None
!        --------------------

!        Implicit arguments : None
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        GERSTA - GET REPORT STATUS
!        GEREVE - GET REPORT EVENTS
!        GEDSTA - GET DATUM STATUS
!        GEDEVE - GET DATUM EVENTS

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Heikki Jarvinen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-15
!        Modified : 
!        Elias Holm 20001009 : Use maximum variable number NVNUMAX for
!                              dimensioning NDOBVA, NDEPEX, and NDEPNE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI     
USE YOMSCREE , ONLY :    NRDBRR   ,NRDBRD   ,&
 & NREVTOT  ,NDEVTOT  ,NDOBVA   ,NDEPEX   ,&
 & NDEPNE     
USE YOMNMEV  , ONLY : NOREV1   ,NODEV1
USE YOMDB
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KSLOT ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDFIRST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM) :: ILIST(32),IRSTA(4),IDSTA(4)

INTEGER(KIND=JPIM) :: ICMVNM, ICOUNT,&
 & IEVENT, ILEV, IOBTYP, JNLV, JO, JOBS, ILEN, IPREVSL  

REAL(KIND=JPRB) :: ZCMOMF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ngedeve.intfb.h"
#include "ngedsta.intfb.h"
#include "ngereve.intfb.h"
#include "ngersta.intfb.h"

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!*       1.      INITIALIZE
!                ----------

!*          1.1  INITIALIZE THE LOCAL ARRAYS

IF (LHOOK) CALL DR_HOOK('PRE_PRSTA',0,ZHOOK_HANDLE)
IF(LDFIRST) THEN
  ILIST(:) = 0
  IRSTA(:) = 0
  IDSTA(:) = 0
ENDIF

!*          1.2  INITIALIZE THE GLOBAL ARRAYS

IF(LDFIRST) THEN
  NRDBRR (:,:) = 0
  NREVTOT(:,:) = 0
  NRDBRD (:,:) = 0
  NDEVTOT(:,:) = 0
  NDOBVA (:,:) = 0
  NDEPNE (:,:) = 0
  NDEPEX (:,:) = 0
ENDIF
!*
!     ------------------------------------------------------------------

!*       2.       COLLECT THE SCREENING INFORMATION
!                 ---------------------------------

ILEN = KLEN
!*          2.0   LOOP OVER THE SETS

IPREVSL = 0
!SET_LOOP: DO JSET = 1, NSETOT

!*          2.1   OBSERVATION TYPE

! IOBTYP = MOD(MTYPOB(JSET),100)

!*          2.2   LOOP OVER THE OBSERVATIONS

OBS_LOOP: DO JOBS = 1, ILEN

  IOBTYP = MOBHDR(JOBS,MDBOTP)

!*          2.4   GET REPORT STATUS

  CALL NGERSTA(MOBHDR(JOBS,MDBRST),ICOUNT,IRSTA)

!*          2.5   COUNT FOR ACTIVE/PASSIVE/REJECTED/BLACKLISTED

  IF(IRSTA(1) == 1) NRDBRR(IOBTYP,1) = NRDBRR(IOBTYP,1) + 1
  IF(IRSTA(2) == 1) NRDBRR(IOBTYP,2) = NRDBRR(IOBTYP,2) + 1
  IF(IRSTA(3) == 1) NRDBRR(IOBTYP,3) = NRDBRR(IOBTYP,3) + 1
  IF(IRSTA(4) == 1) NRDBRR(IOBTYP,4) = NRDBRR(IOBTYP,4) + 1

!*          2.6   COUNT FOR THE REPORTS

  NRDBRR(IOBTYP,5) = NRDBRR(IOBTYP,5) + 1

!*          2.7   GET REPORT EVENTS

  CALL NGEREVE(JOBS,IEVENT,ILIST)

!*          2.8   COLLECT REPORT EVENTS OF DIFFERENT OBS.TYPES

  IF(IEVENT /= 0) THEN
    DO JO = 1, NOREV1
      IF(ILIST(JO) == 1) THEN
        NREVTOT(IOBTYP,JO) = NREVTOT(IOBTYP,JO)+1
      ENDIF
    ENDDO
  ENDIF
!*
!     ------------------------------------------------------------------

!*       3.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------

  REP_LOOP: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
    ILEV = JNLV

!*          3.1   GET DATUM STATUS

    CALL NGEDSTA(MOBODY(JNLV,MDBDSTA),ICOUNT,IDSTA)

!*          3.2   COUNT FOR ACTIVE/PASSIVE/REJECTED/BLACKLISTED

    IF(IDSTA(1) == 1) NRDBRD(IOBTYP,1) = NRDBRD(IOBTYP,1) + 1
    IF(IDSTA(2) == 1) NRDBRD(IOBTYP,2) = NRDBRD(IOBTYP,2) + 1
    IF(IDSTA(3) == 1) NRDBRD(IOBTYP,3) = NRDBRD(IOBTYP,3) + 1
    IF(IDSTA(4) == 1) NRDBRD(IOBTYP,4) = NRDBRD(IOBTYP,4) + 1

!*          3.3   COUNT FOR THE DATA IN OBSERVATION TYPES

    NRDBRD(IOBTYP,5) = NRDBRD(IOBTYP,5) + 1

!*          3.4   COUNT FOR DATA IN OBSERVATION TYPES/VARIABLES

    ICMVNM = MOBODY(ILEV,MDBVNM)
        
    NDOBVA(IOBTYP,ICMVNM) = NDOBVA(IOBTYP,ICMVNM) + 1

!*             3.4.1   FIRST GUESS DEPARTURE EXIST/NONEXIST

    ZCMOMF = ROBODY(ILEV,MDBOMF)
    IF(ZCMOMF == RMDI) THEN
      NDEPNE(IOBTYP,ICMVNM) = NDEPNE(IOBTYP,ICMVNM) + 1
    ELSE
      NDEPEX(IOBTYP,ICMVNM) = NDEPEX(IOBTYP,ICMVNM) + 1
    ENDIF

!*          3.5   GET DATUM EVENTS

    CALL NGEDEVE(ILEV,IEVENT,ILIST)

!*          3.6   COUNT FOR DATUM EVENTS IN DIFFERENT OBS.TYPES

    IF(IEVENT /= 0) THEN
      DO JO = 1, NODEV1
        IF(ILIST(JO) == 1) THEN
          NDEVTOT(IOBTYP,JO) = NDEVTOT(IOBTYP,JO)+1
        ENDIF
      ENDDO
    ENDIF
!*
!     ------------------------------------------------------------------

!*       4.        CLOSE THE LOOP OVER ...
!                  -----------------------
!*
!           4.1    ... THE REPORT

  ENDDO REP_LOOP
!*
!           4.2    ... THE OBSERVATION

ENDDO OBS_LOOP
!*
!           4.3    ... THE SET

! IPREVSL = IPREVSL + MLNSET(JSET)
!ENDDO SET_LOOP

!*
!     ------------------------------------------------------------------

!*       6.    RETURN
!              ------

6 CONTINUE
IF (LHOOK) CALL DR_HOOK('PRE_PRSTA',1,ZHOOK_HANDLE)
END SUBROUTINE PRE_PRSTA
