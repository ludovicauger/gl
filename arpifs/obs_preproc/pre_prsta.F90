SUBROUTINE PRE_PRSTA(YDOBSET,KLEN)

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
!      Original : 95-03-15

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Geer        25-Nov-2010 Screening summary in JO table 
!        A.Geer        11-Mar-2011 Screening summary now threadsafe
!        A.Geer        03-Jan-2012 New ALLSKY obstype
!        A.Geer        15-Mar-2016 New sets (remove THSAFE versions)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE PARCMA   , ONLY : JPMXVAR
USE PARDIMO  , ONLY : JPXVAR
USE YOMANCS  , ONLY : RMDI     
USE YOMSCREE , ONLY :    NRDBRR   ,NRDBRD   ,&
 & NREVTOT  ,NDEVTOT  ,NDOBVA   ,NDEPEX   ,&
 & NDEPNE     
USE YOMNMEV  , ONLY : NOREV1   ,NODEV1
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCOCTP , ONLY : MSQBYCTP, NSATEM, NSATOB, NLIMB, NALLSKY
USE YOMCOSJO , ONLY : JOT
USE YOMDB
USE MPL_MODULE
USE OML_MOD, ONLY : OML_MY_THREAD, OML_SET_LOCK, OML_UNSET_LOCK
USE OBSOP_SETS, ONLY : CLASS_OBSOP_SETS, TYPE_SET_INFO

IMPLICIT NONE

TYPE(CLASS_OBSOP_SETS), INTENT(IN) :: YDOBSET
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 

INTEGER(KIND=JPIM) :: ILIST(32),IRSTA(4),IDSTA(4)

TYPE(TYPE_SET_INFO) :: YSETINFO

INTEGER(KIND=JPIM) :: ICMVNM, ICOUNT,&
 & IEVENT, ILEV, IOBTYP, JNLV, JO, JOBS, & 
 & ICTPSQ, JVNM, IIVAR, JCDTYP

INTEGER(KIND=JPIM) :: JSET

INTEGER(KIND=JPIM) :: &
    &   I_NRDBRR (SIZE(NRDBRR ,DIM=1),SIZE(NRDBRR ,DIM=2)), &
    &   I_NREVTOT(SIZE(NREVTOT,DIM=1),SIZE(NREVTOT,DIM=2)), &
    &   I_NRDBRD (SIZE(NRDBRD ,DIM=1),SIZE(NRDBRD ,DIM=2)), &
    &   I_NDEVTOT(SIZE(NDEVTOT,DIM=1),SIZE(NDEVTOT,DIM=2)), &
    &   I_NDOBVA (SIZE(NDOBVA ,DIM=1),SIZE(NDOBVA ,DIM=2)), &
    &   I_NDEPNE (SIZE(NDEPNE ,DIM=1),SIZE(NDEPNE ,DIM=2)), &
    &   I_NDEPEX (SIZE(NDEPEX ,DIM=1),SIZE(NDEPEX ,DIM=2))

CHARACTER (LEN = 10) ::  CLV(JPMXVAR)
REAL(KIND=JPRB) :: ZLAYL(JPMXVAR,2)
INTEGER(KIND=JPIM) :: IVARL(JPMXVAR)

REAL(KIND=JPRB) :: ZCMOMF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ngedeve.intfb.h"
#include "ngedsta.intfb.h"
#include "ngereve.intfb.h"
#include "ngersta.intfb.h"
#include "hvnmtlt.intfb.h"

#include "fcobs.func.h"

#include "openmp_obs.h"

!*
!     ------------------------------------------------------------------

!*       1.      INITIALIZE
!                ----------

!*          1.1  INITIALIZE THE LOCAL ARRAYS

IF (LHOOK) CALL DR_HOOK('PRE_PRSTA',0,ZHOOK_HANDLE)

!*          1.2  INITIALIZE THE GLOBAL ARRAYS
I_NRDBRR (:,:) = 0
I_NREVTOT(:,:) = 0
I_NRDBRD (:,:) = 0
I_NDEVTOT(:,:) = 0
I_NDOBVA (:,:) = 0
I_NDEPNE (:,:) = 0
I_NDEPEX (:,:) = 0

CALL HVNMTLT(JPMXVAR,CLV,IVARL,ZLAYL)

!*
!     ------------------------------------------------------------------

!*       2.       COLLECT THE SCREENING INFORMATION
!                 ---------------------------------

!*          2.2   LOOP OVER THE OBSERVATIONS

OBS_LOOP: DO JOBS = 1, KLEN

  IOBTYP = ROBHDR(JOBS,MDBOTP)

!*          2.4   GET REPORT STATUS

  CALL NGERSTA(INT(ROBHDR(JOBS,MDBRST)),ICOUNT,IRSTA)

!*          2.5   COUNT FOR ACTIVE/PASSIVE/REJECTED/BLACKLISTED

  IF(IRSTA(1) == 1) I_NRDBRR(IOBTYP,1) = I_NRDBRR(IOBTYP,1) + 1
  IF(IRSTA(2) == 1) I_NRDBRR(IOBTYP,2) = I_NRDBRR(IOBTYP,2) + 1
  IF(IRSTA(3) == 1) I_NRDBRR(IOBTYP,3) = I_NRDBRR(IOBTYP,3) + 1
  IF(IRSTA(4) == 1) I_NRDBRR(IOBTYP,4) = I_NRDBRR(IOBTYP,4) + 1

!*          2.6   COUNT FOR THE REPORTS

  I_NRDBRR(IOBTYP,5) = I_NRDBRR(IOBTYP,5) + 1

!*          2.7   GET REPORT EVENTS

  CALL NGEREVE(INT(ROBHDR(JOBS,MDBREV1)),IEVENT,ILIST)

!*          2.8   COLLECT REPORT EVENTS OF DIFFERENT OBS.TYPES

  IF(IEVENT /= 0) THEN
    DO JO = 1, NOREV1
      IF(ILIST(JO) == 1) THEN
        I_NREVTOT(IOBTYP,JO) = I_NREVTOT(IOBTYP,JO) + 1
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

    CALL NGEDSTA(INT(ROBODY(JNLV,MDBDSTA)),ICOUNT,IDSTA)

!*          3.2   COUNT FOR ACTIVE/PASSIVE/REJECTED/BLACKLISTED

    IF(IDSTA(1) == 1) I_NRDBRD(IOBTYP,1) = I_NRDBRD(IOBTYP,1) + 1
    IF(IDSTA(2) == 1) I_NRDBRD(IOBTYP,2) = I_NRDBRD(IOBTYP,2) + 1
    IF(IDSTA(3) == 1) I_NRDBRD(IOBTYP,3) = I_NRDBRD(IOBTYP,3) + 1
    IF(IDSTA(4) == 1) I_NRDBRD(IOBTYP,4) = I_NRDBRD(IOBTYP,4) + 1

!*          3.3   COUNT FOR THE DATA IN OBSERVATION TYPES

    I_NRDBRD(IOBTYP,5) = I_NRDBRD(IOBTYP,5) + 1

!*          3.4   COUNT FOR DATA IN OBSERVATION TYPES/VARIABLES

    ICMVNM = ROBODY(ILEV,MDBVNM)
        
    I_NDOBVA(IOBTYP,ICMVNM) = I_NDOBVA(IOBTYP,ICMVNM) + 1

!*             3.4.1   FIRST GUESS DEPARTURE EXIST/NONEXIST

    ZCMOMF = ROBODY(ILEV,MDBOMF)
    IF(ZCMOMF == RMDI) THEN
      I_NDEPNE(IOBTYP,ICMVNM) = I_NDEPNE(IOBTYP,ICMVNM) + 1
    ELSE
      I_NDEPEX(IOBTYP,ICMVNM) = I_NDEPEX(IOBTYP,ICMVNM) + 1
    ENDIF

!*          3.5   GET DATUM EVENTS

    CALL NGEDEVE(INT(ROBODY(ILEV,MDBDEV1)),IEVENT,ILIST)

!*          3.6   COUNT FOR DATUM EVENTS IN DIFFERENT OBS.TYPES

    IF(IEVENT /= 0) THEN
      DO JO = 1, NODEV1
        IF(ILIST(JO) == 1) THEN
          I_NDEVTOT(IOBTYP,JO) = I_NDEVTOT(IOBTYP,JO) + 1
        ENDIF
      ENDDO
    ENDIF

!*          3.7   DATUM STATUS AND EVENT SUMMARY IN "JO TABLE" FORM

    ! Tricky indexing copied/amalgamated from hop / hjo   
    IF(IOBTYP == NSATEM .OR. IOBTYP == NSATOB .OR. &
     & IOBTYP == NLIMB  .OR. IOBTYP == NALLSKY ) THEN   
      JSET   = ROBHDR(JOBS,MDB_KSET_AT_INDEX)      
      YSETINFO = YDOBSET%INFORM(JSET)
      ICTPSQ = YSETINFO%GROUP
    ELSE
      JCDTYP = ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
      ICTPSQ = MSQBYCTP(JCDTYP)
    ENDIF

    IIVAR = -1
    DO JVNM=1,JPMXVAR
      IF (ICMVNM == NVNUMB(JVNM)) IIVAR=IVARL(JVNM)
    ENDDO

    IF ((IIVAR  >= 1) .AND. (IIVAR  <= JPXVAR)) THEN

!$OMP CRITICAL 

      ! Count
      JOT(IOBTYP)%JOST(ICTPSQ)%COUNTALL(IIVAR,1)= &
        & JOT(IOBTYP)%JOST(ICTPSQ)%COUNTALL(IIVAR,1) + 1 
      ! Status
      JOT(IOBTYP)%JOST(ICTPSQ)%STATUS(IIVAR,1:4)= &
        & JOT(IOBTYP)%JOST(ICTPSQ)%STATUS(IIVAR,1:4) + IDSTA(1:4)
      ! Events
      JOT(IOBTYP)%JOST(ICTPSQ)%EVENT1(IIVAR,1:NODEV1)= &
        & JOT(IOBTYP)%JOST(ICTPSQ)%EVENT1(IIVAR,1:NODEV1) + ILIST(1:NODEV1) 

!$OMP END CRITICAL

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

!$ CALL OML_SET_LOCK()
NRDBRR (:,:) = NRDBRR (:,:) + I_NRDBRR (:,:)
NREVTOT(:,:) = NREVTOT(:,:) + I_NREVTOT(:,:)
NRDBRD (:,:) = NRDBRD (:,:) + I_NRDBRD (:,:)
NDEVTOT(:,:) = NDEVTOT(:,:) + I_NDEVTOT(:,:)
NDOBVA (:,:) = NDOBVA (:,:) + I_NDOBVA (:,:)
NDEPNE (:,:) = NDEPNE (:,:) + I_NDEPNE (:,:)
NDEPEX (:,:) = NDEPEX (:,:) + I_NDEPEX (:,:)
!$ CALL OML_UNSET_LOCK()

!*
!     ------------------------------------------------------------------

!*       6.    RETURN
!              ------

6 CONTINUE
IF (LHOOK) CALL DR_HOOK('PRE_PRSTA',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PRE_PRSTA
