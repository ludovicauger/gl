SUBROUTINE HDEPART(KDOBS,KLEN,KDBDY,KMXBDY,KCDTYP_TOVS,&
 & KCMBDY,KVNM,PHOFX)  

!**** *HDEPART* - Compute and save departures

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!   COMPUTE DEPARTURES

!**   INTERFACE
!     ---------
!     *CALL* *HDEPART(KDOBS,KLEN,KDBDY,KCDTYP_TOVS,
!                     KCMBDY,KVNM,PHOFX)*
!     WHERE KDOBS = First dimension, observations
!           KLEN  = Actual number of observations
!           KDBDY = Second dimension, data
!           KMXBDY= Actual maximum number of data.
!           KCDTYP_TOVS=Code type for TOVS
!           KCMBDY= Number of data in each report
!           KVNM  = body variable numbers
!           PHOFX = On input:  Model equivalents of obs: H(x).
!                   On output: Normalized departure. (OBS-H(x))/OBS_ERROR

!        HDEPART is called from HOP

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  01/04/99 : Original
!     Antje Dethof    28/04/03 : Add bias correction for REO3 data
!     Y.Tremolet    18-Feb-2005 Generate "truth" for identical twin exp
!     N.Bormann       24/07/05 : Bias correction for limb radiances
!     S.Saarinen      16/08/06 : More vectorization by use of MBODYJOBS
!     S.Healy         15/08/06 : Fix for missing hi-res GPSRO departure 
!     Y.Tremolet    22-Feb-2008 Obs space adjoint test
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMVAR   , ONLY : NDIAG    ,NUPTRA
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LCANARI  ,LOBSREF  ,LOBSC1   ,NCONF, LSCREEN
USE YOMANCS  , ONLY : RMDI
USE YOMVRTL  , ONLY : LOBSTL
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCOCTP , ONLY : NRADAR
USE YOMDB
USE QALBAR   , ONLY : NRESECR
USE YOMLUN   , ONLY : NULERR, NULOUT
USE YOMDIMO  , ONLY : NOBTOTG
USE YOMCOSJO , ONLY : LADJOBS, MOBSENS
USE TESTVAR_MIX, ONLY: LTWINTRUTH, TWINDEPART, LTESTADJH, LTESTADJB
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCDTYP_TOVS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCMBDY(KDOBS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNM(KDOBS,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHOFX(KDOBS,KDBDY) 
INTEGER(KIND=JPIM) :: JOBS,JBODY
INTEGER(KIND=JPIM) :: IIVNM,IBODY,IRESECR
INTEGER(KIND=JPIM) ,DIMENSION(KDOBS) :: ICDTYP
REAL(KIND=JPRB) :: ZOBSV,ZOBSE,ZBIAS,ZDEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"
!     ------------------------------------------------------------------
!*       0.       Define which departure type to implement
!                 ----------------------------------------

IF (LHOOK) CALL DR_HOOK('HDEPART',0,ZHOOK_HANDLE)

IF (LCANARI) THEN
  IF (NRESECR == 1) THEN
    IRESECR=MDBOMF
  ELSE
    IRESECR=MDBOMN
  ENDIF
ELSE
  IRESECR=MDBOMN
ENDIF

!     ------------------------------------------------------------------
!*       1.       Departures (obs-model)
!                 ----------------------

!*          1.1   Loop the data
!*                THIS LOOP VECTORIZES (on Fujitsu)

DO IBODY=1,MLNKH2B(KLEN+1)-1

!*          1.2   The observations
  JOBS = MBODYJOBS(IBODY)
  JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IIVNM=KVNM(JOBS,JBODY)
    IF(IIVNM == 0) CYCLE

!*          1.2.1 Pick up observed value, bias and obs error
!                 As well as VarQC parameters
    ZOBSV=ROBODY(IBODY,MDBVAR)
    ZOBSE=ROBODY(IBODY,MDBFOE)
    IF(LOBSTL) THEN
      ZBIAS=0.0_JPRB
    ELSEIF(IIVNM == NVNUMB(50)) THEN   ! brightness temp.
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSEIF(IIVNM == NVNUMB(68)) THEN   ! reo3
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSEIF(IIVNM == NVNUMB(92)) THEN   ! reo3 ch4
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSEIF(IIVNM == NVNUMB(79)) THEN   ! limb radiances
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSEIF(IIVNM == NVNUMB(6)) THEN    ! TCWV observations
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSE
      ZBIAS=0.0_JPRB
    ENDIF

    IF(ZOBSV == RMDI .OR. ZBIAS == RMDI .OR. PHOFX(JOBS,JBODY) == RMDI) THEN
      ZDEP=RMDI
    ELSE

!*                Over-write observed value

      IF (LTWINTRUTH) THEN
        ZOBSV=(PHOFX(JOBS,JBODY)+ZBIAS) + TWINDEPART

        ROBODY(IBODY,MDBVAR)=ZOBSV
      ENDIF

!*          1.2.2 Compute departure. Correct for bias

!     The parenthesis in the next two lines do matter
!     for identical twin experiments to be identical.
      ZDEP=ZOBSV-(PHOFX(JOBS,JBODY)+ZBIAS)
      
!*          1.2.3 For the incremental case, set ZDEP to
!                 (y-H(xb)-Hs(xs)+Hs(xsb))

      IF(NCONF == 131 .AND. .NOT.LOBSREF.AND.ZDEP /= RMDI) THEN
        IF(LOBSTL) THEN

! set the departure to ZERO for GPSRO when hi-res dep. missing

          IF (IIVNM == NVNUMB(76) .AND. ROBODY(IBODY,MDBIFC1(NUPTRA+1)) == RMDI) THEN 
             ZDEP = 0.0_JPRB
          ELSE
             ZDEP = ZDEP-ZOBSV+ROBODY(IBODY,MDBIFC1(NUPTRA+1))
          ENDIF 
    
        ELSE
          ZDEP = ZDEP-ROBODY(IBODY,MDBIFC2(NUPTRA+1))&
           & + ROBODY(IBODY,MDBIFC1(NUPTRA+1))  
        ENDIF
      ENDIF
    ENDIF

!*          1.2.4 Current departure

    ROBODY(IBODY,IRESECR)=ZDEP
! add zdep in mdb_q2_at_radar_body for screening
    IF (LSCREEN) THEN
      ICDTYP(JOBS) = ROBHDR(JOBS, MDBOTP)
      IF (IIVNM == NVNUMB(5) .AND. ICDTYP(JOBS) == NRADAR) THEN
        SATBODY(IBODY-1, MDB_Q2_AT_RADAR_BODY)=ZDEP
!        WRITE(NULOUT,*)"Q2_AT_RADAR_BODY vaut", SATBODY(IBODY-1,MDB_Q2_AT_RADAR_BODY),&
!&     "ibody-1=",IBODY-1,"jbody",JBODY,"mdbvnm",KVNM(JOBS,JBODY-1)
      ENDIF
    ENDIF

!*          1.2.5 High resolution departure in MDBIFC1
!                 If NUPTRA=0 save also as FG-departure in MDBOMF

    IF(LOBSC1) THEN
      IF(NUPTRA /= NRESUPD)  ROBODY(IBODY,MDBIFC1(NUPTRA+1))=ZDEP
      IF(NUPTRA == 0)        ROBODY(IBODY,MDBOMF) = ZDEP

!*          1.2.6 Departure from low resolution trajectory.

    ELSEIF(LOBSREF) THEN
      ROBODY(IBODY,MDBIFC2(NUPTRA+1))=ZDEP

!*          1.2.7 Departure from low resolution analysis

    ELSEIF(NDIAG /= 0 .AND. NCONF == 131) THEN
      ROBODY(IBODY,MDBIOMN(NUPTRA+1))=ZDEP
    ENDIF

!   Save Hb for adjoint test
    IF (LTESTADJB) THEN
      ROBODY(IBODY,MDB_OBSENS(MOBSENS,NUPTRA+1))=PHOFX(JOBS,JBODY)
    ENDIF
!*          1.2.8 Redefine phofx as normalized departure

    IF(ZDEP == RMDI .OR. ZOBSE == RMDI) THEN
      PHOFX(JOBS,JBODY)=RMDI
    ELSE
      IF (LADJOBS.OR.LTESTADJH) THEN
        PHOFX(JOBS,JBODY)=PHOFX(JOBS,JBODY)/ZOBSE
      ELSE
        PHOFX(JOBS,JBODY)=ZDEP/ZOBSE
      ENDIF
    ENDIF

!*          Print current departure and obs value if very few obs.
    IF (NOBTOTG<=20.AND.ZDEP/=RMDI) THEN
      WRITE(NULERR,*)'HDEPART: Obs value=',ZOBSV,' Departure=',ZDEP,&
           & ' Obs err=',ZOBSE,' H(x)=',PHOFX(JOBS,JBODY)
    ENDIF

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HDEPART',1,ZHOOK_HANDLE)
END SUBROUTINE HDEPART
