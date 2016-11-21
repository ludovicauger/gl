SUBROUTINE HDEPART(ROBHDR,ROBODY,SATBODY, & 
 & KDOBS,KDBDY,KMXBDY,KTYPE,KCMBDY,KVNM,PHOFX)  

!**** *HDEPART* - Compute and save departures

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!   COMPUTE DEPARTURES

!**   INTERFACE
!     ---------
!     *CALL* *HDEPART(KDOBS,KDBDY,KTYPE,
!                     KCMBDY,KVNM,PHOFX)*
!     WHERE KDOBS = Number of observations
!           KDBDY = Second dimension, data
!           KMXBDY= Actual maximum number of data.
!           KTYPE = Code type for TOVS, AIREP type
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
!     S.Saarinen      16/08/06 : More vectorization by use of ROBODY%MBODYJOBS
!     S.Healy         15/08/06 : Fix for missing hi-res GPSRO departure 
!     Y.Tremolet    22-Feb-2008 Obs space adjoint test
!     A.Geer        18-Aug-2009 Rationalise use of UPDATE table (hires, lores etc.)
!     P. Lopez      07-Oct-2010 Added case of ground-based radar precipitation obs
!     P. Poli       03-Mar-2011 VarBC for surface observations
!     C. Soci       28-Feb-2012 Variable obs error for T2m - Mesan corr fct
!     C. Payan      06-Mar-2012 KVNM<0 handling, base 38_main
!     A. Geer       28-Jul-2015 Pre-OOPS VarBC cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : NUPTRA, NSIM4D, NSIM4DL
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LECMWF, LCANARI, LOBSREF, LOBSC1, NCONF, LSCREEN
USE YOMANCS  , ONLY : RMDI
USE YOMVRTL  , ONLY : LOBSTL
USE YOMCOCTP , ONLY : NRADAR, NTEMP
USE QALBAR   , ONLY : NRESECR
USE YOMLUN   , ONLY : NULERR
USE YOMDIMO  , ONLY : NOBTOTG
USE YOMCOSJO , ONLY : LADJOBS
USE TESTVAR_MIX, ONLY: LTWINTRUTH, TWINDEPART, LTESTADJH
USE VARNO_MODULE, ONLY : VARNO
USE DBASE_VIEW_MOD, ONLY: DBASE_VIEW
USE QALORI   , ONLY : LVARSIGO

IMPLICIT NONE

TYPE(DBASE_VIEW), INTENT(INOUT)  :: ROBHDR,ROBODY,SATBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE
INTEGER(KIND=JPIM),INTENT(IN)    :: KCMBDY(KDOBS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNM(KDOBS,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHOFX(KDOBS,KDBDY) 
INTEGER(KIND=JPIM) :: JOBS,JBODY
INTEGER(KIND=JPIM) :: IIVNM,IBODY,IRESECR
INTEGER(KIND=JPIM) ,DIMENSION(KDOBS) :: ICDTYP
REAL(KIND=JPRB) :: ZOBSV,ZOBSE,ZBIAS,ZDEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------
!*       0.       Define which departure type to implement
!                 ----------------------------------------

IF (LHOOK) CALL DR_HOOK('HDEPART',0,ZHOOK_HANDLE)

IF (LCANARI) THEN
  IF (NRESECR == 1) THEN
    IRESECR=ROBODY%FG_DEPAR_AT_BODY
  ELSE
    IRESECR=ROBODY%AN_DEPAR_AT_BODY
  ENDIF
ELSE
  IRESECR=ROBODY%AN_DEPAR_AT_BODY
ENDIF

!     ------------------------------------------------------------------
!*       1.       Departures (obs-model)
!                 ----------------------


!*          1.1   Loop the data
!*                THIS LOOP VECTORIZES (on Fujitsu)


DO IBODY=1,ROBODY%MLNKH2B(KDOBS+1)-1

!*          1.2   The observations
  JOBS = ROBODY%MBODYJOBS(IBODY)
  JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)

    IIVNM=KVNM(JOBS,JBODY)
    IF(IIVNM <= 0 .OR. IIVNM == VARNO%BT_REAL) THEN
      ! Unrecognised varnos or SMOS: make sure obs-equivalent is RMDI
      PHOFX(JOBS,JBODY) = RMDI
      CYCLE
    ENDIF      

!*          1.2.1 Pick up observed value, bias and obs error
!                 As well as VarQC parameters
    IF (LVARSIGO .AND. IIVNM == 39) THEN
      ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      IF (ZOBSV < 260.0_JPRB) THEN
        ZOBSE=1.5_JPRB+0.1_JPRB*(270.0_JPRB-ZOBSV)+0.15_JPRB*(260.0_JPRB-ZOBSV)
      ELSEIF ((ZOBSV >= 260.0_JPRB) .AND. (ZOBSV < 270.0_JPRB)) THEN
        ZOBSE=1.5_JPRB+0.1_JPRB*(270.0_JPRB-ZOBSV)
      ELSE
        ZOBSE=1.5_JPRB
      ENDIF
    ELSE
      ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      ZOBSE=ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
    ENDIF
    IF(LOBSTL) THEN
      ZBIAS=0.0_JPRB
    ELSE
      ZBIAS=ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)
    ENDIF

    IF(ZOBSV == RMDI .OR. ZBIAS == RMDI .OR. PHOFX(JOBS,JBODY) == RMDI) THEN
      ZDEP=RMDI
    ELSE

!*                Over-write observed value

      IF (LTWINTRUTH) THEN
        ZOBSV=(PHOFX(JOBS,JBODY)+ZBIAS) + TWINDEPART

        ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)=ZOBSV
      ENDIF

!*          1.2.2 Compute departure. Correct for bias


!     The parenthesis in the next two lines do matter
!     for identical twin experiments to be identical.
      ZDEP=ZOBSV-(PHOFX(JOBS,JBODY)+ZBIAS)
      
!*          1.2.3 For the incremental case, set ZDEP to
!                 (y-H(xb)-Hs(xs)+Hs(xsb))

      IF(NCONF == 131 .AND. .NOT.LOBSREF.AND.ZDEP /= RMDI .AND. LOBSTL) THEN

        ! set the departure to ZERO for GPSRO when hi-res dep. missing
        IF (IIVNM == VARNO%BEND_ANGLE .AND. ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1)) == RMDI) THEN 
           ZDEP = 0.0_JPRB
        ELSE
           ZDEP = ZDEP-ZOBSV+ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1))
        ENDIF 
    
      ENDIF
    ENDIF

!*          1.2.4 Current departure

    ROBODY%DATA(IBODY,IRESECR)=ZDEP
! add zdep in mdb_q2_at_radar_body for screening
    IF (LSCREEN.AND..NOT.LECMWF) THEN
      ICDTYP(JOBS) = ROBHDR%DATA(JOBS, ROBHDR%OBSTYPE_AT_HDR)
      IF (IIVNM == VARNO%RH .AND. ICDTYP(JOBS) == NRADAR) THEN
        SATBODY%DATA(IBODY-1, SATBODY%Q_AT_RADAR_BODY(2))=ZDEP
      ENDIF
    ENDIF

!*          1.2.5 High resolution departure in MDBIFC1
!                 If NUPTRA=0 save also as FG-departure in MDBOMF

    IF(LOBSC1) THEN
      IF(NUPTRA /= NRESUPD)  ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1))=ZDEP
      IF(NUPTRA == 0)        ROBODY%DATA(IBODY,ROBODY%FG_DEPAR_AT_BODY) = ZDEP

!*          1.2.7 Departure from low resolution analysis
    ELSEIF(NCONF == 131 .AND. NSIM4D == NSIM4DL) THEN
      ROBODY%DATA(IBODY,ROBODY%LORES_AT_UPDATE(NUPTRA+1))=ZDEP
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

!* Special treatment for non-VarBC bias corrections
!    -copy original bias correction back into biascorr@body
    IF((ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%PS).OR. &
     & (ROBHDR%DATA(JOBS, ROBHDR%OBSTYPE_AT_HDR) == NTEMP))THEN
       ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY) = ROBODY%DATA(IBODY,ROBODY%BIASCORR_FG_AT_BODY)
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
