SUBROUTINE BLACK(KSET,KLEN)

!**** SUBROUTINE BLACK - INTERFACE TO PERFORM BLACKLISTING

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        INTERFACE TO PERFORM BLACKLISTING

!**   INTERFACE
!     ---------

!     ***CALL BLACK(...)
!     WHERE KOBS = NUMBER OF THE OBSERVATION SET

!        BLACK IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!        IFS PROVIDES AN INTERFACE TO THE BLACKLIST. THE EXPRESSIONS
!     OF THE BLACKLIST FILE ARE EVALUATED OUTSIDE IFS.  DECISIONS BASED
!     ON BLACKLIST ARE FEEDBACK TO THE CMA.

!*    EXTERNALS
!     ---------

!        BLACKBOX - IFS INTERFACE TO BLACKLIST
!        FEBLRE   - FEEDBACK BLACKLIST INFORMATION OF THE REPORT
!        FEBLDA   - FEEDBACK BLACKLIST INFORMATION OF THE DATUM

!**   MODIFICATIONS
!     -------------
!     01/04/19  E. Holm    : Add solar elevation and retrieval quality for REO3
!     01/05/08  g kelly    : Add line number to black for atovs
!     01/08/07  A. Dethof  : Add FOV, CLC, CP, PT for REO3
!     02/04/17  C. Koepken : Add window channel definition for METEOSAT, GOES
!     03/04/29  L.v.Bremen : Add satellite zenith angle definition for SATOB AMV
!     04/01/14  E. Andersson:Add sonde type. Compute solar elevation.
!     04/12/03  S. Saarinen: Dimension IFEEDBACK increased (0:NFEEDBACK-1 => 0:NFEEDBACK)
!     05/03/23  M. Szyndel: Add MTSAT and FY-2
!     06/04/06  S.Healy: Changes for GPSRO blacklisting
!     06/08/21  S.Healy: use of retrtype for screening rising occs and "non-nominal" data 
!     06/11/10  A.Collard: Add IASI
!     07/03/07  P.Poli: blacklisting for GPSRO at MF uses RETRTYPE
!     07/06/01  H.Hersbach: Add sea-ice fraction
!     07/08/16  V. Guidard: Add IASI (after A. Collard)
!     07/11/14  N.Bormann: Add alternative window channel departure (for AMSU-A)
!     07/11/30  S. SAARINEN: Added IFS-cycle by request of the WAVE-group
!     07/12/11  S. SAARINEN: New abort() function in blacklist --> BLINFO == 8 triggers a controlled abort
!     08/01/08  P. Bauer: Add NSSMI
!     08/02/06  C.Facani: Add radars
!     09/02/25  H.Hersbach: allow blacklisting on ASCAT EARS
!     09/03/09  Q. Lu   : Add FY3A IRAS, MWTS, MWHS and MWRI
!     09/05/21  A.Geer: Allow passive monitoring of all-sky (NSSMI) radiances
!     09/08/28  R. El Kathib : optimisation (inlining of NFLGDSE: keyword=black )
!     10/03/31  A.Fouilloux: Add a new codetype for MERIS
!     10/09/22  A.Geer: All-sky AMSU-A
!     21/03/11  C.Lupu: Add csr_pclear for GEOS
!     11/03/21  J. Hague: YGOM Derived type added
!     11/03/22  N.Bormann: Add ATMS
!     11/02/17  P. Lopez: Allow passive monitoring of ground-based radar rain rates
!     12/10/19  LF. Meunier: Choice of the window channels for ATMS and SSMIS
!     12/11/07  P. Marguinaud fix uninitialized variable
!     11/11/23  C. Lupu: Changes for ASR from Met-9
!     10/10/11  TonyMc     Add CRIS
!  03-Jan-2012  A. Geer: New obstype for all-sky  
!  26-Mar-2012  A. Geer  GOM modernisation
!  25-May-2012  P. Poli: Add source@hdr and collection_identifier@conv
!  08-Feb-2013  E. Di Tomaso, N. Bormann: Add second QC channel for MHS/AMSU-B
!  19-Jul-2013  A. Geer: Tidied SQLs and code to make things slightly less dangerous
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
! -----------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : YRSTA
USE YOMCOCTP , ONLY : NSYNOP, NSATOB, NSTB87, NTEMP, NPILOT, NSATEM, NGTHRB, &
 & NSTRESAT, NLIMB, NGPSRO, NSSMI, NRADAR, NSCATT, NSCAT3, NTCWC, NGBRAD, NRADRR, &
 & NALLSKY, NDRIBU, NAIREP, NPAOB
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES
USE YOMBLINIT, ONLY : NBHEAD   ,NBBODY   ,NBDATA   ,NFEEDBACK
USE YOMCT0   , ONLY : LECMWF
USE YOMVNMB  , ONLY : NVNUMB
USE YOMVAR   , ONLY : LVARBC
USE YOMANA   , ONLY : NANDAT, NANTIM
USE YOMSATS  , ONLY : MXSENSOR, MSENSOR_HIRS, MSENSOR_MSU,&
 & MSENSOR_IRAS,MSENSOR_MWTS,MSENSOR_MWHS,MSENSOR_MWRI, &
 & MSENSOR_AMSUA,MSENSOR_AMSUB ,MSENSOR_SSMIS,MSENSOR_MHS,&
 & MSENSOR_VTPR1, MSENSOR_VTPR2, MSENSOR_AIRS, MSENSOR_IASI, &
 & MSENSOR_METEOSAT,MSENSOR_GOESIMG, &
 & MSENSOR_MSG,MSENSOR_MTSATIMG,MSENSOR_VISSR, &
 & MSENSOR_ATMS, MSENSOR_CRIS
USE YOMDB
USE GOM_MOD   , ONLY : GOM, GOM_GET, GID
USE YOMOBS, ONLY : LSLRW10, LSOE
USE YOMCMBDY, ONLY : NCMABFOC, NCMABFBP
USE YOMSCREE , ONLY : NDFLMX, NDFLMN, NFLLIM
USE YOMDB ! only robody and mdbflg of yomdb_vars.h
USE VARBC_GBRAD, ONLY : LBC_GBRAD
USE VARBC_SETUP, ONLY : L_NOCYCLINGRUN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSET, KLEN
REAL(KIND=JPRB) :: ZDATA(NBDATA)
INTEGER(KIND=JPIM) :: IFEEDBACK(0:NFEEDBACK)

INTEGER(KIND=JPIM) ::  ICDTYP, IBLINFO, &
 & IVCO, IVNM, IFL, IFLAG, IVNM1,&
 & ICHAN,&
 & IOBTYP, IODATE, IOTIME, IPRINT_BODY, &
 & IPRINT_HEAD, IRETRT, IRETRT_TMP, &
 & ILIN, ISQN, ISENSOR, ISYPCD, I_NMDI_BODY, &
 & I_NMDI_HEAD, JBODY, JBODY1, JOBS, JBL, IQR, &
 & IMAPOMM , IMM, IDD, IHH, &
 & IFILL_FBVECTOR_HEAD, IFILL_FBVECTOR_BODY, &
 & ISTATION_IDENTIFIER, ISATELLITE_IDENTIFIER, &
 & ICOLLECTION_IDENTIFIER
INTEGER(KIND=JPIM) :: IWINDOW_CH(0:MXSENSOR)
INTEGER(KIND=JPIM) :: IWINDOW_CH2(0:MXSENSOR) ! Alternative

REAL(KIND=JPRB) :: ZMAJOR, ZMINOR
INTEGER(KIND=JPIM) :: IFS_CYCLE, ICHECK_IFS_CYCLE_ENV_FIRST
CHARACTER(LEN=80) :: CLerrmsg
CHARACTER(LEN=8) ::  CLSTID

REAL(KIND=JPRB) :: ZCCC, ZPPP, ZPPP1,&
 & ZPRL, ZWCD, ZWCD2, ZLATIT, ZLONGI, ZMODOR,&
 & ZMODPS(1), ZSTALT, ZTEMPT, ZSATZA, ZSOE, ZCLC, ZCP, ZPT, ZSONDE_TYPE
REAL(KIND=JPRB) :: Z_PRED_SST, ZVR_CH791, ZVR_CH1285, ZVR_CH1301
REAL(KIND=JPRB) :: ZAZIM, Z_D0, Z_D1, Z_D2, ZCLWP1, ZCLWP2
INTEGER(KIND=JPIM) :: ICMFLG
LOGICAL :: LLGOT, LLGOT2, LRAD, LSAT
REAL(KIND=JPRB) :: ZLSM(1), ZTSKIN(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "diurnal.intfb.h"

#include "abor1.intfb.h"

#include "blackbox.h"
#include "create_statid.h"

#include "fcobs.func.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BLACK',0,ZHOOK_HANDLE)

!        1.       INITIALIZE
!                 ----------

IVNM=-1

!*          1.0   INFORM

IF(KSET == 1)WRITE(NULOUT,'('' *** BLACKLISTING '')')

!*          1.2   ENABLE/DISABLE DEBUG PRINTING

IPRINT_HEAD = 0
IPRINT_BODY = 0

!*          1.3   ENABLE/DISABLE RUNTIME DYNAMIC MISSING DATA IND. TESTS

I_NMDI_HEAD = 0
I_NMDI_BODY = 0

!*          1.4   FILL IFEEDBACK-VECTOR (=1) OR NOT (=0 ; DOESN'T WORK YET)

IFILL_FBVECTOR_HEAD = 1
IFILL_FBVECTOR_BODY = 1

!*          1.5   Identify  window channel, for each sensor

IWINDOW_CH(:)=0
IWINDOW_CH(MSENSOR_HIRS)  = 8
IWINDOW_CH(MSENSOR_SSMIS) = 2
IWINDOW_CH(MSENSOR_MSU)   = 1
IWINDOW_CH(MSENSOR_IRAS)  = 9
IWINDOW_CH(MSENSOR_MWTS)  = 1
IWINDOW_CH(MSENSOR_MWHS)  = 1  ! equivalent to AMSU-B/MHS channel 2 
IWINDOW_CH(MSENSOR_MWRI)  = 1
IWINDOW_CH(MSENSOR_AMSUA) = 4
IWINDOW_CH(MSENSOR_AMSUB) = 2
IWINDOW_CH(MSENSOR_MHS)   = 2
IWINDOW_CH(MSENSOR_VTPR1) = 8
IWINDOW_CH(MSENSOR_VTPR2) = 8
IWINDOW_CH(MSENSOR_AIRS)  = 787
IWINDOW_CH(MSENSOR_IASI)  = 2239
IWINDOW_CH(MSENSOR_CRIS)  = 501 
IWINDOW_CH(MSENSOR_METEOSAT) = 2
IWINDOW_CH(MSENSOR_MSG) = 6
IWINDOW_CH(MSENSOR_MTSATIMG) = 1
IWINDOW_CH(MSENSOR_VISSR) = 1
IWINDOW_CH(MSENSOR_GOESIMG) = 3  ! (IFS/RTTOV-number. channel 4, 10.9um on instrument)
IWINDOW_CH(MSENSOR_ATMS)  = 5

IWINDOW_CH2(:)=0
IWINDOW_CH2(MSENSOR_AMSUA) = 3
IWINDOW_CH2(MSENSOR_SSMIS) = 8
IF (LECMWF) THEN
  IWINDOW_CH2(MSENSOR_ATMS)  = 3
ELSE
  IWINDOW_CH2(MSENSOR_ATMS)  = 17
ENDIF
IWINDOW_CH2(MSENSOR_AMSUB) = 1
IWINDOW_CH2(MSENSOR_MHS)  = 1

!*          1.6   Get IFS-cycle (the IFS_CYCLE -word in blacklist language [CY33R1 onwards])

ICHECK_IFS_CYCLE_ENV_FIRST = 1
CALL CODB_VERSIONS(ZMAJOR, ZMINOR, IFS_CYCLE, ICHECK_IFS_CYCLE_ENV_FIRST)

!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER ALL THE REPORTS IN THE SET
!                 ------------------------------------

REPORT_LOOP: DO JOBS = 1,KLEN

!*          2.1   INITIALIZE INPUT DATA

  ZDATA(:) = RMDI

!*          2.2   FIND OUT OBSERVATION POINTERS AND ETC.

  IMAPOMM = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

!*
!     ------------------------------------------------------------------

!        3.       FILL THE INPUT VECTOR WITH HEADER & MODEL INFORMATION
!                 -----------------------------------------------------

!           3.25  CURRENT ANALYSIS DATE

  ZDATA(25) = NANDAT

!           3.26  CURRENT ANALYSIS TIME

  ZDATA(26) = NANTIM

!           3.38  IFS_CYCLE (e.g. CY33R1.001 would make IFS_CYCLE to be 331001)

  ZDATA(38) = IFS_CYCLE

!           3.1   OBSERVATION TYPE

  IOBTYP = ROBHDR(JOBS,MDBOTP)
  ZDATA( 1) = IOBTYP

!           3.2   STATION ID

  ZDATA( 2) = ROBHDR(JOBS,MDBSID)

!           3.3   CODE TYPE

  ICDTYP = ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
  ZDATA( 3) = ICDTYP

  ! A.Geer: this is dangerous code. Obviously we need a complete new IFS-ODB interface, but in
  ! response to untraceable occasional errors in the screen->decis->blackhat chain of ODb access, in
  ! the short-term I am attempting to standardise the blacklist access to the ODB so that the SQLs
  ! (black*.sql) differ only where absolutely necessary. The logic in terms of access to these
  ! SQLs needs to be consistent through blackhat.F90, black.F90 and ctxinitdb.F90 and the SQLs themselves.

  ! Users of radiance table (clear-sky or all-sky) - this should match the WHERE in black_robhdr_4.sql 
  LRAD = (IOBTYP == NSATEM .AND. ICDTYP == NGTHRB) .OR. (IOBTYP == NALLSKY .AND. ICDTYP == NSSMI)
 
  ! Users of the sat table - to match wheres in black_*_2,3,4,7,8.sql and logic in blackhat.F90
  LSAT = LRAD .OR. IOBTYP == NSATOB .OR. IOBTYP == NSCATT .OR. &
       & (IOBTYP == NSATEM .AND. ICDTYP == NSTRESAT) .OR. IOBTYP == NLIMB   

!           3.4   INSTRUMENT TYPE

  ZDATA( 4) = ROBHDR(JOBS,MDB_INSTTYPE_AT_HDR)

!           3.5   OBSERVATION DATE

  IODATE = ROBHDR(JOBS,MDBDAT)
  ZDATA( 5) = IODATE

!           3.6   OBSERVATION TIME

  IOTIME = ROBHDR(JOBS,MDBETM)
  ZDATA( 6) = IOTIME

!           3.7   LATITUDE (IN DEGREES)

  ZLATIT = ROBHDR(JOBS,MDBLAT)*RDEGREES
  ZDATA( 7) = ZLATIT

!           3.8   LONGITUDE (IN DEGREES)

  ZLONGI = ROBHDR(JOBS,MDBLON)*RDEGREES
  ZDATA( 8) = ZLONGI

!           3.9   STATION ALTITUDE

  ZSTALT = ROBHDR(JOBS,MDBALT)
  ZDATA( 9) = ZSTALT
!*
!             3.9.1   CHECK FOR SYNOP/TEMP/PILOT REPORTS

  IF (LECMWF) THEN
    ! AJGDB this looks very dangerous! In this case, the blacklisting code is not activated 
    ! and unless the dodgy observation has already been rejected, it will go straight into the
    ! assimilation?
    IF(ZSTALT == RMDI) THEN
      IF(IOBTYP == NSYNOP .OR. IOBTYP == NTEMP .OR. IOBTYP == NPILOT) THEN
        CYCLE REPORT_LOOP
      ENDIF
    ENDIF
  ENDIF

!           3.10 RLINE NUMBER         
  IF(LRAD) THEN
    ZDATA(10) = ROBHDR(JOBS,MDB_SCANLINE_AT_RADIANCE)
  ENDIF

!           3.11  RETRIEVAL TYPE (FOR SATOB/TOVS/GPSRO REPORTS)

  IF(IOBTYP == NSATOB) THEN
    IRETRT = ROBHDR(JOBS,MDBSBCMM)
  ELSEIF (IOBTYP == NLIMB .AND. ICDTYP == NGPSRO) THEN  
    IF (LECMWF) THEN
    ! gpsro retrieval type
       IRETRT_TMP = ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR)
    ! default    
       IRETRT = 0
    ! if rising occ set IRETRT=1
       IF (BTEST(IRETRT_TMP,13)) IRETRT=1
    ! "non-nominal" bending angle or phase data        
       IF (BTEST(IRETRT_TMP,11) .OR. BTEST(IRETRT_TMP,12)) IRETRT=2        
    ELSE
       IRETRT = ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR)
    ENDIF
  ELSE 
    IRETRT = NMDI
  ENDIF
  ZDATA(11) = IRETRT

!           3.12  SATOB AMV QUALITY INDICATOR 1,2,3

  IF(IOBTYP == NSATOB .AND. ICDTYP == NSTB87) THEN
    ZDATA(12) = ROBHDR(JOBS,MDB_QI_FC_AT_SATOB)
    ZDATA(13) = ROBHDR(JOBS,MDB_RFF_AT_SATOB)
    ZDATA(14) = ROBHDR(JOBS,MDB_QI_NOFC_AT_SATOB)
  ENDIF

!           3.22  SATELLITE SENSOR INDICATOR 
  ISENSOR   = ROBHDR(JOBS,MDBSSIA)
  ZDATA(22) = ROBHDR(JOBS,MDBSSIA)

!           3.23  FIELD OF VIEW NUMBER         
  IF(LRAD) THEN
    ZDATA(23) = ROBHDR(JOBS,MDB_SCANPOS_AT_RADIANCE)
  ELSEIF(IOBTYP == NSATEM .AND. ICDTYP == NSTRESAT) THEN
    ZDATA(23) = ROBHDR(JOBS,MDBRESATFOV)
  ENDIF

!           3.24   SATELLITE ZENITH ANGLE (IN DEGREES)
  IF(LSAT) THEN
    ZDATA(24) = ROBHDR(JOBS,MDB_ZENITH_AT_SAT)
  ENDIF

!           3.27   SOLAR ELEVATION (IN DEGREES)

  IF(IOBTYP == NSATEM .AND. ICDTYP == NSTRESAT) THEN
    ZSOE = ROBHDR(JOBS,MDBRESATSOE)
  ELSE
    IMM=MOD(IODATE/100,100)
    IDD=MOD(IODATE,100)
    IHH=IOTIME/10000
    CALL DIURNAL(IMM,IDD,IHH,ZLATIT,ZLONGI,ZSOE)
  ENDIF
   IF ((.NOT. LECMWF).AND. (.NOT. LSOE)) THEN
     ZSOE=90._JPRB
   ENDIF
  ZDATA(27) = ZSOE

  IF(IOBTYP == NSATEM .AND. ICDTYP == NSTRESAT) THEN

    ! 3.28   QUALITY OF OZONE RETRIEVAL, REO3
    ! 3.29   Cloud Cover 
    ! 3.30   Cloud Top Pressure
    ! 3.31   PRODUCT TYPE    
    ZDATA(28) = ROBHDR(JOBS,MDBRESATQR)
    ZDATA(29) = ROBHDR(JOBS,MDBRESATCLC)
    ZDATA(30) = ROBHDR(JOBS,MDBRESATCP)
    ZDATA(31) = ROBHDR(JOBS,MDBRESATPT)

  ENDIF

!           3.32   SONDE TYPE

  IF(IOBTYP == NTEMP) THEN
    ZDATA(32) = ROBHDR(JOBS,MDB_SONDE_TYPE_AT_CONV)
  ENDIF

!           3.33   SPECIFIC

  IF (.NOT.LECMWF) THEN
    IF((IOBTYP == NSATEM).AND.(ISENSOR == MSENSOR_AMSUA)) THEN
      ZDATA(33) = RMDI
!*AF 25/10/2010 Changed ROBHDR(JOBS,MDB1BCP3A) by YGOM%YEC(IMAPOMM)%TS (to be checked by MF)
!*AF 25/10/2010      IF ((YGOM%YEC(IMAPOMM)%ECLSMA < 0.1).AND.(ROBHDR(JOBS,MDB1BCP3A) >= 271.45)) THEN
      LLGOT  = GOM_GET(GOM, IMAPOMM, GID%VF_LSM, ZLSM,   LD_NO_MULTIPOINT=.TRUE.)
      LLGOT2 = GOM_GET(GOM, IMAPOMM, GID%RR_T,   ZTSKIN, LD_NO_MULTIPOINT=.TRUE.)
      IF(LLGOT .AND. LLGOT2) THEN
        IF ((ZLSM(1) < 0.1).AND.(ZTSKIN(1) >= 271.45)) THEN
        ZAZIM=ROBHDR(JOBS,MDB_AZIMUTH_AT_SAT)
        Z_D1=0.754 ; Z_D2=-2.265
        ZCLWP1=1E10_JPRB ; ZCLWP2=1E10_JPRB
        DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
          IF (ROBODY(JBODY,MDBPPP) == 1) ZCLWP1=ROBODY(JBODY,MDBVAR)
          IF (ROBODY(JBODY,MDBPPP) == 2) ZCLWP2=ROBODY(JBODY,MDBVAR)
        ENDDO
        IF ((ZCLWP1 < 285).AND.(ZCLWP2 < 285)) THEN
          Z_D0= 8.240 - (2.622 - 1.846*COS(ZAZIM))*COS(ZAZIM)
          ZDATA(33) = COS(ZAZIM)*(Z_D0 + Z_D1*LOG(285.0-ZCLWP1) + Z_D2*LOG(285.0-ZCLWP2))
        ENDIF
      ENDIF
      ELSE
        CALL ABOR1('GOM does not contain VF_LSM or RR_T')
      ENDIF
    ELSEIF ((IOBTYP == NSATEM).AND.((ISENSOR == MSENSOR_AIRS).OR.&
            &(ISENSOR == MSENSOR_IASI).OR.(ISENSOR == MSENSOR_CRIS))) THEN
      IF (L_NOCYCLINGRUN) THEN
        ZDATA(33) = -1.
      ELSE
        ZDATA(33) = 1.
      ENDIF
      ZVR_CH791=1E99_JPRB
      ZVR_CH1285=1E99_JPRB
      ZVR_CH1285=1E99_JPRB
      ZVR_CH1301=1E99_JPRB
      LLGOT = GOM_GET(GOM, IMAPOMM, GID%RR_T, ZTSKIN, LD_NO_MULTIPOINT=.TRUE.)
      IF(LLGOT) THEN
        CALL ABOR1('Anyone using this code? Someone changed it at 40r1 and now Z_PRED_SST is uninitialised. A.Geer 18/2/2014')
        ZDATA(33) = ZTSKIN(1) - Z_PRED_SST
      ELSE
        CALL ABOR1('GOM does not contain RR_T')
      ENDIF
    ENDIF
  ENDIF
!           10m winds rejections
  IF ((.NOT.LECMWF).AND.(IOBTYP == NSYNOP)) THEN
      IF (LSLRW10) THEN
        ZDATA(33) = 1.0_JPRB
      ELSE
        ZDATA(33) = 0.0_JPRB
      ENDIF
  ENDIF


  IF(IOBTYP == NSATEM .AND. ICDTYP == NSTRESAT) THEN

    ! 3.39  RETRIEVAL SOURCE
    ! 3.40  SURFACE TYPE INDICATOR
    ZDATA(39) = ROBHDR(JOBS,MDB_RETRSOURCE_AT_RESAT)
    ZDATA(40) = ROBHDR(JOBS,MDBAERSTF)

  ELSEIF(LRAD) THEN

    ! 3.40  SURFACE TYPE INDICATOR (given for a few microwave imagers)
    ZDATA(40) = ROBHDR(JOBS,MDB_TYPESURF_AT_RADIANCE) 

  ENDIF

!           3.41  SOLAR ZENITH ANGLE (IN DEGREES)

  IF(LSAT) THEN
    ZDATA(41) = ROBHDR(JOBS,MDB_SOLAR_ZENITH_AT_SAT)
  ENDIF

!           3.42   REPORT TYPE

  ZDATA(42) = ROBHDR(JOBS,MDB_REPORTYPE_AT_HDR)

!           3.43   SOLAR HOUR 

  ZDATA(43) = RMDI

!           3.44   STATION IDENTIFIER

  ISTATION_IDENTIFIER = NMDI
  IF (IOBTYP == NTEMP) THEN
    CLSTID = TRANSFER(ROBHDR(JOBS,MDBSID), CLSTID)
    call create_statid(CLSTID, ISTATION_IDENTIFIER)
  ENDIF
  ZDATA(44) = ISTATION_IDENTIFIER

!           3.45  SATELLITE IDENTIFIER

  IF (LSAT) THEN
    ZDATA(45) = ROBHDR(JOBS, MDB_SATID_AT_SAT)
  ENDIF

!           3.46-3.50 CLOUD AMOUNT (low, middle, high) used by MSG only

  IF(LRAD) THEN
    ZDATA(46)=ROBHDR(JOBS, MDB_ASR_PCLEAR)
    ZDATA(47)=ROBHDR(JOBS, MDB_ASR_PCLOUDY)
    ZDATA(48)=ROBHDR(JOBS, MDB_ASR_PCLOUDY_LOW)
    ZDATA(49)=ROBHDR(JOBS, MDB_ASR_PCLOUDY_MIDDLE)
    ZDATA(50)=ROBHDR(JOBS, MDB_ASR_PCLOUDY_HIGH)
  ENDIF

!           3.51  SOURCE AT HDR

  ZDATA(51) = ROBHDR(JOBS,MDB_SOURCE_AT_HDR)

!           3.52  COLLECTION IDENTIFIER AT CONV

  ICOLLECTION_IDENTIFIER = NMDI
  IF (IOBTYP == NSYNOP .OR. IOBTYP == NTEMP .OR. IOBTYP == NPILOT &
   & .OR. IOBTYP == NAIREP .OR. IOBTYP == NDRIBU .OR. IOBTYP == NPAOB) THEN
    ICOLLECTION_IDENTIFIER = ROBHDR(JOBS, MDB_CID_AT_CONV)
  ENDIF
  ZDATA(52) = ICOLLECTION_IDENTIFIER

!           3.15  MODEL OROGRAPHY

  ZMODOR = ROBHDR(JOBS,MDB_OROGRAPHY)
  ZDATA(15) = ZMODOR

!           3.16  LAND/SEA MASK (INTEGER)
!           3.17  LAND/SEA MASK (REAL)

  LLGOT = GOM_GET(GOM, IMAPOMM, GID%VF_LSM, ZDATA(17:17), LD_NO_MULTIPOINT=.TRUE.)
  IF(LLGOT) THEN
    ZDATA(16) = NINT(ZDATA(17))
  ELSE
    CALL ABOR1('GOM does not contain VF_LSM')
  ENDIF

!           3.18  MODEL SURFACE PRESSURE (IN HECTOPASCALS)

  LLGOT = GOM_GET(GOM, IMAPOMM, GID%SP, ZMODPS, LD_NO_MULTIPOINT=.TRUE.)
  IF(LLGOT) THEN
    ZDATA(18) = EXP(ZMODPS(1))*0.01_JPRB
  ELSE
    CALL ABOR1('GOM does not contain SP')
  ENDIF

!           3.19  MODEL SURFACE TEMPERATURE
  LLGOT = GOM_GET(GOM, IMAPOMM, GID%RR_T, ZDATA(19:19), LD_NO_MULTIPOINT=.TRUE.)
  IF(.NOT.LLGOT) THEN
    CALL ABOR1('GOM does not contain RR_T')
  ENDIF
!           3.20  MODEL 2 METRE TEMPERATURE

  ZDATA(20) = RMDI

!           3.21  MODEL TOP LEVEL PRESSURE (IN HECTOPASCALS)

  ZDATA(21) = 0.01_JPRB*YRSTA%STPRE(1)

!           3.22  MODEL SEA ICE FRACTION (FROM 0 TO 1)
  LLGOT = GOM_GET(GOM, IMAPOMM, GID%VF_CI, ZDATA(34:34), LD_NO_MULTIPOINT=.TRUE.)
  IF(LECMWF .AND. .NOT.LLGOT) THEN
    CALL ABOR1('GOM does not contain VF_CI')
  ENDIF
!           3.23  GENERATING CENTRE

  IF(LSAT) THEN      ! ASCAT
    ZDATA(35) = ROBHDR(JOBS,MDB_GEN_CENTRE_AT_SAT)
    ZDATA(36) = ROBHDR(JOBS,MDB_GEN_SUBCENTRE_AT_SAT)
    ZDATA(37) = ROBHDR(JOBS,MDB_DATASTREAM_AT_SAT)
  ENDIF

!*          3.24  PERFORM BLACKLISTING FOR OBSERVATION HEADER

  CALL BLACKBOX(NULOUT,1,IPRINT_HEAD,&
   & I_NMDI_HEAD, IFILL_FBVECTOR_HEAD,&
   & IBLINFO,ZCCC,IFEEDBACK,NFEEDBACK,&
   & ZDATA,NBHEAD)  

!           3.25  CHANGE REPORT STATUS, TO BLACKLISTED
!                 IBLINFO == 8 triggers abort

!           3.26.0 PASSIVE MODE FOR VARIATIONAL BIAS CORRECTION, MODIFY 
!                OBSERVATION ERROR
!                IBLINFO == 3 is used to set the STATUS to PASSIVE.

1000 FORMAT('***ERROR: BLACKLIST-TRIGGERED ABORT. CHECK BLACKLIST CONDITIONS NEAR LINE#',I6)

  IF (IBLINFO == 8) THEN

    WRITE(CLerrmsg,1000) IFEEDBACK(0) 
    WRITE(NULOUT,'(1X,A)') trim(CLerrmsg)
    WRITE(NULERR,'(1X,A)') trim(CLerrmsg)
    CALL ABOR1(trim(CLerrmsg))
    
  ELSEIF( LVARBC .AND. IBLINFO == 3 .AND. &
   & (((IOBTYP == NSATEM .OR. IOBTYP == NALLSKY) .AND. &
   &  (ICDTYP == NGTHRB .OR. ICDTYP == NSSMI .OR. ICDTYP == NTCWC)) .OR. &
   &  (LBC_GBRAD .AND. IOBTYP == NGBRAD .AND.  ICDTYP == NRADRR)) ) THEN

    ROBHDR(JOBS,MDBRST) = ZCHSTAT_PASSIVE(ROBHDR(JOBS,MDBRST))

  ELSEIF( IBLINFO /= 0 )THEN

!           3.26.1 SET BLACKLIST FLAG IN STATUS WORD
!                  not anymore because it does not go well
!                  with feedback; new solution needed


    ROBHDR(JOBS,MDBRST) = ZCHSTAT_BLACKLST(ROBHDR(JOBS,MDBRST))

    ! Blacklist for atmospheric analysis, but not emissivity atlas
    ! by setting status to use_emiskf_only (but not active)
    IF( IBLINFO == 4 .AND. &
   & IOBTYP == NSATEM .AND. ICDTYP == NGTHRB .AND. IVNM == NVNUMB(50)) THEN
      ROBHDR(JOBS,MDBRST) = ZCHSTAT_USE_EMISKF_ONLY(ROBHDR(JOBS,MDBRST))
    ENDIF
!           3.26.2 SET HEADER (REPORT) BLACKLIST FLAGS

    IF (IFILL_FBVECTOR_HEAD > 0) THEN
      DO JBL=1,MIN(NBHEAD,32)
        IF (IFEEDBACK(JBL) /= 0) THEN
          ROBHDR(JOBS,MDBRBLE) = ZCHEV1(ROBHDR(JOBS,MDBRBLE),JBL)
        ENDIF
      ENDDO
    ENDIF
    
!           3.26.3 ALSO CHANGE DATUM STATUS, TO BLACKLISTED

    DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ROBODY(JBODY,MDBDSTA) = ZCHSTAT_BLACKLST(ROBODY(JBODY,MDBDSTA))
    ENDDO

    CYCLE REPORT_LOOP
  ENDIF
!*
!     ------------------------------------------------------------------

!        4.       LOOP OVER ALL VARIABLES IN THE REPORT
!                 -------------------------------------

!*          4.1   Find window channel departure.

  IF(LRAD .AND. ISENSOR >= 0 .AND. ISENSOR <= MXSENSOR) THEN
    ZWCD  = 1000000.0_JPRB
    ZWCD2 = 1000000.0_JPRB
    DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      IF(ROBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
        ICHAN = ROBODY(JBODY,MDBPPP)
        IF(ICHAN == IWINDOW_CH(ISENSOR))  ZWCD = ROBODY(JBODY,MDBOMF)
        IF(ICHAN == IWINDOW_CH2(ISENSOR)) ZWCD2 = ROBODY(JBODY,MDBOMF)
      ENDIF
    ENDDO
  ELSE
    ZWCD  = RMDI
    ZWCD2 = RMDI
  ENDIF


!*          4.2   START LOOP

  DATUM_LOOP: DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
    ISQN = ROBODY(JBODY,MDBESQN)
!*
!     ------------------------------------------------------------------

!        5.       FILL THE INPUT VECTOR WITH BODY ENTRY INFORMATION
!                 -------------------------------------------------

!           5.1   VARIABLE NAME

    IVNM = ROBODY(JBODY,MDBVNM)
    ZDATA(NBHEAD+ 1) = IVNM

!           5.2   TYPE OF VERTICAL COORDINATE

    IVCO = ROBODY(JBODY,MDBVCO)
    ZDATA(NBHEAD+ 2) = IVCO

!           5.3   PRESSURE (IN HECTOPASCALS/METRES)

    ZPPP = ROBODY(JBODY,MDBPPP)
    IF(IVCO == 1) THEN
      ZDATA(NBHEAD+ 3) = 0.01_JPRB*ZPPP
    ELSEIF(IVCO == 2) THEN
      ZDATA(NBHEAD+ 3) = ZPPP/RG
    ELSEIF(IVCO == 6 .AND. IOBTYP==NLIMB) THEN
! For GPSRO impact parameter -> impact height (m)
      ZDATA(NBHEAD+ 3) = ZPPP-ROBHDR(JOBS,MDB_RADCURV)
    ELSE
      ZDATA(NBHEAD+ 3) = ZPPP
    ENDIF

!           5.4   REFERENCE LEVEL PRESSURE (IN HECTOPASCALS/METRES)

    ZPRL = ROBODY(JBODY,MDBPRL)
    IF(IVCO == 1) ZPRL = 0.01_JPRB*ZPRL
    IF(IVCO == 2) THEN
      IF(ZPRL /= 0 .AND. IOBTYP /= NLIMB .AND. ICDTYP /= NGPSRO) ZPRL = ZPRL/RG
    ENDIF
    ZDATA(NBHEAD+ 4) = ZPRL

!           5.5   SYNOP PRESSURE CODE
    IF(IOBTYP == NSYNOP) THEN
      ISYPCD = ROBODY(JBODY,MDB_PPCODE_AT_CONV_BODY)
    ELSE
      ISYPCD = NMDI
    ENDIF
    ZDATA(NBHEAD+ 5) = ISYPCD

!           5.6   OBSERVED VALUE

    ZDATA(NBHEAD+ 6) = ROBODY(JBODY,MDBVAR)

!           5.7   FIRST GUESS DEPARTURE

    ZDATA(NBHEAD+ 7) = ROBODY(JBODY,MDBOMF)

!           5.8   FINAL OBSERVATION ERROR

    ZDATA(NBHEAD+ 8) = ROBODY(JBODY,MDBFOE)

!           5.9   FIRST GUESS ERROR

    ZDATA(NBHEAD+ 9) = ROBODY(JBODY,MDBFGE)

!           5.10  WINDOW CHANNEL FG DEPARTURE (1C ONLY)

    ZDATA(NBHEAD+10) = ZWCD
    ZDATA(NBHEAD+13) = ZWCD2

!           5.11  FOR R/S, PASS OBSERVED TEMPERATURE

    ZTEMPT = RMDI
    IF(IOBTYP == NTEMP) THEN
      DATUM_LOOPT: DO JBODY1 = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        ZPPP1 = ROBODY(JBODY1,MDBPPP)
        IVNM1 = ROBODY(JBODY1,MDBVNM)
        IF(ZPPP1 == ZPPP .AND. &
         & (IVNM1 == NVNUMB(8) .OR. IVNM1 == NVNUMB(10)) ) &
         & ZTEMPT = ROBODY(JBODY1,MDBVAR)  
      ENDDO DATUM_LOOPT
    ENDIF
    ZDATA(NBHEAD+11) = ZTEMPT

!           5.12  RADAR ELEVATION

    IF(IOBTYP == NRADAR) THEN
        ZDATA(NBHEAD+12) = ROBODY(JBODY,MDB_ELEVATION_AT_RADAR_BODY)
    ENDIF

!           5.13  TRIP LEVEL FOR AIRS CHANNEL SENSITIVITY TO SURFACE
!           5.13b  CSR_PCLEAR

    IF(LRAD) THEN
      ZDATA(NBHEAD+14) = ROBODY(JBODY, MDB_TAUSFC)
      ZDATA(NBHEAD+15) = ROBODY(JBODY, MDB_CSR_PCLEAR)
    ENDIF

!*          5.14  PERFORM BLACKLISTING FOR OBSERVATION BODY ENTRY

    CALL BLACKBOX(NULOUT,2,IPRINT_BODY,&
     & I_NMDI_BODY, IFILL_FBVECTOR_BODY,&
     & IBLINFO,ZCCC,IFEEDBACK,NFEEDBACK,&
     & ZDATA,NBHEAD+NBBODY)  

!           5.15  FEEDBACK BLACKLIST INFORMATION OF THE BODY ENTRY
!                 IBLINFO = 1-monthly, 2-constant, 3-experimental, 4-whitelist, 5-use_emiskf_only
!                 IBLINFO == 8 triggers abort

    IF (IBLINFO == 8) THEN

      WRITE(CLerrmsg,1000) IFEEDBACK(0) 
      WRITE(NULOUT,'(1X,A)') trim(CLerrmsg)
      WRITE(NULERR,'(1X,A)') trim(CLerrmsg)
      CALL ABOR1(trim(CLerrmsg))

    ELSEIF( LVARBC .AND. IBLINFO == 3 .AND. &
      &     ((((IOBTYP == NSATEM .AND. ICDTYP == NGTHRB) .OR. &
      &      (IOBTYP == NALLSKY .AND. ICDTYP == NSSMI)) .AND. IVNM == NVNUMB(50)) .OR. &
      &     (LBC_GBRAD .AND. IOBTYP == NGBRAD .AND. ICDTYP == NRADRR .AND. &
      &      IVNM == NVNUMB(100))) ) THEN
!              5.15.1  VARIATIONAL BIAS CORRECTION
!                IBLINFO == 3 is used to set the STATUS to PASSIVE.

      ROBODY(JBODY,MDBDSTA) = ZCHSTAT_PASSIVE(ROBODY(JBODY,MDBDSTA))

    ELSEIF(IBLINFO /= 0) THEN

      ROBODY(JBODY,MDBDSTA) = ZCHSTAT_BLACKLST(ROBODY(JBODY,MDBDSTA))

      ! Blacklist for atmospheric analysis, but not emissivity atlas
      ! by setting status to use_emiskf_only (but not active)
      IF( IBLINFO == 4 .AND. &
     & IOBTYP == NSATEM .AND. ICDTYP == NGTHRB .AND. IVNM == NVNUMB(50)) THEN
        ROBODY(JBODY,MDBDSTA) = ZCHSTAT_USE_EMISKF_ONLY(ROBODY(JBODY,MDBDSTA))
      ENDIF

!              5.15.2 SET BODY BLACKLIST FLAGS
      IF (IFILL_FBVECTOR_BODY > 0) THEN
        DO JBL=1,MIN(NBBODY,32)
          IF (IFEEDBACK(NBHEAD+JBL) /= 0) THEN
            ROBODY(JBODY,MDBDBLE) = ZCHEV1(ROBODY(JBODY,MDBDBLE),JBL)
          ENDIF
        ENDDO
      ENDIF

!              5.15.3  SET FLAG
      IFL = 0
      IF(ZCCC /= 0) IFL = AINT(ZCCC/0.25_JPRB)
      IFLAG = MAX(MIN(IFL,NFLLIM(3)),NFLLIM(0))
!      Inlining of NFLGDSE : set datum flag
!      Initialize ad test the flag value before inserting
      ICMFLG=ROBODY(JBODY,MDBFLG)
      IF(IFLAG < NDFLMN .OR. IFLAG > NDFLMX) THEN
        WRITE(NULERR,'('' *** DATUM FLAG OUT OF RANGE '')')
        WRITE(NULERR,'(''     - flag value '',I4)') IFLAG
        WRITE(NULERR,'(''     - min.limit  '',I4)') NDFLMN
        WRITE(NULERR,'(''     - max.limit  '',I4)') NDFLMX
        CALL ABOR1('BLACK: DATUM FLAG OUT OF RANGE')
      ENDIF 
      CALL MVBITS(IFLAG,0,NCMABFOC,ICMFLG,NCMABFBP)
!      Update the datum flag word
      ROBODY(JBODY,MDBFLG)=ICMFLG  
    ENDIF
!*
!     ------------------------------------------------------------------

!        6.       CLOSE THE LOOP OVER THE ...
!                 ---------------------------

!           6.1   ... DATUM

  ENDDO DATUM_LOOP

!           6.1   ... REPORT

ENDDO REPORT_LOOP
!*
!     ------------------------------------------------------------------

!        7.       RETURN
!                 ------
IF (LHOOK) CALL DR_HOOK('BLACK',1,ZHOOK_HANDLE)
END SUBROUTINE BLACK
