SUBROUTINE SURAD

!**** *SURAD  - Set up all the logistic for TOVS/SATEM cost function
!****           computation in the 3D VAR.

!     Purpose.
!     -------
!           Prepare the logistic parameters needed:
!     (1) For the radiative transfer model used in the computation of
!     TOVS radiances, and its adjoint;
!     (2) For the cost function computation in the radiance space:
!     these are basically the std deviations and correlation describing
!     the statistical structure of radiance errors.
!     (3) Same for SATEM thickness and PWC

!**   Interface.
!**   ---------
!**   *CALL* * SURAD *
!**         The module YOMSATS is an implicit output of SURAD because
!**         it contains all these logical parameters, which are needed
!**         in the observation operators for clear radiances (routines
!**         TOVCLR, RADTR and below..., and for thicknesses and PWC in
!**         routine SATEM.

!     Externals.
!     ----------

!     Author: Jean Pailleux
!     Date  : 91-01-10

!     Modifications
!     -------------
!     Jan Haseler    : 01-05-15 Real MDI for ERA40 satob method
!     Erik Andersson : 01-09-21 Allow RT-calculations for SATOBs
!     Antje Dethof   : 02-07-03 Add ozone sensors for MLS and ENVISAT
!     Antje Dethof   : 03-04-28 Tidy up JO-table entry for ozone data
!     G Kelly        : 03-11-23 rttov 8                                  
!     Dick Dee       : 03-10-22 Support variational bias correction
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     P.Burton       : 29-09-04 LVARBC cleanup
!     A. Benedetti   : 2005-Mar-22 Add MODIS sensors for aerosol optical depth 
!     V. C. Bechtold : 30-09-05 Add NOAA-18 and ozone seviri sensor from METEOSAT-8 (msg)
!     Antje Dethof   : 20-02_2006 For reo3 data: use satid, codetype, sensor
!                                 and retrype info to get a unique list.
!                                 Data with averaging kernel info sorted into
!                                 seperate set.
!     T. Auligne     : 10-01-07 No reading of old bias files if running VarBC 
!     Rossana Dragani: 200701   Add OMI on AURA
!     Dick Dee       : 24-10-07 Remove VarBC related code
!     Rossana Dragani: 200803   Update MLS on AURA to comply with the WMO definitions
!     Peter Bauer    : 200712   Add MERIS on ENVISAT
!     V. Guidard     : 23-02-07 Add IASI
!     Y.Tremolet    29-May-2008 Print Jo table by bins
!     N Bormann      : 081002 - Attempt to remove awful hardcoding of 
!                               max channel numbers in rtsetup
!     R. El Kathib   : 28-08-09 Optimization.
!     A Fouilloux    :23/03/2010 Add a new codetype for meris (NTCWC)
!     A Geer         :29/11/2010 Event and status summary in costfunction table
!     N Bormann      : 08-03-11 Introduce ntoplevels (see rttov_ec)
!     N Bormann      : 01-07011 Remove RT-subtype, simplify getsatid handling
!     Tony Mc        : 11-10-11 Add CRIS
!     A. Geer        : 03-Jan-2012  New obstype for all-sky satellite radiances
!     R Eresmaa      : 11-02-13 Add IASI-collocated AVHRR
!     H. Lawrence    : 12-Feb-2014 Adjust skin temperature error over seaice following bugfix
!     C. Lupu        : 19-Nov-2014 Updates to sensors and platform lists from rttov_consts    
!     H. Lawrence    : 11-Feb-2015 Added a section to read clearsky amsua observation errors from files 
!     S Migliorini   : 04-11-13 Add IASI all-sky channel mask
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMDIMO  , ONLY : NMXTCH   ,NMXTCHU
USE YOMCT0   , ONLY : LSCREEN, LECMWF
USE YOMVAR   , ONLY : LBGOBS
USE YOMSATS  , ONLY : NVALCHAN, LRTSETUP, SATGRP_TABLE, NSATGRP,&
 & TVTSBGE_LAND, TVTSBGE_SEA, TVTSBGE_ICE, MSENSOR_CHANCOUNT, &
 & M__NumAIRSChans, M__NumIASIChans, M__NumCRISChans, &
 & AIRSCHAN, IASICHAN, CRISCHAN, AIRSCHAN_BACK, IASICHAN_BACK, LALLSKY_IASI_BACK, LIASICHAN, CRISCHAN_BACK
USE RTTOV_CONST, ONLY : INST_ID_HIRS, INST_ID_MSU, INST_ID_SSU, INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_SSMI, &
 & INST_ID_AIRS, INST_ID_IASI, INST_ID_CRIS, INST_ID_AVHRR, NINST, INST_NAME, PLATFORM_NAME
USE YOMDB
USE YOMCOSJO , ONLY : JOT      ,NJOTTSZ  ,NJOTISZ
USE YOMCOCTP , ONLY : NSATEM   ,CCMOOTP  ,NGTHRB   ,NSTRESAT   ,NSSMI   , NTCWC, NALLSKY
USE YOMANCS, ONLY  : NMDI
USE YOEPHY   , ONLY : YREPHY
USE SATS_MIX , ONLY : LRTCALC_HRETR,LCLD_RTCALC_ASSIM,LCLD_RTCALC_SCREEN
USE MW_CLEARSKY_OBERROR_MOD,ONLY: MW_CLEARSKY_OBERROR_INIT

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IRET,INFO(1),ICDTYP,ICDTYP_LAST,IL
INTEGER(KIND=JPIM) :: ISENSOR,ICH,JCH,ICH_COUNT
INTEGER(KIND=JPIM) :: ISERIES   ! Satellite series number
INTEGER(KIND=JPIM), ALLOCATABLE :: ISATIDLIST(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISERIESIDS(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISATNOS(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISAT(:,:)
LOGICAL :: LLABORT
INTEGER(KIND=JPIM) :: I,ILEN,ISATID,IU,ISRCHEQ,IX,J,IS,ISATGRP_DIM

EXTERNAL ISRCHEQ

REAL(KIND=JPRB) :: ZINFO(1)
INTEGER(KIND=JPIM), PARAMETER :: JPNWMO=18
INTEGER(KIND=JPIM) :: ISATWMO(JPNWMO,2)
INTEGER(KIND=JPIM), PARAMETER :: JPNBGE_GRPS=6
INTEGER(KIND=JPIM), PARAMETER :: JPBGISATID(JPNBGE_GRPS)=(/ 206,206,206,209,209,246/)
INTEGER(KIND=JPIM) :: JPBGSENSOR(JPNBGE_GRPS)

! variables for amsu-a observation error initialisation
INTEGER(KIND=JPIM) :: JAMSUA, IN_AMSUA
INTEGER(KIND=JPIM), ALLOCATABLE :: ISERIES_AMSUA(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IRTID_AMSUA(:)

! For Collocated Sensors
INTEGER(KIND=JPIM), PARAMETER :: JPNCOL=2
INTEGER(KIND=JPIM), PARAMETER :: JPCOLSATID(JPNCOL)=(/ 4,3/)
INTEGER(KIND=JPIM) :: INDEX_COLLOCATED(JPNCOL)  ! Indices for manually added sensors
LOGICAL:: LLCOLLOCATED_INFO=.FALSE. ! By default do not have IASI and associated collocated imager information

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "surad_jot.intfb.h"
#include "aerlid_setup.intfb.h"
#include "getsatid.intfb.h"
#include "rtsetup.intfb.h"
#include "smos_obsop_setup.intfb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('SURAD',0,ZHOOK_HANDLE)
ASSOCIATE(LESMOS=>YREPHY%LESMOS)

IU = NULOUT

ISATWMO(:,1)=(/702,703,704,705,708,706,707,200,201,202,203,204,205,206,207,208,209,223/)
ISATWMO(:,2)=(/  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 14, 15, 16, 17,18,19/)
JPBGSENSOR(:)=(/ INST_ID_HIRS,INST_ID_MSU,INST_ID_SSU,INST_ID_AMSUA,INST_ID_AMSUB,INST_ID_SSMI/)

!     ------------------------------------------------------------------

!*       1. SET UP LOGISTIC PARAMETRES FOR TOVS RAD COMPUTATIONS.
!           -----------------------------------------------------
!     Background errors for Ts retrieval at TOVS points,
!     used when having TOVS Ts as part of control variable.
TVTSBGE_LAND(:)=5.0_JPRB         ! 1D-Var used 4.5 K
TVTSBGE_SEA(:) =1.0_JPRB         ! 1.64 was used in 1D-Var
IF (LECMWF) THEN
  TVTSBGE_ICE(:) =7.5_JPRB         ! 1D-Var used 4.5 K
ELSE
  TVTSBGE_ICE(:) =5.0_JPRB         ! 1D-Var used 4.5 K
ENDIF

!*    1.1 Call of GETSATID which is the routine setting up the
!*        satellite series, id's and subtypes which are in CMA
!*        Variables stored in ifs/module/YOMSATS

IRET = 0
NSATGRP=0
JOT(NSATEM)%size=0
JOT(NALLSKY)%size=0

!     1.1.1 ODB is asked to deliver a unique list of
!           satid, codetype, sensor, and retrtype for obstype=satem.

CALL GSTATS(1784,0)
CALL GETDB('GETSATID', 0, IRET, INFO, 0, ZINFO,0,&
 & -1, -1, -1, -1, -1, -1)  
CALL GSTATS(1784,1)

!     1.1.2 The ROBSU-array may contain duplicates; one per PE
!           The duplicates are removed in this loop.
ILEN=0
IF(IRET > 0) THEN
  ILEN=1
  ICDTYP_LAST=ROBSU(ILEN,MDB_CODETYPE_AT_HDR)
ENDIF
DO J=2,IRET
  ICDTYP=ROBSU(J,MDB_CODETYPE_AT_HDR)
  IF (ICDTYP == NSTRESAT ) THEN
    IF(ROBSU(J,MDB_SATID_AT_SAT) /= ROBSU(ILEN,MDB_SATID_AT_SAT) .OR. &
       & ICDTYP                  /= ICDTYP_LAST .OR. &
       & ROBSU(J,MDBSSIA)        /= ROBSU(ILEN,MDBSSIA) .OR. &
       & ROBSU(J,MDB_RETRTYPE_AT_HDR) /= ROBSU(ILEN,MDB_RETRTYPE_AT_HDR)) THEN
      ILEN=ILEN+1
      ROBSU(ILEN,MDB_SATID_AT_SAT)=ROBSU(J,MDB_SATID_AT_SAT)
      ROBSU(ILEN,MDB_RETRTYPE_AT_HDR)    =ROBSU(J,MDB_RETRTYPE_AT_HDR)
      ROBSU(ILEN,MDB_CODETYPE_AT_HDR)    =ROBSU(J,MDB_CODETYPE_AT_HDR)
      ROBSU(ILEN,MDBSSIA)         =ROBSU(J,MDBSSIA)
      ICDTYP_LAST                 =ROBSU(ilen,MDB_CODETYPE_AT_HDR)
    ENDIF
  ELSE
    IF(ROBSU(J,MDB_SATID_AT_SAT) /= ROBSU(ILEN,MDB_SATID_AT_SAT) .OR. &
       & ICDTYP                    /= ICDTYP_LAST .OR. &
       & ROBSU(J,MDBSSIA)          /= ROBSU(ILEN,MDBSSIA) ) THEN
      ILEN=ILEN+1
      ROBSU(ILEN,MDB_SATID_AT_SAT)=ROBSU(J,MDB_SATID_AT_SAT)
      ROBSU(ILEN,MDB_CODETYPE_AT_HDR)    =ROBSU(J,MDB_CODETYPE_AT_HDR)
      ROBSU(ILEN,MDBSSIA)         =ROBSU(J,MDBSSIA)
      ICDTYP_LAST                 =ROBSU(ilen,MDB_CODETYPE_AT_HDR)
      IF (ROBSU(ILEN,MDBSSIA)==INST_ID_IASI .AND. LECMWF) LLCOLLOCATED_INFO = .TRUE.
    ENDIF
  ENDIF
ENDDO

NSATGRP=ILEN

WRITE(IU,*)'SURAD: NSATGRP=',NSATGRP
IF (NSATGRP > 99) THEN
  WRITE(NULERR,*)'***PROGRAMMING ERROR IN SURAD: NSATGRP > 99'
  CALL ABORTDB('SURAD','NSATGRP > 99',NSATGRP)
ENDIF

IF(LBGOBS) THEN
  ISATGRP_DIM=NSATGRP+JPNBGE_GRPS
ELSE
  ISATGRP_DIM=NSATGRP
ENDIF
IF (LLCOLLOCATED_INFO) ISATGRP_DIM = ISATGRP_DIM + JPNCOL 

ILEN=MAX(ISATGRP_DIM,1)
ALLOCATE(ISATIDLIST(ILEN))
ALLOCATE(ISERIESIDS(ILEN))
ALLOCATE(ISATNOS(ILEN))
ISATIDLIST(:)=-9

ALLOCATE(SATGRP_TABLE(ISATGRP_DIM))

LLABORT = .FALSE.
LRTSETUP = .FALSE.

INDEX_COLLOCATED(1) = NSATGRP+1
INDEX_COLLOCATED(2) = NSATGRP+2

do j=1,ISATGRP_DIM
  IF (LLCOLLOCATED_INFO) THEN
    IF( LBGOBS .and. (j > NSATGRP+JPNCOL) ) THEN
     ISATID=JPBGISATID(j-NSATGRP-JPNCOL )
     ICDTYP=NGTHRB
     ISENSOR=JPBGSENSOR(j-NSATGRP-JPNCOL )
    ELSEIF (j > NSATGRP) THEN
      ISATID=JPCOLSATID(j-NSATGRP)
      ICDTYP=210
      ISENSOR=INST_ID_AVHRR
    ELSE
     ISATID=ROBSU(j,MDB_SATID_AT_SAT)
     ICDTYP=ROBSU(j,MDB_CODETYPE_AT_HDR)
     ISENSOR=ROBSU(j,MDBSSIA)
    ENDIF
  ELSE
    IF( LBGOBS .and. (j > NSATGRP) ) THEN
      ISATID=JPBGISATID(j-NSATGRP )
      ICDTYP=NGTHRB
      ISENSOR=JPBGSENSOR(j-NSATGRP )
    ELSE
      ISATID=ROBSU(j,MDB_SATID_AT_SAT)
      ICDTYP=ROBSU(j,MDB_CODETYPE_AT_HDR)
      ISENSOR=ROBSU(j,MDBSSIA)
    ENDIF
  ENDIF
  ! ISATIDLIST contains only satellite IDs with RT calculations
  IF( ICDTYP == NGTHRB .OR. ICDTYP == NSSMI )THEN
    ISATIDLIST(j)=ISATID
    LRTSETUP = .TRUE.
  ENDIF
  IF (ICDTYP == NSTRESAT) THEN
    SATGRP_TABLE(J)%retrtype = ROBSU(j,MDB_RETRTYPE_AT_HDR)
   WRITE(IU,*) ' SATID LIST: ',j,ISATID,ICDTYP,ISENSOR,&
     & SATGRP_TABLE(J)%retrtype
  ELSE
    SATGRP_TABLE(J)%retrtype   = -9    
    WRITE(IU,*) ' SATID LIST: ',j,ISATID,ICDTYP,ISENSOR
  ENDIF

  SATGRP_TABLE(J)%bufrid   = ISATID
  SATGRP_TABLE(J)%codetype = ICDTYP
  SATGRP_TABLE(J)%sensor   = ISENSOR
  SATGRP_TABLE(J)%satgroup = j

  SATGRP_TABLE(J)%rtid         = -9
  SATGRP_TABLE(J)%rtseries     = -9
  SATGRP_TABLE(J)%nrtchannels  = -9
  SATGRP_TABLE(J)%ntoplevels   = 0
  SATGRP_TABLE(J)%iobserr_ix   = -9

  IF(ICDTYP /= NGTHRB .AND. ICDTYP /= NSSMI .AND. ICDTYP /= NTCWC) THEN
    SATGRP_TABLE(J)%rtcoef_pos = -9                 ! No RT required
    SATGRP_TABLE(J)%cld_rtcalc_screen=.FALSE.
    SATGRP_TABLE(J)%cld_rtcalc_assim=.FALSE.
  ELSEIF (ICDTYP == NTCWC) THEN
    SATGRP_TABLE(J)%rtcoef_pos = -9                 ! No RT required for MERIS TCWV
    SATGRP_TABLE(J)%cld_rtcalc_screen=.FALSE.
    SATGRP_TABLE(J)%cld_rtcalc_assim=.FALSE.
  ELSE
    SATGRP_TABLE(J)%rtcoef_pos=j
    IF (ISENSOR < 0 .OR. ISENSOR > NINST-1) THEN
      WRITE(IU,*)'***ERROR IN SURAD: ISENSOR=',ISENSOR,&
       & ' OUT OF RANGE IN SATGRP_TABLE(J): J,bufrid,codetype=',&
       & J,ISATID,ICDTYP
      LLABORT = .TRUE.
      CYCLE
    ENDIF
    SATGRP_TABLE(J)%cld_rtcalc_screen=LRTCALC_HRETR(ISENSOR) .AND. &
     &  (LCLD_RTCALC_SCREEN(ISENSOR) .OR. LCLD_RTCALC_ASSIM(ISENSOR))
    SATGRP_TABLE(J)%cld_rtcalc_assim=LCLD_RTCALC_ASSIM(ISENSOR)
  ENDIF

  IF (ISATID==JPCOLSATID(1) .AND. ISENSOR==INST_ID_IASI) THEN
    SATGRP_TABLE(J)%rtcoef_pos_colloc=INDEX_COLLOCATED(1)
  ELSEIF (ISATID==JPCOLSATID(2) .AND. ISENSOR==INST_ID_IASI) THEN
    SATGRP_TABLE(J)%rtcoef_pos_colloc=INDEX_COLLOCATED(2)
  ELSE
    SATGRP_TABLE(J)%rtcoef_pos_colloc=-9
  ENDIF

enddo
IF (LLABORT) CALL ABORTDB('SURAD', 'ISENSOR(S) OUT OF RANGE', -1)

! Set up basic Jo table structures (identical for clear-sky and all-sky)
CALL SURAD_JOT(NSATGRP, SATGRP_TABLE, CCMOOTP(NSATEM),  JOT(NSATEM),  NJOTTSZ)
CALL SURAD_JOT(NSATGRP, SATGRP_TABLE, CCMOOTP(NALLSKY), JOT(NALLSKY), NJOTTSZ)

! Set up Jo table names for non-radiance observations
do J=1,NSATGRP

  ICDTYP=SATGRP_TABLE(J)%codetype
  ISATID = SATGRP_TABLE(J)%bufrid

! Ozone layer data
  IF(ICDTYP == NSTRESAT) THEN
    IF(SATGRP_TABLE(J)%retrtype == 1) THEN
      JOT(NSATEM)%jost(J)%sname(1:8)='CHEM AK '
    ELSE
      JOT(NSATEM)%jost(J)%sname(1:8)='O3/MACC '
    ENDIF
    IX=ISRCHEQ(JPNWMO,ISATWMO(1,1),1,ISATID)
    IF(IX <= JPNWMO) THEN
      SATGRP_TABLE(J)%rtid=ISATWMO(IX,2)
    ELSE
      SATGRP_TABLE(J)%rtid=ISATID
    ENDIF

    WRITE(JOT(NSATEM)%jost(J)%sname(9:11),'(I3)') SATGRP_TABLE(J)%rtid
 
    JOT(NSATEM)%jost(J)%sname(18:24) = 'SENSOR='
    WRITE(JOT(NSATEM)%jost(J)%sname(25:28),'(I4)') SATGRP_TABLE(J)%sensor
    IF(SATGRP_TABLE(J)%sensor == 431) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=TOMS    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 624) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=SBUV    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 170) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=GOME    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 387 .or. SATGRP_TABLE(J)%sensor == 386) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MLS     '
    ELSEIF(SATGRP_TABLE(J)%sensor == 161) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MIPAS'
    ELSEIF(SATGRP_TABLE(J)%sensor == 90) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MOPITT'
    ELSEIF(SATGRP_TABLE(J)%sensor == 172) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=GOMOS'
    ELSEIF(SATGRP_TABLE(J)%sensor == 175) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=SCIA'
    ELSEIF(SATGRP_TABLE(J)%sensor == 394) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=OMI'
    ELSEIF(SATGRP_TABLE(J)%sensor == 220) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=GOME2'
    ELSEIF(SATGRP_TABLE(J)%sensor == 389) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MODIS    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 516) THEN
      JOT(NSATEM)%jost(J)%sname(1:8)='GOSAT   '
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=TANSO    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 207) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=SEVIRI'
    ELSEIF(SATGRP_TABLE(J)%sensor == 221) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=IASI'
    ELSEIF(SATGRP_TABLE(J)%sensor == 947) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=OMPS   '
    ENDIF 
  ENDIF

!* TCWV data other than MW 1D-Var
  IF (ICDTYP == NTCWC) THEN
    JOT(NSATEM)%jost(J)%sname(1:12)='ENVISAT'
        
    SATGRP_TABLE(J)%rtid=ISATID
 
    WRITE(JOT(NSATEM)%jost(J)%sname(8:11),'(I3)') SATGRP_TABLE(J)%rtid
    
    JOT(NSATEM)%jost(J)%sname(18:24) = 'SENSOR='
    WRITE(JOT(NSATEM)%jost(J)%sname(25:28),'(I4)') SATGRP_TABLE(J)%sensor
    
    IF(SATGRP_TABLE(J)%sensor == 174) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MERIS'
    ENDIF
  ENDIF
ENDDO

CALL GETSATID(ILEN,ISATIDLIST,ISERIESIDS,ISATNOS)

!*    1.2 Fill the SATGRP_TABLE with remaining entries

      DO J=1,ISATGRP_DIM
  IF(ISATIDLIST(J) /= -9)THEN
    SATGRP_TABLE(J)%rtseries = ISERIESIDS(J)
    SATGRP_TABLE(J)%rtid     = ISATNOS(J)

          IF(J<=NSATGRP) THEN
      ISERIES = ISERIESIDS(J)
            ISENSOR=SATGRP_TABLE(J)%sensor

            ! Construct Jo-table names for standard radiances
            JOT(NSATEM)%jost(J)%sname(1:8)=PLATFORM_NAME(ISERIES)(1:8)
            WRITE(JOT(NSATEM)%jost(J)%sname(9:10),'(I2)') &
             & SATGRP_TABLE(J)%rtid  
            JOT(NSATEM)%jost(J)%sname(18:24) = 'SENSOR='
            JOT(NSATEM)%jost(J)%sname(25:32) = INST_NAME(ISENSOR)

            ! Jo-table name for all-sky is just a copy
            JOT(NALLSKY)%jost(J)%sname = JOT(NSATEM)%jost(J)%sname

          ENDIF
        ENDIF
      ENDDO

NMXTCH=MAXVAL(MSENSOR_CHANCOUNT)
IF(.NOT. LECMWF) NMXTCH=8461
NMXTCHU=NMXTCH
ALLOCATE(NVALCHAN(NMXTCH,ISATGRP_DIM))
NVALCHAN(:,:) = 0

DO J=1,ISATGRP_DIM
  ISENSOR=SATGRP_TABLE(J)%sensor
  IF(ISENSOR > NINST-1) CYCLE

  ICH_COUNT=MSENSOR_CHANCOUNT(ISENSOR)
  SATGRP_TABLE(J)%nrtchannels  = ICH_COUNT
  ALLOCATE(SATGRP_TABLE(J)%rtchan_list(ICH_COUNT))
  SELECT CASE (ISENSOR)
  CASE (INST_ID_AIRS)
      NVALCHAN(1:M__NumAIRSChans,J) = AIRSCHAN
      SATGRP_TABLE(J)%rtchan_list(:)= AIRSCHAN
      AIRSCHAN_BACK(:) = -NMDI
      DO ICH = 1, M__NumAIRSChans
         AIRSCHAN_BACK(AIRSCHAN(ICH)) = ICH
      ENDDO
  CASE (INST_ID_IASI)
      NVALCHAN(1:M__NumIASIChans,J) = IASICHAN
      SATGRP_TABLE(J)%rtchan_list(:)= IASICHAN
      IASICHAN_BACK(:) = -NMDI
      DO ICH = 1, M__NumIASIChans
         IASICHAN_BACK(IASICHAN(ICH)) = ICH
      ENDDO
      ! all-sky channel mask
      IF (SATGRP_TABLE(J)%cld_rtcalc_assim) THEN
         LALLSKY_IASI_BACK(:) = .True. ! set the all-sky channel mask to true for all channels in case no mask is provided
         DO ICH = 1, M__NumIASIChans
           LALLSKY_IASI_BACK(IASICHAN(ICH)) = LIASICHAN(ICH)
         ENDDO
      ELSE
         LALLSKY_IASI_BACK(:) = .False.
      ENDIF
  CASE (INST_ID_CRIS)
      NVALCHAN(1:M__NumCRISChans,J) = CRISCHAN
      SATGRP_TABLE(J)%rtchan_list(:)= CRISCHAN
      CRISCHAN_BACK(:) = -NMDI
      DO ICH = 1, M__NumCRISChans
         CRISCHAN_BACK(CRISCHAN(ICH)) = ICH
      ENDDO
  CASE DEFAULT 
     DO JCH=1,ICH_COUNT
        NVALCHAN(JCH,J) = JCH
        SATGRP_TABLE(J)%rtchan_list(JCH)=JCH
     ENDDO
  END SELECT
ENDDO

! Identify and read AMSU-A clear-sky observation error files for channels 5 - 13.
! Values vary for different satellites and channels, using defrun values as 
! default if file not found


IF (LECMWF) THEN

  ! count the number of clear-sky AMSU-A instruments

  IN_AMSUA = 0
  DO J=1,ISATGRP_DIM
    IF (SATGRP_TABLE(J)%sensor == INST_ID_AMSUA .AND. SATGRP_TABLE(J)%codetype  == NGTHRB) THEN
      IN_AMSUA = IN_AMSUA + 1
    ENDIF
  ENDDO

  ! 1. assign an index to each AMSU-A instrument and save to SATGRP_TABLE
  ! 2. create arrays of series and sat ids for the amsua instruments

  JAMSUA=0 ! index of each AMSU-A instrument
  ALLOCATE(ISERIES_AMSUA(IN_AMSUA))
  ALLOCATE(IRTID_AMSUA(IN_AMSUA))

  DO J=1,ISATGRP_DIM  

    IF (SATGRP_TABLE(J)%sensor==INST_ID_AMSUA .AND. SATGRP_TABLE(J)%codetype == NGTHRB) THEN
      JAMSUA = JAMSUA + 1
      ! add amsu-a index to be used for referencing observation error structure
      SATGRP_TABLE(J)%iobserr_ix = JAMSUA
      ! create arrays of series and sat ids for the amsua instruments only
      ISERIES_AMSUA(JAMSUA) = SATGRP_TABLE(J)%rtseries
      IRTID_AMSUA(JAMSUA) = SATGRP_TABLE(J)%rtid
    ENDIF

  ENDDO
  
  ! identify and read observation error files for all AMSU-A instruments
  ! by calling MW_CLEARSKY_OBERROR_INIT with the series and satid arrays
  CALL MW_CLEARSKY_OBERROR_INIT(ISERIES_AMSUA,IRTID_AMSUA)
  DEALLOCATE(ISERIES_AMSUA,IRTID_AMSUA)

ENDIF


IF(LRTSETUP)THEN
 CALL GSTATS(1766,0)
 CALL RTSETUP
 CALL GSTATS(1766,1)
ENDIF


!*          1.4 FIND OLD-STYLE SATEM SAT ID
IL=6
ALLOCATE(ISAT(IL,2))
ISAT(1:IL,1)=(/235,236,237,239,037,038/)
ISAT(1:IL,2)=(/ 10, 11, 12, 14, 12, 14/)
DO J=1,NSATGRP
  IX=ISRCHEQ(IL,ISAT(1,1),1,ROBSU(j,MDB_SATID_AT_SAT))
  IF(IX <= IL) THEN
    SATGRP_TABLE(J)%bufrid=ISAT(IX,1)
    SATGRP_TABLE(J)%rtid  =ISAT(IX,2)

    JOT(NSATEM)%jost(J)%sname(1:8)='SATEM   '
    WRITE(JOT(NSATEM)%jost(J)%sname(9:10),'(I2)') ISAT(IX,2)
  ENDIF
ENDDO

IF (ALLOCATED(ISAT)) DEALLOCATE(ISAT)

CALL GSTATS(1784,0)
CALL PUTDB('GETSATID', 0, IRET, INFO, 0, ZINFO, 0)
CALL GSTATS(1784,1)


do j=1,NSATGRP
  WRITE(IU,'(1x,2A,9(/A,I7),2(/A,L1))')&
   & ' JOT-sname: ',JOT(NSATEM)%jost(min(j,NSATGRP))%sname,&
   & ' SATGRP_TABLE%satgroup: ',  SATGRP_TABLE(J)%satgroup,&
   & '             %codetype: ',  SATGRP_TABLE(J)%codetype,&
   & '             %bufrid: ',    SATGRP_TABLE(J)%bufrid,&
   & '             %sensor: ',    SATGRP_TABLE(J)%sensor,&
   & '             %rtseries: ',  SATGRP_TABLE(J)%rtseries,&
   & '             %rtid: ',      SATGRP_TABLE(J)%rtid,&
   & '             %rtcoef_pos: ',SATGRP_TABLE(J)%rtcoef_pos,&
   & '             %iobserr_ix: ',SATGRP_TABLE(J)%iobserr_ix,&
   & '             %ntoplevels: ',SATGRP_TABLE(J)%ntoplevels,&
   & '             %cld_rtcalc_screen:',SATGRP_TABLE(J)%cld_rtcalc_screen,&
   & '             %cld_rtcalc_assim:',SATGRP_TABLE(J)%cld_rtcalc_assim
  IF(SATGRP_TABLE(J)%nrtchannels > 0 ) THEN
    WRITE(IU,'(1x,1(A,I7,/),A,15(30I5/))')&
     & '            %nrtchannels: ',SATGRP_TABLE(J)%nrtchannels,&
     & '             %rtchan_list: ',SATGRP_TABLE(J)%rtchan_list(:)  
  ENDIF
enddo

 ! Setup radiative transfer code for L-band
 IF (LSCREEN) THEN
    IF (LESMOS) THEN
         CALL SMOS_OBSOP_SETUP
         WRITE(NULOUT,*) 'SURAD: setting up CMEM rad transfer'
    ENDIF
 ENDIF

! BEN - call setup routine for lidar backscattering

   CALL AERLID_SETUP
!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SURAD',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SURAD
