SUBROUTINE HRADP_ML(YDGP5,YDTCV5,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                  & KMODE,KDLEN,KOBSTYPE,KGRP,KCOEF,&
                  & PPS5,PTS5,PT2M5,PCTOP5,PCAMT5,PO3F5)  

!****  HRADP_ML  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADP_ML PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS
!        IF RT IS DONE ON MODEL LEVELS.

!**   INTERFACE
!     ---------

!        Where KMODE   = Mode of call, 1=SCREEN, 2=FWD, 3=TL, 4=AD
!              KDLEN   = First dimension (Number of observations)
!              KCOEF   = Location of rttov transmittance coeffs, for this sat
!              PPRESF5 = Full-level pressures
!              PPRESH5 = Half-level pressures
!              PTF5    = Model level temperature
!              PQF5    = Model level humidity
!              PLS5    = Land/Sea Mask
!              PCI5    = Sea-ice fraction
!              PPS5    = Surface pressure at TOVS locations
!              PTS5    = Surface skin temperature
!              PT2M5   = Two-metre temperature, for rttov
!              PQ2M5   = Two-metre spec. humidity, for rttov

!**   AUTHOR
!     -------
!     E.Andersson 990104 : Original

!**   MODIFICATIONS
!     -------------
!     N. Bormann  010622 : Altered call to HSATANG
!     P.Viterbo   28.05.2004 surf library and modified surface units
!     N. Bormann  20071215 : Renamed and revamped for RTTOV-9
!     J. Hague    21-Mar-2011: YDGOM Derived type added
!     V. Guidard  20110824 : Add O3 preparation for MF
!     C. Lupu     22-Nov-2011: Add Met-9 cloud sink variable 
!     B. Ruston   28Oct2011: Correct Tskin sink variable for radiometers
!     A. Geer     26-Mar-2012 GOM modernisation
!     A. Geer     28-Feb-2012 Cloud sink protection moved to radtr
!     Antje Inness   Jan 2013 : Introduce option to use MACC ozone in RTTOV
!     LF Meunier  14-Nov-2013: Ts control variable bg error becomes sensor specific
!     H.Lawrence  12-Feb-2014  Bugfix for skintemperature sink variable
!     LF Meunier  9-May-2014: Add Full-level pressure and move away O3 interp.
!     C. Lupu     19-Nov-2014  Updates to sensors and platform lists from rttov_consts
!     A. Geer     28-May-2015  Pre-OOPS cleaning
!     A. Geer     27-Oct-2015  Remove access to global model variables like YGFL
!     A. Geer     04-Aug-2016  Cleaning in context of OOPS refactoring
!     V. Guidard  28-Sep-2018  skinT error for IASI
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF, LOBSC1
USE YOMCMA   , ONLY : NRESUPD
USE ENKF_MIX , ONLY : LENKF
<<<<<<< HEAD
USE YOMSATS  , ONLY : SATGRP_TABLE, TOVSCVX5 ,TVTSBGE_LAND,&
 & TVTSBGE_SEA, TVTSBGE_ICE, SATOBGRP_TABLE, O3CLRT
USE RTTOV_CONST  , ONLY : INST_ID_SEVIRI
=======
USE SATS_MIX , ONLY : NLSAT
USE YOMSATS  , ONLY : SATGRP_TABLE, TVTSBGE_LAND,&
 & TVTSBGE_SEA, TVTSBGE_ICE, SATOBGRP_TABLE, O3CLRT, RADPRE
USE RTTOV_CONST  , ONLY : INST_ID_SEVIRI, INST_ID_IASI
>>>>>>> mf-CY46T1_bf.02
USE YOMVAR   , ONLY : LTOVSCV, NUPTRA, LCLDSINK, CTOPBGE, CAMTBGE
USE YOMCOCTP , ONLY : NGTHRB, NSATOB
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE TOVSCV_MOD,ONLY : TOVSCV

IMPLICIT NONE

TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE(TOVSCV),        INTENT(IN)  :: YDTCV5
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMODE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRP
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCOEF
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTOP5(KDLEN),PCAMT5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3F5(KDLEN,YDGP5%NFLEVG)

INTEGER(KIND=JPIM) :: ICDTYP_TOVS,ISERIES
INTEGER(KIND=JPIM) :: ISENSOR, ICOUNT, IRSTA(4), ITOV
INTEGER(KIND=JPIM) :: JOBS, JLEVTOP, JCHEM
LOGICAL :: LLGO3
REAL(KIND=JPRB) :: ZTSER
LOGICAL :: LLRAD1C
INTEGER(KIND=JPIM) :: IDX_SKINTEMP_1
INTEGER(KIND=JPIM) :: IDX_CLDNE_2
INTEGER(KIND=JPIM) :: IDX_CLDPTOP_2
INTEGER(KIND=JPIM) :: IDX_CTOP_1
INTEGER(KIND=JPIM) :: IDX_CAMT_1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ngersta.intfb.h"
#include "hradp_ml_o3clrt.intfb.h"
#include "fcobs.func.h"


! ---------------------------------------------------------------------
!*          1.0   Initiate, set switches

IF (LHOOK) CALL DR_HOOK('HRADP_ML',0,ZHOOK_HANDLE)

ICDTYP_TOVS = SATGRP_TABLE(KGRP)%CODETYPE
ISERIES     = SATGRP_TABLE(KGRP)%RTSERIES
KCOEF       = SATGRP_TABLE(KGRP)%RTCOEF_POS
ISENSOR     = SATGRP_TABLE(KGRP)%SENSOR
LLRAD1C = ICDTYP_TOVS == NGTHRB 

! Pick up indices of required ODB array columns
IDX_SKINTEMP_1 = SATHDR%GET_COLUMN_INDEX("skintemp_1@radiance")
IDX_CLDNE_2    = SATHDR%GET_COLUMN_INDEX("cldne_2@radiance")
IDX_CLDPTOP_2  = SATHDR%GET_COLUMN_INDEX("cldptop_2@radiance")
IF (LCLDSINK) THEN
  IDX_CTOP_1   = ROBSU%GET_COLUMN_INDEX("ctop_1@cloud_sink")
  IDX_CAMT_1   = ROBSU%GET_COLUMN_INDEX("camt_1@cloud_sink")
ELSE
  IDX_CTOP_1   = -1
  IDX_CAMT_1   = -1
ENDIF

!Check for MACC O3
LLGO3=.FALSE.
DO JCHEM=1,YDGP5%NGEMS
  IF(YDGP5%GEMS_IGRIB(JCHEM) == 210203) LLGO3=.TRUE.
ENDDO

!*          1.2   TOVS control variable, Skin temperature.
IF(LTOVSCV .AND. LLRAD1C) THEN
!OCL NOVREC
  DO JOBS = 1,KDLEN
    IF(LOBSC1) THEN
      IF(NUPTRA == 0) THEN
        IF (KMODE == 1) THEN ! When called from HRETR: skintemp_1 is not
                            ! initialize yet
          SATHDR%DATA(JOBS,IDX_SKINTEMP_1) = PTS5(JOBS) ! store 1st model trajectory tskin
        ELSE ! Called from HOP. skintemp_1 was initialized in HRETR (possibly
             ! with a retrieved Ts)
          PTS5(JOBS) = SATHDR%DATA(JOBS,IDX_SKINTEMP_1)
        ENDIF
        ZTSER=TVTSBGE_SEA(ISENSOR) + &
            & YDGP5%LS(JOBS,IH)*(TVTSBGE_LAND(ISENSOR)-TVTSBGE_SEA(ISENSOR)) + &
            & YDGP5%CI(JOBS,IH)*(TVTSBGE_ICE(ISENSOR)-TVTSBGE_SEA(ISENSOR))
        IF ((KMODE /= 1).AND.(ISENSOR==INST_ID_IASI)) THEN
          ! do nothing
        ELSE
          SATHDR%RADIANCE%SKINTEMPER(JOBS)=ZTSER
        ENDIF
      ELSE
        IF(.NOT. LENKF) THEN ! For EnKF always use model Ts
!          PTS5(JOBS) = SATHDR%DATA(JOBS,IDX_SKINTEMP_1)
!        ELSE
          CALL NGERSTA(INT(ROBHDR%HDR%REPORT_STATUS(JOBS)),ICOUNT,IRSTA)
          IF ( ((IRSTA(2) + IRSTA(3) + IRSTA(4)) == 0)  .AND.  (IRSTA(1) == 1) ) THEN  ! datum status is active 
            PTS5(JOBS) = SATHDR%DATA(JOBS,IDX_SKINTEMP_1+NUPTRA) ! sucessive loops use previously updated tskin
          ELSE
            PTS5(JOBS) = SATHDR%DATA(JOBS,IDX_SKINTEMP_1) ! non-active data use tskin from 1st trajectory
          ENDIF
        ENDIF
      ENDIF
    ELSE
      ITOV = ROBHDR%INDEX%MAPTOVSCV(JOBS)
      PTS5(JOBS) = YDTCV5%TOVSCVX(ITOV,1)
    ENDIF
  ENDDO
ENDIF

!*          1.2a   TOVS control variable, cloud sink variables

IF(LTOVSCV .AND. LLRAD1C .AND. LCLDSINK) THEN
!OCL NOVREC
  DO JOBS = 1,KDLEN
    IF(LOBSC1) THEN
      IF(NUPTRA == 0) THEN
       IF(KMODE == 1) THEN  ! when called by HRETR   
        ROBSU%CLOUD_SINK%CTOPBG(JOBS)=1050.0_JPRB !no active estimates available yet   
        ROBSU%CLOUD_SINK%CAMTBG(JOBS)= 0.0_JPRB !no active estimates available yet   
        ROBSU%CLOUD_SINK%CTOPER(JOBS)=CTOPBGE 
        ROBSU%CLOUD_SINK%CAMTER(JOBS)=CAMTBGE 
        PCTOP5(JOBS)=  ROBSU%CLOUD_SINK%CTOPBG(JOBS)
        PCAMT5(JOBS)=  ROBSU%CLOUD_SINK%CAMTBG(JOBS)
       ELSE                 ! when called by HOP
        IF(SATHDR%DATA(JOBS,IDX_CLDNE_2)>=0.0_JPRB .AND. &
         & SATHDR%DATA(JOBS,IDX_CLDNE_2)<=0.99_JPRB .AND. &
         & (ISENSOR /= INST_ID_SEVIRI .OR. (ISENSOR==INST_ID_SEVIRI .AND. &
         & SATHDR%RADIANCE%ASR_PCLOUDY_HIGH(JOBS)/=101))) THEN
          ! active value but not overcast use clear system
          ROBSU%CLOUD_SINK%CTOPBG(JOBS)= 555.0_JPRB                             
          ROBSU%CLOUD_SINK%CAMTBG(JOBS)= 0.0_JPRB                                
          ROBSU%CLOUD_SINK%CTOPER(JOBS)=0.000001_JPRB  !disable cloud analysis for non-overcast
          ROBSU%CLOUD_SINK%CAMTER(JOBS)=0.000001_JPRB  !disable cloud analysis for non-overcast
          PCTOP5(JOBS)=  ROBSU%CLOUD_SINK%CTOPBG(JOBS) 
          PCAMT5(JOBS)=  ROBSU%CLOUD_SINK%CAMTBG(JOBS)    
        ELSEIF (SATHDR%DATA(JOBS,IDX_CLDNE_2)>0.99_JPRB .AND. &
         &      SATHDR%DATA(JOBS,IDX_CLDNE_2)<=1.01_JPRB) THEN
          ! active value overcast use cloud sink system
          ROBSU%CLOUD_SINK%CTOPBG(JOBS)= SATHDR%DATA(JOBS,IDX_CLDPTOP_2)
          ROBSU%CLOUD_SINK%CAMTBG(JOBS)= SATHDR%DATA(JOBS,IDX_CLDNE_2)
          ROBSU%CLOUD_SINK%CTOPER(JOBS)=CTOPBGE       
          ROBSU%CLOUD_SINK%CAMTER(JOBS)=CAMTBGE 
          PCTOP5(JOBS)=  ROBSU%CLOUD_SINK%CTOPBG(JOBS)
          PCAMT5(JOBS)=  ROBSU%CLOUD_SINK%CAMTBG(JOBS)        
        ELSE         
          ! no active value use clear system   
          ROBSU%CLOUD_SINK%CTOPBG(JOBS)= 555.0_JPRB
          ROBSU%CLOUD_SINK%CAMTBG(JOBS)= 0.0_JPRB
          ROBSU%CLOUD_SINK%CTOPER(JOBS)=0.000001_JPRB  !disable cloud analysis for non-overcast
          ROBSU%CLOUD_SINK%CAMTER(JOBS)=0.000001_JPRB  !disable cloud analysis for non-overcast
          PCTOP5(JOBS)=  ROBSU%CLOUD_SINK%CTOPBG(JOBS)
          PCAMT5(JOBS)=  ROBSU%CLOUD_SINK%CAMTBG(JOBS) 
        ENDIF
       ENDIF
      ELSE
        PCTOP5(JOBS)=  ROBSU%CLOUD_SINK%CTOPINC(JOBS)
        PCAMT5(JOBS)=  ROBSU%CLOUD_SINK%CAMTINC(JOBS)
      ENDIF
      IF(NUPTRA /= NRESUPD) THEN
        ROBSU%DATA(JOBS,IDX_CTOP_1+NUPTRA)=PCTOP5(JOBS)
        ROBSU%DATA(JOBS,IDX_CAMT_1+NUPTRA)=PCAMT5(JOBS)
      ENDIF
    ELSE
      ITOV  = ROBHDR%INDEX%MAPTOVSCV(JOBS)
        PCTOP5(JOBS)=YDTCV5%TOVSCVX(ITOV,2)
        PCAMT5(JOBS)=YDTCV5%TOVSCVX(ITOV,3)
    ENDIF
    IF(KMODE /= 4) THEN
      ROBSU%CLOUD_SINK%CTOPINC(JOBS)=PCTOP5(JOBS)                
      ROBSU%CLOUD_SINK%CAMTINC(JOBS)=PCAMT5(JOBS)                   
    ENDIF
  ENDDO
ENDIF

DO JOBS = 1,KDLEN
  IF((PO3F5(JOBS,1) == YDGP5%MISSING_VALUE) .AND. .NOT.LLGO3) THEN
    IF (LECMWF) THEN
      CALL ABOR1('HRADP_ML: No ozone and internal RTTOV interpolation not implemented')
    ELSE
      CALL HRADP_ML_O3CLRT(YDGP5%NFLEVG, YDGP5%PRESF(JOBS,1:YDGP5%NFLEVG,IH), &
                        & PO3F5(JOBS,1:YDGP5%NFLEVG))
      !PO3F5(JOBS,0) = O3CLRT(1)
    ENDIF
  ENDIF
ENDDO



!*          1.6   Perform the post-processing of 2M temperature and humidity
!                 and surface pressure
!                 A)  T2M is taken equal to T(YDGP5%NFLEVG): Lowest model level,
!                 B) HU2M is taken equal to HU(YDGP5%NFLEVG): Lowest model level.

PT2M5=YDGP5%TF(:,YDGP5%NFLEVG,IH)
PPS5=YDGP5%PRESH(:,YDGP5%NFLEVG,IH)

IF (LHOOK) CALL DR_HOOK('HRADP_ML',1,ZHOOK_HANDLE)


END SUBROUTINE HRADP_ML
