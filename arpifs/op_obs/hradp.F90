SUBROUTINE HRADP(KIND,KDLEN,KLEN,KDFS,KSET,POROG5,POROGOB,&
 & PNVANG,PZEANG,KCOEF,&
 & PPRESH5,PPRESF5,PTF5,PTSTAR5,PT05,PTQOPP5,&
 & PLS5,PCI5,PPS5,PTS5,PT2M5,PQ2M5,PCTOP5,PCAMT5,YDGOM)

!****  HRADP  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADP PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL HRADP(...)

!        Where KIND    = Mode of call, 1=SCREEN, 2=FWD, 3=TL, 4=AD
!              KDLEN   = First dimension (Number of observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              POROG5  = Model's orography
!              POROGOB = Observation's orography
!              PNVANG  = Nadir viewing angle
!              PZEANG  = Zenith angle
!              KCOEF   = Location of rttov transmittance coeffs, for this sat
!              PPRESH5 = Half-level pressures
!              PPRESF5 = Full-level pressures
!              PTF5    = Model level temperature
!              PTSTAR5 = Surface temperature (see CTSTAR)
!              PT05    = Surface temperature (see CTSTAR)
!              PTQOPP5 =Model T,Q and O3 on NLSAT pressure levels
!              PLS5    = Land/Sea Mask
!              PCI5    = Sea-ice fraction
!              PPS5    = Surface pressure at TOVS locations
!              PTS5    = Surface skin temperature
!              PT2M5   = Two-metre temperature, for rttov
!              PQ2M5   = Two-metre spec. humidity, for rttov

!        HRADP IS CALLED FROM HOP

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   AUTHOR
!     -------
!     E.Andersson 990104 : Original

!**   MODIFICATIONS
!     -------------
!     N. Bormann  010622 : Altered call to HSATANG
!     P.Viterbo   28.05.2004 surf library and modified surface units
!     J.Hague     21-Mar-2011: YDGOM Derived type added
!     N. Bormann  20-Jul-2011: Update IFS/RTTOV interface
!     B. Ruston   28Oct2011: Correct Tskin sink variable for radiometers
!     A. Geer     26-Mar-2012: GOM modernisation
!     A. Geer     28-Feb-2012 Cloud sink protection moved to radtr
!     V.Guidard   12-Jun-2012: Modifications to cope with RTTOV-10 new 44 levels
!     LF Meunier  14-Nov-2013: Ts control variable bg error becomes sensor specific
!     H.Lawrence  12-Feb-2014  Bugfix for skintemperature sink variable
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF, LOBSC1
USE YOMCMA   , ONLY : NRESUPD
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_IS_INTERPOLATED, GID
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLUN   , ONLY : NULOUT
USE YOMSATS  , ONLY : O3CLRT, O3CLRT_N, RADPRE, SATGRP_TABLE, &
 & TOVSCVX5, TVTSBGE_LAND, TVTSBGE_SEA, TVTSBGE_ICE, SATOBGRP_TABLE
USE SATS_MIX , ONLY : NLSAT
USE ENKF_MIX , ONLY : LENKF
USE YOMCST   , ONLY : RPI
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, NUPTRA, LCLDSINK, CTOPBGE, CAMTBGE, LTOY42
USE YOMCOCTP , ONLY : NGTHRB, NSATOB
USE YOMOBSET , ONLY : MTYPOB
USE YOMDB
USE YOEPHY   , ONLY : YREPHY

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDFS
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGOB(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNVANG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZEANG(KDLEN)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCOEF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESF5(KDLEN,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTAR5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT05(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTQOPP5(KDLEN,NLSAT,KDFS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M5(KDLEN),PCTOP5(KDLEN),PCAMT5(KDLEN) 
TYPE(TYPE_GOM) ,INTENT(IN) :: YDGOM

REAL(KIND=JPRB), ALLOCATABLE :: Z_PTFOUT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_PTFINP(:,:)
INTEGER(KIND=JPIM), PARAMETER :: JP_T=1, JP_Q=2, JP_O3=3

INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,ISERIES,ISENSOR
INTEGER(KIND=JPIM) :: INLAMTOP,IOBS,IPMOTOV,ITOV
INTEGER(KIND=JPIM) :: ICOUNT,IRSTA(4)
INTEGER(KIND=JPIM) :: JOBS,JLEV
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZORDIF
REAL(KIND=JPRB) :: ZPSINFL,ZDP5,ZA5,ZTSER,ZRCIMIN
LOGICAL :: LLRAD1C,LLSATOB
! Variables for bulky extrapolation to 0.5 Pa
REAL(KIND=JPRB), DIMENSION(83) :: ZPRED1,ZPRED2,ZTTOP
INTEGER(KIND=JPIM) :: JPROF,JDIFFMIN
REAL(KIND=JPRB) :: ZDIFFMIN,ZDIFF_1,ZDIFF_2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "surf_inq.h"

#include "abor1.intfb.h"
#include "extrap.intfb.h"
#include "hsatang.intfb.h"
#include "ngersta.intfb.h"
#include "pppmer.intfb.h"

#include "fcobs.func.h"

#include "openmp_obs.h"

! ---------------------------------------------------------------------
!*          1.0   Initiate, set switches

IF (LHOOK) CALL DR_HOOK('HRADP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & YSURF=>YREPHY%YSURF)

CALL SURF_INQ(YSURF,PRCIMIN=ZRCIMIN)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP = MOD(MTYPOB(KSET)/100,100)

LLSATOB = IOBSTYPE == NSATOB

IF(LLSATOB) THEN
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%CODETYPE
  ISERIES     = SATOBGRP_TABLE(IGRP)%RTSERIES
  KCOEF       = SATOBGRP_TABLE(IGRP)%RTCOEF_POS
ELSE
  ICDTYP_TOVS = SATGRP_TABLE(IGRP)%CODETYPE
  ISERIES     = SATGRP_TABLE(IGRP)%RTSERIES
  KCOEF       = SATGRP_TABLE(IGRP)%RTCOEF_POS
  ISENSOR     = SATGRP_TABLE(IGRP)%SENSOR
ENDIF

LLRAD1C = ICDTYP_TOVS == NGTHRB 

!*          1.1   Compute satellite nadir and viewing angles.
CALL HSATANG(KDLEN,KLEN,IOBSTYPE,ISERIES,ICDTYP_TOVS,IGRP,PNVANG,PZEANG)

!*          1.2   TOVS control variable, Skin temperature.
IF(LTOVSCV .AND. LLRAD1C) THEN
!OCL NOVREC
  DO JOBS = 1,KLEN
    IF(LOBSC1) THEN
      IF(NUPTRA == 0) THEN
        IF (KIND == 1) THEN ! When called from HRETR: skintemp_1 is not
                            ! initialize yet
          SATHDR(JOBS,MDB_SKINTEMP_AT_RADIANCE(1)) = PTS5(JOBS) ! store 1st model trajectory tskin
        ELSE ! Called from HOP. skintemp_1 was initialized in HRETR (possibly
             ! with a retrieved Ts)
          PTS5(JOBS) = SATHDR(JOBS,MDB_SKINTEMP_AT_RADIANCE(1))
        ENDIF
        ZTSER=TVTSBGE_SEA(ISENSOR) + &
            & PLS5(JOBS)*(TVTSBGE_LAND(ISENSOR)-TVTSBGE_SEA(ISENSOR)) + &
            & PCI5(JOBS)*(TVTSBGE_ICE(ISENSOR)-TVTSBGE_SEA(ISENSOR))
        SATHDR(JOBS,MDB_SKINTEMPER_AT_RADIANCE)=ZTSER
      ELSE
        IF(LENKF) THEN
          PTS5(JOBS) = SATHDR(JOBS,MDB_SKINTEMP_AT_RADIANCE(1))
        ELSE
          CALL NGERSTA(INT(ROBHDR(JOBS,MDBRST)),ICOUNT,IRSTA)
          IF ( ((IRSTA(2) + IRSTA(3) + IRSTA(4)) == 0)  .AND.  (IRSTA(1) == 1) ) THEN  ! datum status is active 
            PTS5(JOBS) = SATHDR(JOBS,MDB_SKINTEMP_AT_RADIANCE(NUPTRA+1)) ! sucessive loops use previously updated tskin
          ELSE
            PTS5(JOBS) = SATHDR(JOBS,MDB_SKINTEMP_AT_RADIANCE(1)) ! non-active data use tskin from 1st trajectory
          ENDIF
        ENDIF
      ENDIF
    ELSE
      ITOV  = ROBHDR(JOBS,MDB_MAPTOVSCV_AT_INDEX)
      PTS5(JOBS) = TOVSCVX5(ITOV,1)
    ENDIF
  ENDDO
ENDIF

!*          1.2a   TOVS control variable, cloud sink variables

IF(LTOVSCV .AND. LLRAD1C .AND. LCLDSINK) THEN
!OCL NOVREC
  DO JOBS = 1,KLEN
    IF(LOBSC1) THEN
      IF(NUPTRA == 0) THEN
       IF(KIND == 1) THEN  ! when called by HRETR   
        ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)=1050.0_JPRB !no active estimates available yet   
        ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)= 0.0_JPRB !no active estimates available yet   
        ROBSU(JOBS,MDB_CTOPER_AT_CLOUD_SINK)=CTOPBGE 
        ROBSU(JOBS,MDB_CAMTER_AT_CLOUD_SINK)=CAMTBGE 
        PCTOP5(JOBS)=  ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)
        PCAMT5(JOBS)=  ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)
       ELSE                 ! when called by HOP
        IF(SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)>=0.0_JPRB .AND. &
         & SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)<=0.99_JPRB) THEN
          ! active value but not overcast use clear system
          ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)= 555.0_JPRB                             
          ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)= 0.0_JPRB                                
          ROBSU(JOBS,MDB_CTOPER_AT_CLOUD_SINK)=0.000001_JPRB  !disable cloud analysis for non-overcast
          ROBSU(JOBS,MDB_CAMTER_AT_CLOUD_SINK)=0.000001_JPRB  !disable cloud analysis for non-overcast
          PCTOP5(JOBS)=  ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK) 
          PCAMT5(JOBS)=  ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)    
        ELSEIF (SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)>0.99_JPRB .AND. &
         &      SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)<=1.01_JPRB) THEN
          ! active value overcast use cloud sink system
          ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)= SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)
          ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)= SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)
          ROBSU(JOBS,MDB_CTOPER_AT_CLOUD_SINK)=CTOPBGE       
          ROBSU(JOBS,MDB_CAMTER_AT_CLOUD_SINK)=CAMTBGE 
          PCTOP5(JOBS)=  ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)
          PCAMT5(JOBS)=  ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)     
        ELSE 
          ! no active value use clear system   
          ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)= 555.0_JPRB
          ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK)= 0.0_JPRB
          ROBSU(JOBS,MDB_CTOPER_AT_CLOUD_SINK)=0.000001_JPRB  !disable cloud analysis for non-overcast
          ROBSU(JOBS,MDB_CAMTER_AT_CLOUD_SINK)=0.000001_JPRB  !disable cloud analysis for non-overcast
          PCTOP5(JOBS)=  ROBSU(JOBS,MDB_CTOPBG_AT_CLOUD_SINK)
          PCAMT5(JOBS)=  ROBSU(JOBS,MDB_CAMTBG_AT_CLOUD_SINK) 
        ENDIF
       ENDIF
      ELSE
        PCTOP5(JOBS)=  ROBSU(JOBS,MDB_CTOPINC_AT_CLOUD_SINK)
        PCAMT5(JOBS)=  ROBSU(JOBS,MDB_CAMTINC_AT_CLOUD_SINK)
      ENDIF
      IF(NUPTRA /= NRESUPD) THEN
        ROBSU(JOBS,MDB_CTOP_AT_CLOUD_SINK(NUPTRA+1))=PCTOP5(JOBS)
        ROBSU(JOBS,MDB_CAMT_AT_CLOUD_SINK(NUPTRA+1))=PCAMT5(JOBS)
      ENDIF
    ELSE
      ITOV  = ROBHDR(JOBS,MDB_MAPTOVSCV_AT_INDEX)
        PCTOP5(JOBS)=TOVSCVX5(ITOV,2)
        PCAMT5(JOBS)=TOVSCVX5(ITOV,3)
    ENDIF
    IF(KIND /= 4) THEN
      ROBSU(JOBS,MDB_CTOPINC_AT_CLOUD_SINK)=PCTOP5(JOBS)                
      ROBSU(JOBS,MDB_CAMTINC_AT_CLOUD_SINK)=PCAMT5(JOBS)                   
    ENDIF
  ENDDO
ENDIF


!*          1.3   Replace ozone with climate, if not avalable as model field.
IF(.NOT.GOM_IS_INTERPOLATED(YDGOM,GID%O3,IOBSTYPE)) THEN
  IF (O3CLRT_N /= NLSAT) THEN
    CALL ABOR1('HRADP: O3CLRT_N /= NLSAT something is wrong')
  ENDIF
  DO JOBS = 1,KLEN
    DO JLEV = 1,NLSAT
      PTQOPP5(1:KLEN,JLEV,JP_O3)=O3CLRT(JLEV)
    ENDDO
  ENDDO
ENDIF

!*          1.4   Find fix pressure level corresponding to model's top
!                 (Assumes top model level is a pressure surface)
!                 Check is performed in terms of integer-Pascals.

IOBS=1
INLAMTOP=0
DO JLEV = 1,NLSAT
  IF(NINT(RADPRE(JLEV)) < NINT(PPRESF5(IOBS,1))) INLAMTOP=JLEV
ENDDO

!*          1.5   Replace temperature above model's top

IF(LLRAD1C .OR. LLSATOB) THEN
  IF ((LECMWF.AND.(KIND /= 1)) .OR. LTOY42) THEN 
    DO JLEV = 1,INLAMTOP
      PTQOPP5(1:KLEN,JLEV,JP_T)=273.0_JPRB !dummy strat, if needed
    ENDDO
  ELSE   
    IF (INLAMTOP == 0) THEN
      WRITE(NULOUT,*) 'HRADP: No need to extrapolate'
    ELSE
      IF (INLAMTOP > 1) THEN
        WRITE(NULOUT,*) 'HRADP:',INLAMTOP,' levels to extrapolate. First, call EXTRAP'
        IPMOTOV = (NLSAT-1)-INLAMTOP
        ALLOCATE(Z_PTFINP(KLEN,IPMOTOV))
        ALLOCATE(Z_PTFOUT(KLEN,NLSAT-1))
        Z_PTFINP(1:KLEN,1:IPMOTOV)=PTQOPP5(1:KLEN,INLAMTOP+1:NLSAT-1, JP_T)
        CALL EXTRAP(Z_PTFINP, Z_PTFOUT, KLEN)
        DO JLEV = 2,INLAMTOP
          PTQOPP5(1:KLEN,JLEV,JP_T)= Z_PTFOUT(1:KLEN,JLEV-1)
        ENDDO
        DEALLOCATE(Z_PTFINP, Z_PTFOUT)
      ENDIF
      WRITE(NULOUT,*) 'HRADP: extrapolate one level up to 0.5 Pa'
      ZTTOP(1:83) = (/ 202.7030 ,176.4000 ,173.9660 ,179.3860 ,207.1270 ,214.7100 ,192.2810 ,172.3100 ,191.3460 ,203.2410 ,&
                      &193.1580 ,187.7400 ,201.3120 ,189.8240 ,181.4150 ,212.2700 ,189.3360 ,181.6790 ,195.7930 ,172.7570 ,&
                      &207.5560 ,187.2180 ,197.5560 ,179.3240 ,179.2950 ,196.1830 ,189.2650 ,192.2860 ,206.6300 ,194.1560 ,&
                      &193.4880 ,190.1890 ,202.4960 ,182.0610 ,184.4490 ,208.8760 ,187.2890 ,172.7770 ,179.2380 ,201.7560 ,&
                      &189.4390 ,178.1040 ,190.9620 ,180.0230 ,207.4650 ,211.5590 ,192.1730 ,189.3160 ,191.2930 ,176.7200 ,&
                      &179.3220 ,204.8190 ,182.2670 ,187.5710 ,212.2630 ,194.9290 ,186.0080 ,175.8330 ,180.9790 ,196.1650 ,&
                      &182.5790 ,205.6600 ,178.5490 ,179.8370 ,184.5970 ,180.5930 ,200.9330 ,181.1190 ,207.9790 ,196.8110 ,&
                      &211.3160 ,187.2540 ,182.6510 ,199.9620 ,167.6200 ,185.4520 ,197.4780 ,209.3460 ,213.5340 ,193.1020 ,&
                      &159.6160 ,223.5940 ,191.3130 /)
      ZPRED1(1:83) = (/ 240.6695 ,225.8650 ,232.3345 ,234.2210 ,243.2945 ,249.0885 ,225.1950 ,233.5330 ,221.5320 ,240.9365 ,&
                       &225.4080 ,229.0710 ,239.0620 ,230.2680 ,225.7345 ,254.6835 ,228.5045 ,220.5875 ,237.8340 ,238.6425 ,&
                       &252.5790 ,225.2905 ,248.9000 ,228.2810 ,226.6295 ,228.8615 ,235.1585 ,240.7995 ,241.2835 ,231.7500 ,&
                       &242.2305 ,239.7345 ,235.0135 ,228.6795 ,227.8125 ,256.0970 ,237.5790 ,239.1935 ,226.6450 ,237.8210 ,&
                       &228.9940 ,227.8190 ,238.5620 ,224.2975 ,244.2075 ,250.0070 ,232.3640 ,231.7870 ,229.7300 ,225.5275 ,&
                       &228.2780 ,249.7050 ,220.8850 ,238.1190 ,246.7635 ,241.2380 ,230.8350 ,241.3450 ,227.6035 ,242.7370 ,&
                       &226.0710 ,250.5640 ,223.9475 ,228.4740 ,220.9040 ,228.4565 ,242.7830 ,224.6920 ,249.2935 ,240.8595 ,&
                       &257.5725 ,241.7585 ,241.4165 ,243.8925 ,231.9915 ,221.3555 ,236.0420 ,254.1745 ,247.8035 ,249.5670 ,&
                       &210.6215 ,266.3070 ,235.9285 /)
      ZPRED2(1:83) = (/ 254.5255 ,250.8515 ,261.1530 ,262.2565 ,257.6870 ,257.4200 ,251.0820 ,264.2585 ,252.7535 ,267.0105 ,&
                       &239.0535 ,257.3815 ,243.6780 ,245.8415 ,249.7615 ,262.6250 ,261.7185 ,249.8385 ,260.1185 ,266.0455 ,&
                       &261.0005 ,254.4635 ,262.5900 ,250.3860 ,252.4505 ,253.6920 ,256.0985 ,269.1740 ,267.9095 ,250.3500 ,&
                       &267.8705 ,260.8250 ,264.2440 ,252.8815 ,256.6445 ,267.2175 ,255.7875 ,267.2975 ,252.3920 ,248.5575 ,&
                       &256.5170 ,255.7665 ,253.0890 ,249.2860 ,254.5450 ,254.4190 ,258.4210 ,246.5355 ,257.4255 ,256.8010 ,&
                       &250.3020 ,269.0030 ,252.1125 ,266.4655 ,260.4835 ,258.0755 ,261.2085 ,265.4190 ,254.6665 ,265.6240 ,&
                       &249.1360 ,260.6410 ,254.4180 ,253.8130 ,251.1980 ,253.3725 ,280.4645 ,255.8310 ,259.1615 ,263.2200 ,&
                       &292.9500 ,274.1670 ,269.9870 ,284.4255 ,259.8285 ,238.3495 ,239.5515 ,268.9025 ,253.5280 ,273.2605 ,&
                       &230.6445 ,295.7265 ,258.4835 /)
      DO IOBS=1, KLEN
        ZDIFFMIN=99999_JPRB
        DO JPROF=1, 83
          ZDIFF_1 = (PTQOPP5(IOBS,2,JP_T) - ZPRED1(JPROF))**2
          ZDIFF_2 = (PTQOPP5(IOBS,3,JP_T) - ZPRED2(JPROF))**2
          IF (ZDIFF_1 + ZDIFF_2 < ZDIFFMIN) THEN
            ZDIFFMIN = ZDIFF_1 + ZDIFF_2
            JDIFFMIN = JPROF
          ENDIF
        ENDDO
        PTQOPP5(IOBS,1,JP_T) = ZTTOP(JDIFFMIN)
      ENDDO
    ENDIF
  ENDIF
ENDIF

!*          1.6   Perform the post-processing of 2M temperature and humidity.
!                 A)  T2M is taken equal to T(NFLEVG): Lowest model level,
!                 B) HU2M is taken equal to HU(NLSAT): Lowest TOVS level.

PT2M5(1:KLEN)=PTF5(1:KLEN,NFLEVG)
PQ2M5(1:KLEN)=PTQOPP5(1:KLEN,NLSAT,JP_Q)

!*          1.7   Find out pressure at the 'station height' of each
!                 TOVS location. The post processing routine for Mean
!                 Sea Level Pressure is used.

WHERE(POROGOB(1:KLEN) == RMDI)
  ZORDIF(1:KLEN) = 0.0_JPRB
ELSEWHERE
  ZORDIF(1:KLEN) = POROG5(1:KLEN)-POROGOB(1:KLEN)
ENDWHERE
CALL PPPMER(KDLEN,1,KLEN,PPRESH5(1,NFLEVG),ZORDIF,PTSTAR5,PT05,PPS5)

!*          1.8   If any of the 43 levels are within 20 mbar of the
!                 surface, add a correction to the temperature at that
!                 level to make sure that the level temperature
!                 approaches (sinuously) the near-surface (2M)
!                 temperature as surface pressure approaches that level
!                 pressure. do the same for humidity.
!                 Define domaine (ZPSINFL) in wich Ps has an influence
!                 on level temp. Linear weight (ZA5) is a function of
!                 Ps (and P)

ZPSINFL=2000._JPRB
DO JLEV = 1,NLSAT
  DO JOBS = 1,KLEN
    ZDP5=PPS5(JOBS)-RADPRE(JLEV)
    IF(ABS(ZDP5) < ZPSINFL) THEN
      ZA5=0.5_JPRB*(1.0_JPRB+SIN(RPI/ZPSINFL*(ZDP5-ZPSINFL*0.5_JPRB)))
      ZA5=MAX(ZA5,0.0001_JPRB)
      PTQOPP5(JOBS,JLEV,JP_T)=ZA5*PTQOPP5(JOBS,JLEV,JP_T)+(1.0_JPRB-ZA5)*PT2M5(JOBS)
      PTQOPP5(JOBS,JLEV,JP_Q)=ZA5*PTQOPP5(JOBS,JLEV,JP_Q)+(1.0_JPRB-ZA5)*PQ2M5(JOBS)
    ENDIF
  ENDDO
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HRADP',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HRADP
