MODULE BATOR_INIT_MOD

USE PARKIND1, ONLY     : JPIM, JPRD, JPIB
USE YOMHOOK, ONLY      : LHOOK, DR_HOOK
USE BATOR_MODULE, ONLY : TS_SSMIS, TS_IASI, TS_SSMI, TS_AMSUA, TS_GEOWIND, TS_CRIS, &
                       & TS_AMSUB, TS_HIRS, TS_AIRS, TS_ATMS, TS_SEVIRI, SATOBSSEL,HRADARSEL, &
                       & SATOBSSID, SATOBSSURF, SATOBSSENS, SATOBSWIND, nmxsat, TS_MWRI,&
                       & TS_GMI, NSeviri,NSevSel, HODIM, HMTVZA,HMTVZASEL,&
                       & inbobs, zdataloc, inbpool, nciotp, zsampl_radar, &
                       & abor1, NetConfig, INbTypeNetcdf, hdfconfig, INbTypeHdf5,&
                       & INbTypeBufr, tconfig, TS_Gpssol,INbAllowedGpssol,GpssolMethod,&
<<<<<<< HEAD
                       & SynopPsMethod,&
=======
>>>>>>> mf-CY46T1_bf.02
                       & zent, ncinlv, ncioch, zwagon, ncivnm, &
                       & batnam, batout,  inbslot, ndate, MinSeviriSatid,MaxSeviriSatid, &
                       & MinMtvzaSatid, MaxMtvzaSatid, &
                       & idatdeb, idatfin, nreso, ncietm, ncidat, itnbopo, &
                       & inbotp, sigmao_coef, NScaWSolMax_DcdAscat, NReadMode_SatobFreq, LSCAT_REORDER,&
<<<<<<< HEAD
                       & llprint, ectero, nfreq_sev, nfreqvert_tphr, nlon_grib, nlat_grib, &
=======
                       & llprint, ectero, nfreqvert_tphr, &
>>>>>>> mf-CY46T1_bf.02
                       & lscat_uvbycell, ecterr_ascat25_uvbycell, ecterr_oscat50_uvbycell, &
                       & ecterr_hscat50_uvbycell, ecterr_rscat50_uvbycell, ecterr_sscat50_uvbycell,&
                       & nulobi, nulfln, ipactif, ippassif, nabsi, rabsi, ratmsz, ratmsz, &
                       & rdtdz, ncisid, ncilon, ncilat, ncirln, ncilbo, ncilet, nabso, rabso, &
                       & radians, rcoef, ratmst, ratmsp, prpaob, ncialt, ncirfl, ncistd, &
                       & ncitla, ncitlo, ncizon, ncippp, nciprl, ncivar, nciflg, ref_stat, &
                       & jpxrads, naeolus_hdrperbrc, idx_aeolus_hdr, idx_aeolus_hdr_cal, &
                       & idx_aeolus_1b, idx_aeolus_2b, idx_aeolus_auxmet, naeolus_variable, &
                       & naeolus_spectrometer, naeolus_tripod_corr, LVARBC_APD, &
                       & llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3, NbGpsroMaxLevels, &
                       & NbTempMaxLevels,TempSondOrTraj,TempSondSplit, NbMinLevelHr, &
                       & ElimTemp0, ElimPilot0, LPacome, Origine,&
                       & LPERTOBS, NMEMBER, SATMINALTI,  &
                       & FORCE_MTD_POOL_BALANCE, PACKETSIZE_POOL_BALANCE, &
                       & LATMS_MANDATORY_AVG, LSSMIS_MANDATORY_AVG, &
                       & LAMSUB_MANDATORY_AVG, LSAPHIR_MANDATORY_AVG
USE BATOR_IMPR_MOD, ONLY : BATOR_IMPRINIT
USE BATOR_POOL_BALANCE_MOD, ONLY  : POOL_BALANCE_INIT, POOL_BALANCE_NOBS, POOL_BALANCE_IOBS_NPOOL
USE YOMCOCTP, ONLY     : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT, NPAOB, NSCATT, &
                       & NSCAT3SQ, NSCAT6SQ, NRADAR, NGTHRB, NSRSCD, NATSCD, NSHTCD, &
                       & NROCSH, SUCOCTP
USE YOMCMA, ONLY       : NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMERSCA, ONLY     : ASCAT_XYGRID
USE YOMOBS, ONLY       : LMKCMARPL
USE YOMCST, ONLY       : RPI, RD, RG
USE VARNO_MODULE, ONLY : VARNO
USE YOMLUN, ONLY       : NULNAM, NULOUT
use BATOR_DATETIME_MOD, ONLY : TDate,ReturnDateArray
                         
IMPLICIT NONE
!------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    05/2004
!-------------------------------------------------------------
!   bator_initloc : initialisation des variables bator
!   bator_initgene : calcul des dimensions de tableaux
!                    init tslot, decompte, sst
!   bator_initsoh : 
!=============================================================

CONTAINS

SUBROUTINE bator_initloc

!-------------------------------------------------------------
!  Modifications
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!  20/05/1999 : Puech D. : CY20 : NO1DVLV=43 (40)  NO1DVVA=7 (5)
!  20/07/1999 : Puech D. : mise a jour partie opt. loco pour tovs
!  29/07/1999 : Puech D. : init NCD1SOH   NCD1IS -> NCD1NIS
!  04/08/1999 : Puech D. : init NCD1NAT (atovs)
!      introduction LATPASS, LAT1DVA, LAT1DSL, LAT1DUL, LATBICO
!  27/10/1999 : Ph. Caille  util. TEMPDROPs, EUROPROFILs et PROFILERs
!  07/12/1999 : Ph. Caille  util. PILOTMOBILs
!  22/02/1999 : Puech D. : modif init ECTERO airep/tempe  temp/tempe
!  30/03/2010 F. GUILLAUME : initialisation de NULNAM
!  15/01/2015 Guillaume F. : adding NbMinLevelHr
!  31/03/2015 F. Guillaume : addin ElimTemp0 and ElimPilot0
!  08/04/2015 F.Guillaume  : adding LPacome and Origine
!-------------------------------------------------------------
! Modifications  ODB
!  18/01/2000 : Puech D. : utilisation des yom arpege
!         -> bator_init, bator_initarp
!  10/04/2007 : Trojakova A. : initialization of NLON_GRIB,NLAT_GRIB
!                              and case sevb 
!  04/10/2007 : Samuel Westrelin : ajout ECTERO(NPAOB,vent surface et altitude)
!  08/07/2010 : F. Guillaume : rajout de INbTypeObs (nombre de types dans param.cfg)
!  01/07/2011 : F. Guillaume : adding GpssolMethod
!  28/11/2011 : F. Guillaume : adding llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3
!                              and NbMaxLevel (used to decode gpsro data)
!  22/02/2012 : F.Guillaume  : adding NbTempMaxLevels and TempSondOrTraj
!  07/03/2012 : C. Payan : ECTERO(NSCATT,codtyp,v:u,1) added, base 38_main
!  03/04/2014 : F.Guillaume  : adding PaobProdList & PaobDomain
!  07/05/2014 : C. Payan : adding Himawari-8/9 (HTG) GEOWIND + light cleaning
!  27/04/2015 : C. Payan : ECTERO(NSCATT,codtyp,v:u,idx@instrument) added for H/RSCAT, base 41t1
!  01/07/2011 : E. Whelan    : adding SynopPsMethod
!-------------------------------------------------------------


<<<<<<< HEAD
  REAL(KIND=JPRB)     :: Z_VAL
  REAL(KIND=JPRB)     :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)  :: xx, iretalloc, iret
=======
  REAL(KIND=jprd)     :: Z_VAL
  REAL(KIND=jprd)     :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)  :: xx, iretalloc, iret,JLEV
>>>>>>> mf-CY46T1_bf.02

#include "bator_namelist.nam.h"

!#include "posnam.intfb.h"
#include "sucmad1.intfb.h"
#include "sudyncore.intfb.h"
#include "sucst.intfb.h"

! - 0 -  declarations et initialisations
!--------------------------------------------

! unites logiques
  IF (LHOOK) CALL DR_HOOK('BATOR_INITLOC',0,ZHOOK_HANDLE)
  BATOUT   = 6     
  NULOBI   = 11
  NULFLN   = 13
  BATNAM   = NULNAM

! ------ init arpege ------------------------
  open (BATNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED',ERR=904)
  call SETCOMCM(NULOUT)           ! yomcma
  call SUCOCTP(NULOUT)            ! yomcoctp
  call SUCMAD1                    ! yomcmddr
  call SUDYNCORE                  ! yomdyncore
  call SUCST(NULOUT,20000101,0,0) ! yomcst
  close(BATNAM)

!--------PASSIF/ACTIF-------------------------------
  IPACTIF(:)            = 0 
  IPPASSIF(:)           = 0
  IPPASSIF(VARNO%PWC)   = 1   ! eau precipitable
  IPPASSIF(VARNO%RR)    = 1   ! RR
  IPPASSIF(VARNO%N)     = 1   ! nebulosite totale
  IPPASSIF(VARNO%SFALL) = 1   ! quantite de neige

! constantes yomnumc
  RADIANS = RPI / 180.

! init yomdirs
  NO1DVLV = 43; NO1DVVA = 7 ; NO1DVSLV = 16   ! tovs pre-processes
  NO1DVLVS = 40; NO1DVVAS = 7 ; NO1DSLVS = 15 ! ssmi

! constante interne liee a yomcst
  RCOEF = RD * LOG(10._JPRD) / RG

! tableaux et constantes atmosphere standard
! RATMSZ : altitude du changement de gradient vertical de temperature
! RATMSP : pression a cette altitude
! RATMST : temperature a cette meme altitude
! RDTDZ  : gradient vertical de temperature au-dessus de cette altitude
!-------------------------------------------------------------------
! calcul ratmst, ratmsp
!    ratmst(1)    = 288.15
!    ratmsp(1)    = 101325.
!    do j=1,JPNVAS-1
!     zzdt=rdtdz(j)
!     zzdz=ratmsz(j+1)-ratmsz(j)
!     if (zzdt.ne.0.) then
!       ratmst(j+1)=ratmst(j)+zzdt*zzdz
!       ratmsp(j+1)=ratmsp(j)*(1.+zzdt*zzdz/ratmst(j))**(-rg/rd/zzdt)
!     else
!       ratmst(j+1)=ratmst(j)
!       ratmsp(j+1)=ratmsp(j)*exp(-rg/rd/ratmst(j)*zzdz)
!     endif
!   enddo
!-------------------------------------------------------------------
  RATMSZ(1:9)=(/     0._JPRD,  11000._JPRD,  20000._JPRD,  32100._JPRD, &
              & 47400._JPRD,  51400._JPRD,  71700._JPRD,  85700._JPRD, &
              & 100000._JPRD /)  
  RDTDZ(1:9) =(/  -6.5E-3_JPRD,       0._JPRD,    1.E-3_JPRD, &
              & 2.75E-3_JPRD,       0._JPRD, -2.75E-3_JPRD, &
              & -1.97E-3_JPRD,       0._JPRD,       0._JPRD /)  
  RATMST(1:9)=(/  288.15_JPRD , 216.65_JPRD , 216.65_JPRD, 228.75_JPRD, &
              & 270.825_JPRD, 270.825_JPRD, 215._JPRD  , 187.42_JPRD, &
              & 187.42_JPRD /)  
  RATMSP(1:9)=(/  101325._JPRD             , 22632.84416564186_JPRD , 5475.256102080419_JPRD, &
              & 855.242499193597_JPRD,    104.993475601419_JPRD,   63.391525334372_JPRD, &
              & 3.602902265547_JPRD,      0.333210677676_JPRD,    0.024586801041_JPRD /)  

! niveaux paob
  PRPAOB(1:3)=(/ 99000._JPRD, 96500._JPRD, 93500._JPRD /)

! altitude minimale pour un satellite (m)
  SATMINALTI = 90000._JPRD

! init pointeurs fichier oulan
  NCILET   =   12 + 3 ! longueur partie fixe entete obs (nb valeurs) + lamflag
  NCILBO   =    5  ! longueur d'un wagon (nb valeurs)
  NCIRLN   =    1
  NCIOTP   =    2
  NCIOCH   =    3
  NCILAT   =    4
  NCILON   =    5
  NCIDAT   =    6
  NCIETM   =    7
  NCISID   =    8
  NCIALT   =    9
  NCINLV   =   10
  NCIRFL   =   11
  NCISTD   =   12
  NCITLA   =   13  ! pointeur lamflag
  NCITLO   =   14  ! pointeur lamflag
  NCIZON   =   15
  NCIVNM   =    1
  NCIPPP   =    2
  NCIPRL   =    3
  NCIVAR   =    4
  NCIFLG   =    5

! init des tableaux statistiques
!-------------------------------------------------------------------
!  ref_stat( 1:10,2)=(/8.0,8.2,8.6,9.0,9.4,9.9,11.5,12.8,14.4,16.4/)
!  ref_stat(11:20,2)=(/17.7,19.2,22.6,25.,27.4,30.,33.,35.5,40. /)
!  do ji=1,JPNVS
!    ref_stat(ji,2)=RG * ref_stat(ji,2)
!    ref_stat(ji,3)=0.5 * (RD*ref_stat(ji,3)/ref_stat(ji,2))**2
!    ref_stat(ji,4)=REAL(NINT(ref_stat(ji,5)*100.)) * 0.01
!    ref_stat(ji,5)=ref_stat(ji,2)/ref_stat(ji,4)*ROMEGA)
!    ref_stat(ji,6)=REAL(NINT(ref_stat(ji,6)*0.0001)) * 10000.
!-------------------------------------------------------------------
 
  REF_STAT( 1:19,1)=(/100000._JPRD, 95000._JPRD, 90000._JPRD, &
                    & 85000._JPRD, 80000._JPRD, 70000._JPRD, 60000._JPRD, &
                    & 50000._JPRD, 40000._JPRD, 30000._JPRD, 25000._JPRD, &
                    & 20000._JPRD, 15000._JPRD, 10000._JPRD,  7000._JPRD, &
                    & 5000._JPRD,  3000._JPRD,  2000._JPRD,  1000._JPRD /)  
  REF_STAT( 1:19,2)=(/  78.45_JPRD,  80.41_JPRD,  84.34_JPRD, &
                    & 88.26_JPRD,  92.18_JPRD,  97.09_JPRD, 112.78_JPRD, &
                    & 125.53_JPRD, 141.22_JPRD, 160.83_JPRD, 173.58_JPRD, &
                    & 188.29_JPRD, 221.63_JPRD, 245.17_JPRD, 268.70_JPRD, &
                    & 294.20_JPRD, 323.62_JPRD, 348.14_JPRD, 392.27_JPRD /)  
  REF_STAT( 1:19,3)=(/   1.90_JPRD,   1.80_JPRD,   1.70_JPRD, &
                    & 1.60_JPRD,   1.50_JPRD,   1.40_JPRD,   1.40_JPRD, &
                    & 1.40_JPRD,   1.40_JPRD,   1.50_JPRD,   1.60_JPRD, &
                    & 1.70_JPRD,   1.80_JPRD,   1.90_JPRD,   2.00_JPRD,  &
                    & 2.10_JPRD,   2.20_JPRD,   2.30_JPRD,   2.40_JPRD /)  
  REF_STAT( 1:19,4)=(/   2.50_JPRD,   2.50_JPRD,   2.50_JPRD, &
                    & 2.60_JPRD,   2.70_JPRD,   2.80_JPRD,   3.20_JPRD, &
                    & 3.50_JPRD,   3.90_JPRD,   4.20_JPRD,   4.40_JPRD, &
                    & 4.60_JPRD,   4.60_JPRD,   4.60_JPRD,   4.60_JPRD,  &
                    & 4.70_JPRD,   5.00_JPRD,   5.20_JPRD,   5.40_JPRD /)  
  REF_STAT( 1:19,5)=(/  24.17_JPRD,  20.64_JPRD,  16.74_JPRD, &
                    & 13.54_JPRD,  10.91_JPRD,   8.57_JPRD,   6.35_JPRD, &
                    & 5.13_JPRD,   4.05_JPRD,   3.58_JPRD,   3.50_JPRD, &
                    & 3.36_JPRD,   2.72_JPRD,   2.47_JPRD,   2.28_JPRD,  &
                    & 2.10_JPRD,   1.90_JPRD,   1.80_JPRD,   1.54_JPRD /)  
  REF_STAT( 1:19,6)=(/ 430000_JPRD, 440000_JPRD, 460000_JPRD, &
                    & 470000_JPRD, 470000_JPRD, 480000_JPRD, 480000_JPRD, &
                    & 490000_JPRD, 500000_JPRD, 530000_JPRD, 540000_JPRD, &
                    & 560000_JPRD, 660000_JPRD, 730000_JPRD, 800000_JPRD,  &
                    & 860000_JPRD, 890000_JPRD, 920000_JPRD,1000000_JPRD /)  

  ECTERO(:,:,:,:) = RABSO
  Z_VAL=8.0_JPRD * RG
! ECTERO(iotp, istp, ivnm, niveau)   istp=1,2 pour synop   1 � 5 pour satob  cf ecrerrstat
! SYNOP : variables initialisees 1, 11, 39, 41, 42, 58, 80, 92 - non init. 7, 91
  ECTERO(NSYNOP,:,1,1)=Z_VAL                                         ! geopotentiel    itsp=1 ou 2 (ship)
<<<<<<< HEAD
  ECTERO(NSYNOP,:,39,1)=1.4_JPRB                                     ! temperatures    itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,1,41:42,1)=2.0_JPRB                                  ! vents  itsp=1
  ECTERO(NSYNOP,2,41:42,1)=3.0_JPRB                                  ! vents  itsp=2 (ship)
  ECTERO(NSYNOP,:,58,1)=0.1_JPRB                                     ! humidite        itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,80,1)=0.1_JPRB ; ECTERO(NSYNOP,:,92,1)=0.1_JPRB    ! RR, q neige     itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,11,1)=1.5_JPRB                                     ! Ts  itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,110,1)=80.0_JPRB                                   ! Ps:itsp=1 ou 2 (ship)
=======
  ECTERO(NSYNOP,:,39,1)=1.4_JPRD                                     ! temperatures    itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,1,41:42,1)=2.0_JPRD                                  ! vents  itsp=1
  ECTERO(NSYNOP,2,41:42,1)=3.0_JPRD                                  ! vents  itsp=2 (ship)
  ECTERO(NSYNOP,:,58,1)=0.1_JPRD                                     ! humidite        itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,80,1)=0.1_JPRD ; ECTERO(NSYNOP,:,92,1)=0.1_JPRD    ! RR, q neige     itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,11,1)=1.5_JPRD                                     ! Ts  itsp=1 ou 2 (ship)
>>>>>>> mf-CY46T1_bf.02

! AIREP : variables initialisees 2, 3, 4
  ECTERO(NAIREP,1,2,1:19)=(/ 1.4_JPRD, 1.3_JPRD, 1.2_JPRD, 1.1_JPRD, &    ! airep tempe
                           & 1.0_JPRD, 1.0_JPRD, 1.0_JPRD, 1.0_JPRD, 1.0_JPRD, 1.1_JPRD,  &
                           & 1.1_JPRD, 1.2_JPRD, 1.3_JPRD, 1.4_JPRD, 1.5_JPRD, 1.6_JPRD, &
                           & 1.7_JPRD, 1.8_JPRD, 2.1_JPRD /)
 !  ECTERO(NAIREP,1,2,1:19) = ECTERO(NAIREP,1,2,1:19) / 1.1_JPRD
  ECTERO(NAIREP,1,3,1:19)=(/ 2.3_JPRD, 2.3_JPRD, 2.3_JPRD, 2.2_JPRD, &  ! airep vent
                           & 2.2_JPRD, 2.3_JPRD, 2.4_JPRD, 2.5_JPRD, 2.7_JPRD, 3.0_JPRD, &
                           & 3.1_JPRD, 3.1_JPRD, 3.1_JPRD, 3.1_JPRD, 3.1_JPRD, 3.1_JPRD, &
                           & 3.2_JPRD, 3.3_JPRD, 3.8_JPRD /)
  ECTERO(NAIREP,1,4,1:19) = ECTERO(NAIREP,1,3,1:19)

! NSATOB : variables initialisees 3, 4
  DO JLEV=1,19
    ECTERO(NSATOB,1,3,JLEV)=REF_STAT(JLEV,4)*1.1_JPRD  ! Meteosat
    ECTERO(NSATOB,2,3,JLEV)=REF_STAT(JLEV,4)*1.1_JPRD  ! Goes
    ECTERO(NSATOB,3,3,JLEV)=REF_STAT(JLEV,4)*1.3_JPRD  ! sat. japonais
    ECTERO(NSATOB,4,3,JLEV)=REF_STAT(JLEV,4)*1.4_JPRD  ! sat. indien
    ECTERO(NSATOB,5,3,JLEV)=REF_STAT(JLEV,4)*1.5_JPRD  ! autre
  ENDDO
  ECTERO(NSATOB,:,4,1:19)=ECTERO(NSATOB,:,3,1:19)
  ECTERO(NSATOB,1,2,1:19)=(/ 1.7_JPRD, 1.6_JPRD, 1.5_JPRD, 1.4_JPRD, &  ! Meteosat
                          & 1.4_JPRD, 1.3_JPRD, 1.3_JPRD, 1.3_JPRD, 1.3_JPRD, 1.4_JPRD, &
                          & 1.5_JPRD, 1.5_JPRD, 1.6_JPRD, 1.6_JPRD, 1.6_JPRD, 1.7_JPRD, &
                          & 1.8_JPRD, 1.9_JPRD, 2.0_JPRD /)
  ECTERO(NSATOB,2,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! Goes
  ECTERO(NSATOB,3,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! sat. japonais
  ECTERO(NSATOB,4,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! sat. indien
  ECTERO(NSATOB,5,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! autre

! DRIBU (buoy) : variables initialisees 1, 11, 39, 41, 42
  ECTERO(NDRIBU,1,1,1)=Z_VAL                                       ! geopotentiel    buoy
<<<<<<< HEAD
  ECTERO(NDRIBU,1,39,1)=1.4_JPRB                                   ! temperature
  ECTERO(NDRIBU,1,41:42,1)=3.0_JPRB                                ! vents
  ECTERO(NDRIBU,1,11,1)=1.5_JPRB                                   ! Ts
  ECTERO(NDRIBU,1,110,1)=80.0_JPRB                                 ! Ps
=======
  ECTERO(NDRIBU,1,39,1)=1.4_JPRD                                   ! temperature
  ECTERO(NDRIBU,1,41:42,1)=3.0_JPRD                                ! vents
  ECTERO(NDRIBU,1,11,1)=1.5_JPRD                                   ! Ts
>>>>>>> mf-CY46T1_bf.02

! TEMP : variables initialisees 1, 2, 3, 4, 11, 29, 39, 41, 42, 58   non initialise : 7, 11
  ECTERO(NTEMP,1,1,1:19)=(/  8.0_JPRD,  8.2_JPRD,  8.6_JPRD, &            ! geopotentiel
                         & 9.0_JPRD,  9.4_JPRD,  9.9_JPRD, 11.4_JPRD, 12.7_JPRD, &
                         & 14.0_JPRD, 16.0_JPRD, 15.7_JPRD, 17.2_JPRD, 20.1_JPRD, &
                         & 22.0_JPRD, 24.4_JPRD, 27.0_JPRD, 30.0_JPRD, 31.5_JPRD, &
                         & 36.0_JPRD /)  
  ECTERO(NTEMP,1,1,:)=ECTERO(NTEMP,1,1,:)*RG
  ECTERO(NTEMP,1,2,1:19)=(/ 1.0_JPRD, 0.95_JPRD, 0.9_JPRD, 0.85_JPRD, &    ! tempes
                         & 0.8_JPRD, 0.7_JPRD, 0.6_JPRD, 0.6_JPRD, 0.7_JPRD, 0.8_JPRD, &
                         & 0.8_JPRD, 0.9_JPRD, 0.9_JPRD, 1.0_JPRD, 1.0_JPRD, 1.1_JPRD, &
                         & 1.1_JPRD, 1.2_JPRD, 1.5_JPRD /)
  ECTERO(NTEMP,1,2,1:19) = ECTERO(NTEMP,1,2,1:19) * 1.3_JPRD
  ECTERO(NTEMP,1,39,1:19) = ECTERO(NTEMP,1,2,1:19)
  ECTERO(NTEMP,1,3,1:19)=(/ 2.1_JPRD, 2.1_JPRD, 2.1_JPRD, 2.2_JPRD, &  ! vents
                         & 2.2_JPRD, 2.2_JPRD, 2.3_JPRD, 2.4_JPRD, 2.5_JPRD, 2.6_JPRD, &
                         & 2.7_JPRD, 2.8_JPRD, 2.8_JPRD, 2.9_JPRD, 2.9_JPRD, 2.9_JPRD, &
                         & 3.0_JPRD, 3.1_JPRD, 3.8_JPRD /)
  ECTERO(NTEMP,1,4,1:19) = ECTERO(NTEMP,1,3,1:19)
  ECTERO(NTEMP,1,41,1:19) = ECTERO(NTEMP,1,3,1:19)
  ECTERO(NTEMP,1,42,1:19) = ECTERO(NTEMP,1,3,1:19)
  ECTERO(NTEMP,1,29,:) = 0.12_JPRD                           ! temp hum relative
  ECTERO(NTEMP,1,58,:) = 0.12_JPRD                           ! temp hum relative

! PILOT : variables initialisees 3, 4, 41, 42
  ECTERO(NPILOT,1,3,:) = ECTERO(NTEMP,1,3,:)     ! vents
  ECTERO(NPILOT,1,4,:) = ECTERO(NPILOT,1,3,:)
  ECTERO(NPILOT,1,41,:) = ECTERO(NTEMP,1,3,:)   
  ECTERO(NPILOT,1,42,:) = ECTERO(NTEMP,1,3,:)   

! PAOB : variables initialisees 1, 3, 4, 41, 42
  ECTERO(NPAOB,1,1,1) = 12.0 * RG   ! cyclone sur NPABCD
  ECTERO(NPAOB,1,1,2) = 20.0 * RG
  ECTERO(NPAOB,1,1,3) = 32.0 * RG
  ECTERO(NPAOB,1,1,4) = 40.0 * RG
  ECTERO(NPAOB,1,3,:) = ECTERO(NTEMP,1,3,:)     ! vents
  ECTERO(NPAOB,1,4,:) = ECTERO(NTEMP,1,4,:)
  ECTERO(NPAOB,1,41,:) = ECTERO(NTEMP,1,41,:)
  ECTERO(NPAOB,1,42,:) = ECTERO(NTEMP,1,42,:)

! SCATT : variables initialization 125, 124
 !DEFAULT
<<<<<<< HEAD
  ECTERO(NSCATT,:,124:125,:)    = 1.80_JPRB !default sigmao value from global tuning; only for (u/v) onwards cy37t1_bf 
=======
  ECTERO(NSCATT,:,124:125,:)    = 1.80_JPRD !default sigmao value from global tuning; only for (u/v) onwards cy37t1_bf 
>>>>>>> mf-CY46T1_bf.02
  LSCAT_UVBYCELL(:)=.FALSE.
 !ASCAT wind errors, NSCAT3, 1st idx of last dim of ECTERO
  !mean errors depending on u/v components (ARPEGE frame)
  ECTERO(NSCATT,NSCAT3SQ,125,1) = 1.39_JPRD !u (o-g)
  ECTERO(NSCATT,NSCAT3SQ,124,1) = 1.54_JPRD !v
  !ratio(error(u)) = f(cellno), cellno=1,42,1
  ECTERR_ASCAT25_UVBYCELL(:,125) = &
    & (/0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,  &
    &   0.98_JPRD,0.99_JPRD,0.99_JPRD,0.99_JPRD,0.99_JPRD,0.99_JPRD,  &
    &   1.00_JPRD,1.00_JPRD,1.01_JPRD,1.01_JPRD,1.02_JPRD,1.03_JPRD,  &
    &   1.03_JPRD,1.04_JPRD,1.05_JPRD,1.05_JPRD,1.04_JPRD,1.03_JPRD,  &
    &   1.03_JPRD,1.02_JPRD,1.01_JPRD,1.01_JPRD,1.00_JPRD,1.00_JPRD,  &
    &   0.99_JPRD,0.99_JPRD,0.99_JPRD,0.99_JPRD,0.99_JPRD,0.98_JPRD,  &
    &   0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD/)
  !ratio(error(v)) = f(cellno), cellno=1,42,1
  ECTERR_ASCAT25_UVBYCELL(:,124) = &
    & (/0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,  &
    &   0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.99_JPRD,0.99_JPRD,  &
    &   1.00_JPRD,1.01_JPRD,1.01_JPRD,1.02_JPRD,1.03_JPRD,1.03_JPRD,  &
    &   1.04_JPRD,1.04_JPRD,1.04_JPRD,1.04_JPRD,1.04_JPRD,1.04_JPRD,  &
    &   1.03_JPRD,1.03_JPRD,1.02_JPRD,1.01_JPRD,1.01_JPRD,1.00_JPRD,  &
    &   0.99_JPRD,0.99_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,  &
    &   0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD,0.98_JPRD/)  
 !OSCAT1 (OceanSat-2) wind errors, NSCAT6, 1st idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,1) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,1) = idem !v
  !ratio(error(u/v)) = f(cellno), cellno=1,36,1
  !ECTERR_OSCAT50_UVBYCELL(:,125) = 1.00_JPRD !default values: !46t1 onwards, used for OSCAT3 (OceanSat-3)
  !ECTERR_OSCAT50_UVBYCELL(:,124) = 1.00_JPRD !  no cross-track modulation
 !HSCAT wind errors, NSCAT6, 2nd idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,2) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,2) = idem !v
  !ratio(error(u)) = f(cellno), cellno=1,38,1
  ECTERR_HSCAT50_UVBYCELL(:,125) = 1.00_JPRD !default values:
  ECTERR_HSCAT50_UVBYCELL(:,124) = 1.00_JPRD !  no cross-track modulation
 !RSCAT wind errors, NSCAT6, 3rd idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,3) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,3) = idem !v
  !ratio(error(u)) = f(cellno), cellno=1,21,1
<<<<<<< HEAD
  ECTERR_RSCAT50_UVBYCELL(:,125) = 1.00_JPRB !default values:
  ECTERR_RSCAT50_UVBYCELL(:,124) = 1.00_JPRB !  no cross-track modulation
 !SSCAT wind errors, NSCAT6, 4th idx of last dim of ECTERO
=======
  ECTERR_RSCAT50_UVBYCELL(:,125) = 1.00_JPRD !default values:
  ECTERR_RSCAT50_UVBYCELL(:,124) = 1.00_JPRD !  no cross-track modulation
 !OSCAT2 (ScatSat-1) wind errors, NSCAT6, 4th idx of last dim of ECTERO
>>>>>>> mf-CY46T1_bf.02
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,4) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,4) = idem !v
  !ratio(error(u)) = f(cellno), cellno=1,38,1
<<<<<<< HEAD
  ECTERR_SSCAT50_UVBYCELL(:,125) = 1.00_JPRB !default values:
  ECTERR_SSCAT50_UVBYCELL(:,124) = 1.00_JPRB !  no cross-track modulation
=======
  ECTERR_SSCAT50_UVBYCELL(:,125) = 1.00_JPRD !default values:
  ECTERR_SSCAT50_UVBYCELL(:,124) = 1.00_JPRD !  no cross-track modulation
 !OSCAT3 (OceanSat-3) wind errors, NSCAT6, 5th idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,5) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,5) = idem !v
  !ratio(error(u)) = f(cellno), cellno=1,38,1
  ECTERR_OSCAT50_UVBYCELL(:,125) = 1.00_JPRD !default values:
  ECTERR_OSCAT50_UVBYCELL(:,124) = 1.00_JPRD !  no cross-track modulation
 !RFSCAT (CFOSAT) wind errors, NSCAT7, 1st idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT7SQ,125,1) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT7SQ,124,1) = idem !v
 !WindRad (FY-3E) wind errors, NSCAT8, 1st idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT8SQ,125,1) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT8SQ,124,1) = idem !v
>>>>>>> mf-CY46T1_bf.02
! RADAR : 
! RADAR : 
  ECTERO(NRADAR,1,192,:) = 1.5_JPRD
  ECTERO(NRADAR,1,195,:) = 1.5_JPRD

! init des tableaux pointeurs, compteurs de donnees
!-------------------------------------------------------------------
  INBOTP(:) = 0    ! nb d'obs par type d'obs

! init du nombre de stations radar
!---------------------------------
  JPXRADS = 0

! init NReadMode_SatobFreq: /1,2,other/=/wo namelist,with namelist,call abor1/
!------------------------------------------------------------------------------
  NReadMode_SatobFreq = 2_jpim

!--------NAMELIST ----------------------------------
! initialisation namelist

! lecture des namelists
  LLPRINT=.false.
  ZSAMPL_RADAR=5000.
  LVARBC_APD=.FALSE.

  LMKCMARPL(:,:)=.FALSE. ! init lmkcmarpl !VOIR coherence ds screening avec declaration commune
  LSCAT_REORDER(:)=.FALSE.
  ASCAT_XYGRID=25000._JPRD

  INbTypeBufr      = 0     ! nombre de blocs de donnees BUFR contenus dans param.cfg par defaut
  INbTypeNetcdf    = 0     ! nombre de blocs de donnees NETCDF contenus dans param.cfg par defaut
  InbTypeHdf5      = 0     ! nombre de blocs de donnees HDF5 contenus dans param.cfg par defaut
<<<<<<< HEAD

  SynopPsMethod    = 'ANY' ! method to select SYNOP pressure :
                           !'ANY'  read Ps, PMSL in that order
                           !'SFC'  read Ps only
                           !'MSL'  read PMSL only

=======
>>>>>>> mf-CY46T1_bf.02
!  INbAllowedGpssol = 500   ! nombre de GPSSOL autorise par defaut dans list.gpssol
  GpssolMethod     = 'NULL'! methode de selection des Gpssol : 'MEAN' pour moyenne/Timeslot,
                           !'CENT' pour l'obs la plus proche du centre du timeslot

  llignore_tpd      = .FALSE.   ! activate tangent point drift (gpsro)
  ll_applyqc1       = .TRUE.    ! see SUBROUTINE Gpsro in bator_decodbufr_mod.F90 
  ll_applyqc2       = .TRUE.    ! see SUBROUTINE Gpsro in bator_decodbufr_mod.F90
  ll_applyqc3       = .TRUE.    ! see SUBROUTINE Gpsro in bator_decodbufr_mod.F90
  NbGpsroMaxLevels  = 300       ! (gpsro max number of levels)

  NbTempMaxLevels = 8000   ! tempomm max number of levels
  TempSondOrTraj  = .TRUE. ! true = sondage vertical, false = trajectoire
  TempSondSplit   = .FALSE.! true = on coupe le radiosondage/timeslot, false = profil simple
                           ! si TempSondOrTraj = false, n'a aucun effet.
  ElimTemp0       = .TRUE. ! suppression des TEMP sans delta lat/lon/time si .TRUE.
  ElimPilot0      = .TRUE. ! suppression des PILOT sans delta lat/lon/time si .TRUE.
  NFREQVERT_TPHR  = 100
  NbMinLevelHr    = 200    ! nombre minimum de niveaux pour un temp HR

  LPacome         = .FALSE.! autorise les radome francais si .TRUE.
  Origine(1:20)   = -1     ! on rejette tous les radome francais par defaut

  FORCE_MTD_POOL_BALANCE = 0    ! Imposer la methode de repartition de charge
  PACKETSIZE_POOL_BALANCE = 64  ! Taille des packets pour la répartition de charge

! ----->> structure initialisation for each satellite sensor
!         default : no data will be extracted
  DO xx=-1,NMxSat
    TS_AMSUA(xx)%t_select   = SATOBSSEL(1,0,-9,-9,.FALSE.,15,-9,.TRUE.) 
    TS_AMSUA(xx)%t_satsid   = SATOBSSID(-9,.TRUE.) 
    TS_AMSUB(xx)%t_select   = SATOBSSEL(1,0,-9,-9,.FALSE.,5,-9,.TRUE.) 
    TS_AMSUB(xx)%t_satsens  = SATOBSSENS(-9,.TRUE.) 
    TS_ATMS(xx)%t_select    = SATOBSSEL(1,0,-9,-9,.FALSE.,22,-9,.TRUE.)
    TS_ATMS(xx)%t_satsens   = SATOBSSENS(-9,.TRUE.)
    TS_SSMIS(xx)%t_select   = SATOBSSEL(66,0,-9,-9,.FALSE.,24,-9,.TRUE.) 
    TS_SSMIS(xx)%t_satsid   = SATOBSSID(-9,.TRUE.) 
    TS_SSMI(xx)%t_select    = SATOBSSEL(1,0,-9,-9,.FALSE.,7,-9,.TRUE.) 
    TS_SSMI(xx)%t_satsid    = SATOBSSID(-9,.TRUE.) 
    TS_SSMI(xx)%t_surf      = SATOBSSURF(.FALSE.,.TRUE.) 
    TS_HIRS(xx)%t_select    = SATOBSSEL(1,0,-9,-9,.FALSE.,19,-9,.TRUE.) 
    TS_IASI(xx)%t_select    = SATOBSSEL(0,0,-9,-9,.FALSE.,500,-9,.TRUE.) 
    TS_CRIS(xx)%t_select    = SATOBSSEL(0,0,-9,-9,.FALSE.,331,-9,.TRUE.)
    TS_AIRS(xx)%t_select    = SATOBSSEL(2,0,-9,-9,.FALSE.,324,-9,.TRUE.) 
    TS_GEOWIND(xx)%t_select = SATOBSWIND('TBD',0,.FALSE.,-9,-9,.TRUE.)
    TS_SEVIRI(xx)%t_select  = SATOBSSEL(0,0,-9,-9,.FALSE.,12,-9,.TRUE.)
    TS_SEVIRI(xx)%t_satsens = SATOBSSENS(-9,.TRUE.)
    TS_GMI(xx)%t_select     = SATOBSSEL(1,0,-9,-9,.FALSE.,9,-9,.TRUE.)
    TS_GMI(xx)%t_satsens    = SATOBSSENS(-9,.TRUE.)
    TS_MWRI(xx)%t_select    = SATOBSSEL(1,0,-9,-9,.FALSE.,10,-9,.TRUE.)
    TS_MWRI(xx)%t_satsens   = SATOBSSENS(-9,.TRUE.)
  ENDDO

  TS_GEOWIND(:)%t_select%QiTemplate(254) = 3
  TS_GEOWIND(:)%t_select%QiTemplate(34) = 3
  TS_GEOWIND(:)%t_select%QiTemplate(160) = 2
  TS_GEOWIND(:)%t_select%QiTemplate(173) = 2
  TS_GEOWIND(:)%t_select%QiTemplate(176) = 2

! switches to request a mandatory averaging of observations
  LATMS_MANDATORY_AVG = .False.
  LSSMIS_MANDATORY_AVG = .False.
  LAMSUB_MANDATORY_AVG = .False.
  LSAPHIR_MANDATORY_AVG = .False.

! Initialisation nombre max de solutions vent permis dans bator_lbufr_ascat
  NScaWSolMax_DcdAscat = 4_jpim !CP default value, onwards 38t1_op

! Initialisation du coefficient SIGMAO_COEF
  SIGMAO_COEF(:)=.9_JPRD

! Initialisation des variables de perturbation des observations
  LPERTOBS=.FALSE.
  NMEMBER=0

! Lecture des namelists BATOR
  open(batnam,file='NAMELIST',STATUS='OLD',FORM='FORMATTED',IOSTAT=iret)
  if (iret /= 0) then
    write(batout,'(/,"** WARNING - BATOR : fichier NAMELIST absent ou incorrect.",/)')
  else
    read(batnam,NML=NADIRS,IOSTAT=iret)                                      ! directives generales
    select case (iret)
    case (:-1)
      write(batout,'(/,"** WARNING - BATOR : NADIRS vide.",/)')
    case (1:)
      write(batout,'(/,"** WARNING - BATOR : NADIRS incorrecte.",/)')
    case default
      write(batout,'("*** INFO - BATOR : lecture namelist NADIRS OK.")')
    end select

    if (MinSeviriSatid == 0 .and. MaxSeviriSatid == 0) then
      write(batout,'(/,"*** INFO - BATOR : MinSeviriSatid and MaxSeviriSatid = 0.")')
    else
      if (MinSeviriSatid < 0 .or. MaxSeviriSatid < 0 .or. MaxSeviriSatid < MinSeviriSatid) then
        CALL Abor1("** ERROR : MinSeviriSatid ou MaxSeviriSatid incorrect")
      else
        allocate(NSeviri(MinSeviriSatid:MaxSeviriSatid),STAT=iretalloc)
        if (iretalloc /= 0) CALL Abor1("** ERROR : bator_initloc can't allocate NSeviri(:)")
      endif
    endif

    rewind(batnam)
    read(batnam, NML=NETCDF,IOSTAT=iret)                                     ! pour obs au format NETCDF
    select case (iret)
    case (:-1)
      write(batout,'(/,"** WARNING - BATOR : NETCDF vide.",/)')
    case (1:)
      write(batout,'(/,"** WARNING - BATOR : NETCDF incorrecte.",/)')
    case default
      write(batout,'("*** INFO - BATOR : lecture namelist NETCDF OK.")')
    end select

    if ( MinMtvzaSatid == 0 .and. MaxMtvzaSatid == 0) then
      write(batout,'(/,"*** INFO - BATOR : MinMtvzaSatid and MaxMtvzaSatid = 0.")')
    else
      if (MinMtvzaSatid < 0 .or. MaxMtvzaSatid < 0 .or. MaxMtvzaSatid < MinMtvzaSatid) then
        CALL Abor1("** ERROR : MinMtvzaSatid ou MaxMtvzaSatid incorrect")
      else
        allocate(HMtvza(MinMtvzaSatid:MaxMtvzaSatid),STAT=iretalloc)
        if (iretalloc /= 0) CALL Abor1("** ERROR : bator_initloc can't allocate HMtvza(:)")
      endif
    endif

    rewind(batnam)
    read(batnam,NML=HDF5,IOSTAT=iret)                                        ! pour obs au format HDF5
    select case (iret)
    case (:-1)
      write(batout,'(/,"** WARNING - BATOR : HDF5 vide.",/)')
    case (1:)
      write(batout,'(/,"** WARNING - BATOR : HDF5 incorrecte.",/)')
    case default
      write(batout,'("*** INFO - BATOR : lecture namelist HDF5 OK.")')
    end select

    rewind(batnam)
    read(batnam, NML=BUFR,IOSTAT=iret)                                       ! pour obs au format BUFR
    select case (iret)
    case (:-1)
      write(batout,'(/,"** WARNING - BATOR : BUFR vide.",/)')
    case (1:)
      write(batout,'(/,"** WARNING - BATOR : BUFR incorrecte.",/)')
    case default
      write(batout,'("*** INFO - BATOR : lecture namelist BUFR OK.")')
    end select
    
<<<<<<< HEAD
    if ( .NOT. ANY(SynopPsMethod == (/'ANY','SFC','MSL'/))) then
      CALL Abor1("** ERROR : SynopPsMethod incorrect")
    endif

    rewind(batnam)
    read(batnam, NML=GRIB,IOSTAT=iret)                                       ! pour obs au format GRIB
    select case (iret)
    case (:-1)
      write(batout,'(/,"** WARNING - BATOR : GRIB vide.",/)')
    case (1:)
      write(batout,'(/,"** WARNING - BATOR : GRIB incorrecte.",/)')
    case default
      write(batout,'("*** INFO - BATOR : lecture namelist GRIB OK.")')
    end select
=======
>>>>>>> mf-CY46T1_bf.02
  endif
  CLOSE(batnam)

! Modification des sigmaos par le coefficient SIGMAO_COEF
  ECTERO(NSYNOP,2,41:42,1)    = ECTERO(NSYNOP,2,41:42,1) * SIGMAO_COEF(NSYNOP)
  ECTERO(NAIREP,1,2:4,1:19)   = ECTERO(NAIREP,1,2:4,1:19) * SIGMAO_COEF(NAIREP)
  ECTERO(NSATOB,:,3:4,1:19)   = ECTERO(NSATOB,:,3:4,1:19) * SIGMAO_COEF(NSATOB)
  ECTERO(NDRIBU,1,1,1)        = ECTERO(NDRIBU,1,1,1) * SIGMAO_COEF(NDRIBU)
  ECTERO(NDRIBU,1,41:42,1)    = ECTERO(NDRIBU,1,41:42,1) * SIGMAO_COEF(NDRIBU)
  ECTERO(NTEMP,1,2:4,1:19)    = ECTERO(NTEMP,1,2:4,1:19) * SIGMAO_COEF(NTEMP)
  ECTERO(NTEMP,1,41:42,1:19)  = ECTERO(NTEMP,1,41:42,1:19) * SIGMAO_COEF(NTEMP)
  ECTERO(NPILOT,1,2:4,1:19)   = ECTERO(NPILOT,1,2:4,1:19) * SIGMAO_COEF(NPILOT)
  ECTERO(NPILOT,1,41:42,1:19) = ECTERO(NPILOT,1,41:42,1:19) * SIGMAO_COEF(NPILOT)
  ECTERO(NSCATT,NSCAT3SQ,124:125,1) = ECTERO(NSCATT,NSCAT3SQ,124:125,1) * SIGMAO_COEF(NSCATT)
  ECTERO(NSCATT,NSCAT6SQ,124:125,1:4) = ECTERO(NSCATT,NSCAT6SQ,124:125,1:4) * SIGMAO_COEF(NSCATT) !CP 1:OSCAT,2:HSCAT,3:RSCAT,4:SSCAT
<<<<<<< HEAD

  IF (INbTypeBufr > 0) THEN
   ALLOCATE(tconfig(INbTypeBufr),STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate tconfig(:)")
  ELSE
    WRITE(batout,'("*WARNING - BATOR : No BUFR file will be decoded. INbTypeBufr = 0")')
  ENDIF
  IF (INbTypeNetcdf > 0) THEN
    ALLOCATE(netconfig(INbTypeNetcdf),STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate netconfig(:)")
  ELSE
    WRITE(batout,'("*WARNING - BATOR : No NETCDF file will be decoded. INbTypeNetcdf = 0")')
  ENDIF
  IF (INbTypeHdf5 > 0) THEN
    ALLOCATE(hdfconfig(INbTypeHdf5),STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate hdfconfig(:)")
  ELSE
    WRITE(batout,'("*WARNING - BATOR : No HDF5 file will be decoded. INbTypeHdf5 = 0")')
  ENDIF

=======

  IF (INbTypeBufr > 0) THEN
   ALLOCATE(tconfig(INbTypeBufr),STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate tconfig(:)")
  ELSE
    WRITE(batout,'("*WARNING - BATOR : No BUFR file will be decoded. INbTypeBufr = 0")')
  ENDIF
  IF (INbTypeNetcdf > 0) THEN
    ALLOCATE(netconfig(INbTypeNetcdf),STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate netconfig(:)")
  ELSE
    WRITE(batout,'("*WARNING - BATOR : No NETCDF file will be decoded. INbTypeNetcdf = 0")')
  ENDIF
  IF (INbTypeHdf5 > 0) THEN
    ALLOCATE(hdfconfig(INbTypeHdf5),STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate hdfconfig(:)")
  ELSE
    WRITE(batout,'("*WARNING - BATOR : No HDF5 file will be decoded. INbTypeHdf5 = 0")')
  ENDIF

>>>>>>> mf-CY46T1_bf.02
!  ALLOCATE(tconfig(INbTypeBufr),STAT=iretalloc)
!  IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate tconfig(:)")
!  ALLOCATE(netconfig(INbTypeNetcdf),STAT=iretalloc)
!  IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate netconfig(:)")

! Initialization of idx_aeolus* pointers
! aeolus_hdr pointers
  idx_aeolus_hdr%l_hdrflag = 0
  idx_aeolus_hdr%l_productname_1   = idx_aeolus_hdr%l_hdrflag         + 1
  idx_aeolus_hdr%l_geoid_seprtn    = idx_aeolus_hdr%l_productname_1   + 8
  idx_aeolus_hdr%l_mie_gwdhls      = idx_aeolus_hdr%l_geoid_seprtn    + 1
  idx_aeolus_hdr%l_mie_gwdhlswt    = idx_aeolus_hdr%l_mie_gwdhls      + 1
  idx_aeolus_hdr%l_ray_gwdhls      = idx_aeolus_hdr%l_mie_gwdhlswt    + 1
  idx_aeolus_hdr%l_ray_gwdhlswt    = idx_aeolus_hdr%l_ray_gwdhls      + 1
  idx_aeolus_hdr%l_laser_wavlen    = idx_aeolus_hdr%l_ray_gwdhlswt    + 1
  idx_aeolus_hdr%l_mie_error_quantifier_1  = idx_aeolus_hdr%l_laser_wavlen    + 1
  idx_aeolus_hdr%l_ray_error_quantifier_1  = idx_aeolus_hdr%l_mie_error_quantifier_1  + 3
  idx_aeolus_hdr%l_tripod_correction_1  = idx_aeolus_hdr%l_ray_error_quantifier_1  + 4
  idx_aeolus_hdr%l_mie_calib_valid = idx_aeolus_hdr%l_tripod_correction_1 + naeolus_tripod_corr
  idx_aeolus_hdr%l_mie_meas_mean_sensitivity    = idx_aeolus_hdr%l_mie_calib_valid + 1
  idx_aeolus_hdr%l_mie_meas_zero_frequency    = idx_aeolus_hdr%l_mie_meas_mean_sensitivity    + 1
  idx_aeolus_hdr%l_mie_meas_response_err_stdev    = idx_aeolus_hdr%l_mie_meas_zero_frequency    + 1
  idx_aeolus_hdr%l_mie_ref_pulse_mean_sensitiv    = idx_aeolus_hdr%l_mie_meas_response_err_stdev    + 1
  idx_aeolus_hdr%l_ray_calib_valid = idx_aeolus_hdr%l_mie_ref_pulse_mean_sensitiv    + 1
  idx_aeolus_hdr%l_ray_meas_mean_sensitivity    = idx_aeolus_hdr%l_ray_calib_valid + 1
  idx_aeolus_hdr%l_ray_meas_zero_frequency    = idx_aeolus_hdr%l_ray_meas_mean_sensitivity    + 1
  idx_aeolus_hdr%l_ray_meas_response_err_stdev    = idx_aeolus_hdr%l_ray_meas_zero_frequency    + 1
  idx_aeolus_hdr%l_ray_ref_pulse_mean_sensitiv    = idx_aeolus_hdr%l_ray_meas_response_err_stdev    + 1
  idx_aeolus_hdr%l_dem_int_lat     = idx_aeolus_hdr%l_ray_ref_pulse_mean_sensitiv    + 1
  idx_aeolus_hdr%l_dem_int_lon     = idx_aeolus_hdr%l_dem_int_lat     + 1
  idx_aeolus_hdr%l_dem_int_alt     = idx_aeolus_hdr%l_dem_int_lon     + 1
    ! --> aeolus_hdr_cal
  idx_aeolus_hdr%l_aeolus_hdr_cal  = idx_aeolus_hdr%l_dem_int_alt     + 1
    ! --> aeolus_1b
  idx_aeolus_hdr%l_aeolus_1b       = idx_aeolus_hdr%l_aeolus_hdr_cal  + 2
    ! --> aeolus_auxmet
  idx_aeolus_hdr%l_aeolus_auxmet   = idx_aeolus_hdr%l_aeolus_1b       + 2
      ! --> aeolus_2b
  idx_aeolus_hdr%l_aeolus_2b       = idx_aeolus_hdr%l_aeolus_auxmet   + 2
 
  ! aeolus_hdr_cal pointers
  idx_aeolus_hdr_cal%l_calib_stepno = 0
  idx_aeolus_hdr_cal%l_mie_frequency_offset   = idx_aeolus_hdr_cal%l_calib_stepno               + 1
  idx_aeolus_hdr_cal%l_mie_meas_response      = idx_aeolus_hdr_cal%l_mie_frequency_offset       + 1
  idx_aeolus_hdr_cal%l_mie_meas_response_err  = idx_aeolus_hdr_cal%l_mie_meas_response          + 1
  idx_aeolus_hdr_cal%l_mie_ref_pulse_response = idx_aeolus_hdr_cal%l_mie_meas_response_err      + 1
  idx_aeolus_hdr_cal%l_mie_ref_pulse_response_err = idx_aeolus_hdr_cal%l_mie_ref_pulse_response + 1
  idx_aeolus_hdr_cal%l_ray_frequency_offset   = idx_aeolus_hdr_cal%l_mie_ref_pulse_response_err + 1
  idx_aeolus_hdr_cal%l_ray_meas_response      = idx_aeolus_hdr_cal%l_ray_frequency_offset       + 1
  idx_aeolus_hdr_cal%l_ray_ref_pulse_response_err = idx_aeolus_hdr_cal%l_ray_meas_response      + 1

  ! aeolus_1b pointers
  idx_aeolus_1b%m_azimuth           = 0
  idx_aeolus_1b%m_channel           = idx_aeolus_1b%m_azimuth + 1
  idx_aeolus_1b%m_aeolus_meas       = idx_aeolus_1b%m_channel + 1
  idx_aeolus_1b%m_aeolus_bin1b      = idx_aeolus_1b%m_aeolus_meas + 1
  idx_aeolus_1b%m_lat               = idx_aeolus_1b%m_aeolus_bin1b + 1
  idx_aeolus_1b%m_lon               = idx_aeolus_1b%m_lon + 1
  idx_aeolus_1b%m_altitude          = idx_aeolus_1b%m_lon + 1
  idx_aeolus_1b%m_aocs_los_velocity = idx_aeolus_1b%m_altitude + 1
  idx_aeolus_1b%m_scattering_ratio  = idx_aeolus_1b%m_aocs_los_velocity + 1
  idx_aeolus_1b%m_mie_ref_pulse_1   = idx_aeolus_1b%m_scattering_ratio + 1
  idx_aeolus_1b%m_ray_a_ref_pulse   = idx_aeolus_1b%m_mie_ref_pulse_1 + naeolus_spectrometer
  idx_aeolus_1b%m_ray_b_ref_pulse   = idx_aeolus_1b%m_ray_a_ref_pulse + 1
  idx_aeolus_1b%m_mie_meas_data_1   = idx_aeolus_1b%m_ray_b_ref_pulse + 1
  idx_aeolus_1b%m_mie_useful_signal = idx_aeolus_1b%m_mie_meas_data_1 + naeolus_spectrometer
  idx_aeolus_1b%m_ray_a_useful_signal  = idx_aeolus_1b%m_mie_useful_signal + 1
  idx_aeolus_1b%m_ray_b_useful_signal  = idx_aeolus_1b%m_ray_a_useful_signal + 1

  ! aeolus_auxmet pointers
  idx_aeolus_auxmet%m_lat = 0
  idx_aeolus_auxmet%m_lon = idx_aeolus_auxmet%m_lat + 1
  idx_aeolus_auxmet%m_lev = idx_aeolus_auxmet%m_lon + 1

  ! aeolus_2b pointers
  idx_aeolus_2b%m_channel = 0
  idx_aeolus_2b%m_bin2b   = idx_aeolus_2b%m_channel + 1
  idx_aeolus_2b%m_hlos_method = idx_aeolus_2b%m_bin2b + 1

! End initialization idx_aeolus* pointers

  IF (LLPRINT) CALL bator_imprinit
  LLPRINT=.FALSE.

  WRITE(BATOUT,'("*** INFO - BATOR : ZSAMPL_RADAR    = ",F11.5)') ZSAMPL_RADAR
  WRITE(BATOUT,'("*** INFO - BATOR : NbTempMaxLevels = ", I5)') NbTempMaxLevels
  WRITE(BATOUT,'("*** INFO - BATOR : TempSondOrTraj  = ", L8)') TempSondOrTraj
  WRITE(BATOUT,'("*** INFO - BATOR : TempSondSplit   = ",L8)') TempSondSplit
  WRITE(BATOUT,'("*** INFO - BATOR : NFREQVERT_TPHR  = ", I3)') NFREQVERT_TPHR
  WRITE(BATOUT,'("*** INFO - BATOR : NbMinLevelHr    = ",I3.3)') NbMinLevelHr
  WRITE(BATOUT,'("*** INFO - BATOR : LPacome         = ",L8)') LPacome
  WRITE(BATOUT,'("*** INFO - BATOR : Origine         = ",20(I3,1x))') Origine

  IF (LHOOK) CALL DR_HOOK('BATOR_INITLOC',1,ZHOOK_HANDLE)
  RETURN

!---------- Gestion des erreurs ------------------
902  continue
  CALL Abor1('bator_init : namelist - erreur de lecture')

903  continue
  CALL Abor1('bator_init : namelist - fin de fichier sans NADIRS')

904  continue
  CALL Abor1('bator_init : namelist - fin de fichier sans NAMDYNCORE et NAMSCEN')

END SUBROUTINE bator_initloc

!===============================================================================

SUBROUTINE bator_initgene(TabSlots,AnalysisDate)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    05/2004
!       decompte des wagons "doubles " (vents)
!       determination du timeslot
!       determination du pool et decompte des obs
!       initialisations pour sst
!-------------------------------------------------------------
! Modifications  ODB
! 18/06/2010 F. Guillaume : call ABOR1 instead using STOP 
! 05/10/2012 F. Guillaume : bugfix in obs per pool distribution 
!-------------------------------------------------------------

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  TYPE(TDate),INTENT(IN)              :: AnalysisDate
  INTEGER(KIND=jpim),DIMENSION(6)     :: t_date
  INTEGER(KIND=JPIM)                  :: jobs, jw, inlv, icodmes, inws, iovnm, jwagon, i
  INTEGER(KIND=JPIM)                  :: ipool, iotp, isst, iretalloc, IndexObsMax
  INTEGER(KIND=JPIM)                  :: itslot(INBOBS)
  INTEGER(KIND=JPIM)                  :: itdate(INBOBS), itheure(INBOBS)
  INTEGER(KIND=JPIM),DIMENSION(:,:),ALLOCATABLE :: IT_DATE_SLOT
  LOGICAL            :: LL_FLAG60SEC(INBOBS)
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_INITGENE',0,ZHOOK_HANDLE)
  ALLOCATE (ZDATALOC(INBOBS,9),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR :  bator_initgene() cannot allocate memory for ZDATALOC(:,:)')
  ZDATALOC(:,:) = 0
  ALLOCATE(IT_DATE_SLOT(0:SIZE(TabSlots)-1,2),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR :  bator_initgene() cannot allocate memory for IT_DATE_SLOT(:,:)')
  IT_DATE_SLOT(:,:) = 0
  jwagon      = 0

  DO i=1, SIZE(TabSlots)
    t_date = ReturnDateArray(TabSlots(i))
    IT_DATE_SLOT(i-1,1) = t_date(1)*10000+t_date(2)*100+t_date(3)
    IT_DATE_SLOT(i-1,2) = t_date(4)*10000+t_date(5)*100+t_date(6)
  ENDDO

  ! Decompte du nombre final de wagons
  DO jobs=1,INBOBS
    inlv = INT(ZENT(jobs,NCINLV))
    iotp = INT(ZENT(jobs,NCIOTP))
    icodmes = MOD(INT(ZENT(jobs,NCIOCH)), 1000)
    inws = 0

! decompte des vents
    DO jw=1,inlv
      iovnm = INT(ZWAGON(jwagon+jw,NCIVNM))
      IF ( icodmes /= NGTHRB ) THEN  
        IF ( iovnm == VARNO%U .OR. iovnm == VARNO%V .OR. &
         &  (iovnm == VARNO%U10M .AND. iotp /= NSCATT) ) &
         & inws = inws + 1  
      ENDIF
    ENDDO
    ZDATALOC(jobs,1) = inlv + inws
    jwagon = jwagon+inlv

  ENDDO
  WRITE(BATOUT,*) 'Nb de wagons en final : ',INT(SUM(ZDATALOC(:,1)))

  CALL POOL_BALANCE_INIT(ZDATALOC(1:INBOBS,1))
! -- calculate how many observations are affected at each pool
  ITNBOPO(1:) = POOL_BALANCE_NOBS()

  ipool       = 1
  jwagon      = 0

  DO jobs=1,INBOBS

    inlv = INT(ZENT(jobs,NCINLV))
    iotp = INT(ZENT(jobs,NCIOTP))
    icodmes = MOD(INT(ZENT(jobs,NCIOCH)), 1000)
    inws = 0

! -- gives a pool' number for each observation
    ZDATALOC(jobs,6) = POOL_BALANCE_IOBS_NPOOL(jobs)

! initialisation pour timeslots
    itdate(jobs) = INT(ZENT(jobs,NCIDAT))
    itheure(jobs) = INT(ZENT(jobs,NCIETM))
    itslot(jobs) = 1
    LL_FLAG60SEC(jobs)=.FALSE.

    INBOTP(iotp) = INBOTP(iotp)+1 !(still used ?)

! initialisation pour sst
    isst = 0
    IF ((icodmes == NSRSCD).OR.(icodmes == NATSCD).OR. &
      & ((iotp == NTEMP).AND.(icodmes /= NSHTCD).AND.(icodmes /= NROCSH))) THEN
      DO jw=1,inlv
        IF (INT(ZWAGON(jwagon+jw,NCIVNM)) == VARNO%TS) isst=1
      ENDDO 
    ENDIF    
    ZDATALOC(jobs,8) = isst

    jwagon = jwagon+inlv
  ENDDO

  IF (INBSLOT > 1) THEN
    CALL tslotdb(INBOBS,itdate,itheure,itslot,INBSLOT,IT_DATE_SLOT,LL_FLAG60SEC)
    DO jobs=1,INBOBS
      ZDATALOC(jobs,7)=itslot(jobs)
    ENDDO
  ELSE
    ZDATALOC(:,7)=1
  ENDIF

  IF (LHOOK) CALL DR_HOOK('BATOR_INITGENE',1,ZHOOK_HANDLE)

END SUBROUTINE bator_initgene

!=============================================================

SUBROUTINE bator_initsoh(kcd1soh)

  INTEGER(KIND=JPIM), INTENT(OUT) :: kcd1soh
  INTEGER(KIND=JPIM)              :: j

! initialisation pour tovs  pre-processes
!----------------------------------------
  kcd1soh = 0
  DO j=0,5
    kcd1soh = IBSET(kcd1soh,j)
  ENDDO

! initialisation pour ssmi
!----------------------------------------
  DO j=10,14
    kcd1soh = IBSET(kcd1soh,j)
  ENDDO

! initialisation pour tovs  brut
!----------------------------------------
  kcd1soh = IBSET(kcd1soh,20)
  kcd1soh = IBSET(kcd1soh,21)
  kcd1soh = IBSET(kcd1soh,25)

END SUBROUTINE bator_initsoh

!=============================================================

SUBROUTINE bator_initlong(kcdata,kctype,kcoobs,knbw,kilw,kilsup)

! kcoobs   1 bloc bufr -> kcoobs observations
! knbw = BUFR/GRIB : nb de wagon / observations
!        OBSOUL : nb total de wagons -> -9 = pas defini
! kilw = longueur d'un wagon
! kilsup = longueur des infos complementaires 

  CHARACTER(LEN=8), INTENT(IN)    :: kcdata
  CHARACTER(LEN=16), INTENT(IN)   :: kctype
  CHARACTER(LEN=256)              :: cl_error
  INTEGER(KIND=JPIM), INTENT(OUT) :: kcoobs,kilw,kilsup
  INTEGER(KIND=JPIB)              :: knbw

  kcoobs =  1 
  knbw   = -9 
  kilw   =  5 

  IF (TRIM(kcdata) == 'OBSOUL') THEN 
    kilsup = -999  ! format variable
  ELSEIF (TRIM(kcdata) == 'BUFR') THEN 
    kilsup = 0
    SELECT CASE (kctype)
      CASE ('airs')
        knbw   = 324
        kilsup =  11
        kilw   =  7
      CASE ('aqua', 'amsua')
        knbw   = 15
        kilsup = 10
        kilw   =  7
      CASE ('mwhsx')
        knbw   = 15
        ! for BAYRAD MWHS2
        IF (TS_AMSUB(522)%t_select%BAYRAD) THEN
          knbw = knbw + COUNT(TS_AMSUB(522)%t_select%BAYRADPRES(:)>0) * COUNT(TS_AMSUB(522)%t_select%VARNOLIST(:)>0)
        ENDIF
        kilsup = 10
        kilw   =  7
      CASE ('saphir')
        knbw   =  6
        ! for BAYRAD
        IF (TS_AMSUB(440)%t_select%BAYRAD) THEN
          knbw = knbw + COUNT(TS_AMSUB(440)%t_select%BAYRADPRES(:)>0) * COUNT(TS_AMSUB(440)%t_select%VARNOLIST(:)>0)
        ENDIF
        kilsup = 10
        kilw   =  7
      CASE ('amsr')
        knbw   = 14
        kilsup = 10
        kilw   =  7
      CASE ('amsr')
        knbw   = 14
        kilsup = 10
        kilw   =  7
      CASE ('amsub')
        knbw   =  5
        ! for BAYRAD MHS
        IF (TS_AMSUB(223)%t_select%BAYRAD .OR. TS_AMSUB(3)%t_select%BAYRAD .OR. TS_AMSUB(4)%t_select%BAYRAD ) THEN
          knbw = knbw + COUNT(TS_AMSUB(223)%t_select%BAYRADPRES(:)>0) * COUNT(TS_AMSUB(223)%t_select%VARNOLIST(:)>0)
        ENDIF
        kilsup = 10
        kilw   =  7
      CASE('mwri')
        knbw   = TS_MWRI(-1)%t_select%nbchannels
        kilsup = 10
        kilw   =  7
      CASE('mwri')
        knbw   = TS_MWRI(-1)%t_select%nbchannels
        kilsup = 10
        kilw   =  7
      CASE ('atms')
        knbw   =  TS_ATMS(-1)%t_select%nbchannels
        ! for BAYRAD
        IF (TS_ATMS(224)%t_select%BAYRAD) THEN
          knbw = knbw + COUNT(TS_ATMS(224)%t_select%BAYRADPRES(:)>0) * COUNT(TS_ATMS(224)%t_select%VARNOLIST(:)>0)
        ENDIF
        kilsup =  10
        kilw   =  7
      CASE ('ascat') ! Scatts together because same writtings
        knbw   =  9
        kilw   = 17
        kilsup =  5
      CASE ('ersuwi')
        knbw   = 11
        kilw   = 12
        kilsup =  5
      CASE ('qscat')
        knbw   = 16
        kilsup =  5
      CASE ('kuscat','oscat')
        knbw   = 16
        kilsup =  5
      CASE ('hirs')
        knbw   = 19
        kilsup = 10
        kilw   =  7
      CASE ('geowind')
        knbw   = 2
        kilsup = 15
      CASE ('sev')
        knbw   = TS_SEVIRI(-1)%t_select%nbchannels
        kilsup = 9
        kilw   = 7
      CASE ('gpsro') ! Allow for a maximum of 'NbGpsroMaxLevels' levels per profile.
        knbw   =   1
        kilw   =   9
        kilsup =   6
        kcoobs =   NbGpsroMaxLevels
      CASE ('ssmi')
        knbw   =  7
        kilsup = 10
        kilw   =  7
      CASE ('ssmis')
        knbw   = 24
        ! for BAYRAD
        IF (TS_SSMIS(249)%t_select%BAYRAD .OR. TS_SSMIS(285)%t_select%BAYRAD .OR. TS_SSMIS(286)%t_select%BAYRAD) THEN
          knbw = knbw + COUNT(TS_SSMIS(249)%t_select%BAYRADPRES(:)>0) * COUNT(TS_SSMIS(249)%t_select%VARNOLIST(:)>0)
        ENDIF
        kilsup = 10
        kilw   =  7
      CASE ('radarv')
        knbw   =      3
        kilw   =     12
        kilsup =      0
        kcoobs = 262144
      CASE ('iasi','iasi2')
        knbw   =  TS_IASI(-1)%t_select%nbchannels 
        kilsup =  12
        kilw   =  7
      CASE ('cris')
        knbw   =  TS_CRIS(-1)%t_select%nbchannels
        kilsup =  12
        kilw   =  7
      CASE ('aeolus') 
        knbw   = 1
        kilsup = 9
        kilw   = 9
      CASE ('synop')
        knbw = 14
        kilsup = 1
      CASE ('buoyomm','moored')
        knbw = 6
        kilsup = 0
      CASE ('drift')
        knbw = 4
        kilsup = 0
      CASE ('temp','temps','temp_old','temps_old')
        IF (TempSondOrTraj) THEN
          knbw = 6 * NbTempMaxLevels
          kilsup = 0
          IF (TempSondSplit) kcoobs = inbslot
        ELSE
          kcoobs = NbTempMaxLevels
          knbw = 6
          kilsup = 0
        ENDIF
      CASE ('acar') ! OK
        knbw = 2
        kilsup = 0
      CASE ('amdar') ! OK
        knbw = 3
        kilsup = 0
      CASE ('amdaromm') ! OK
        knbw = 4
        kilsup = 0
      CASE ('modes') 
        knbw = 1
        kilsup = 0
      CASE ('airep') ! OK
        knbw = 3
        kilsup = 0
      CASE ('gpssol')
        knbw = 1
        kilsup = 0
      CASE ('bathy') !OK
        knbw = 3
        kilsup = 0
      CASE ('tesac') !OK
        knbw = 3
        kilsup = 0
      CASE ('europro') ! OK
        knbw = 255
        kilsup = 0
      CASE ('profil')
        knbw = 40 ! OK
        kilsup = 0
      CASE ('metar')
        knbw = 1   ! testing mode: to be adjusted
        kilsup = 0
      CASE ('gmi')
        knbw = 9
        ! for BAYRAD
        IF (TS_GMI(288)%t_select%BAYRAD) THEN
          knbw = knbw + COUNT(TS_GMI(288)%t_select%BAYRADPRES(:)>0) * COUNT(TS_GMI(288)%t_select%VARNOLIST(:)>0)
        ENDIF
        kilw = 7
        kilsup = 10
      CASE DEFAULT
        WRITE(cl_error,'("Fichier BATORMAP incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ELSEIF (TRIM(kcdata) == 'NETCDF') THEN
    SELECT CASE (kctype)
      CASE ('seviri')
        knbw   =  maxval(NSEVIRI(:)%NbChannels)
        kilsup = maxval(NSEVIRI(:)%NbSupp)
        kilw   =  7
      CASE DEFAULT
        WRITE(cl_error,'("Fichier BATORMAP incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
<<<<<<< HEAD
  ELSEIF (TRIM(kcdata) == 'NETCDF') THEN
    SELECT CASE (kctype)
      CASE ('seviri')
        knbw   =  maxval(NSEVIRI(:)%NbChannels)
        kilsup = maxval(NSEVIRI(:)%NbSupp)
        kilw   =  7
      CASE DEFAULT
        WRITE(cl_error,'("Fichier BATORMAP incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ELSEIF (TRIM(kcdata) == 'HDF5') THEN
    SELECT CASE (trim(kctype))
      CASE ('odim')
        knbw = HODIM%NbWagon
        kilsup = HODIM%NbSupp
        kilw = 12
      CASE ('mtvza')
        kilw = 7
        knbw  = maxval(HMTVZA(:)%NbWagon)
        kilsup = maxval(HMTVZA(:)%NbSupp)
      CASE DEFAULT
        WRITE(cl_error,'("Fichier BATORMAP incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ELSEIF (TRIM(kcdata) == 'HDF5BALT') THEN
    SELECT CASE (trim(kctype))
      CASE ('baltrad')
        knbw   =      3
        kilw   =     12
        kilsup =      0
        kcoobs = 262144
      CASE DEFAULT
        WRITE(cl_error,'("Fichier BATORMAP incorrect : type ",A16," inconnu.")') kctype
=======
  ELSEIF (TRIM(kcdata) == 'HDF5') THEN
    SELECT CASE (trim(kctype))
      CASE ('odim')
        knbw = HODIM%NbWagon
        kilsup = HODIM%NbSupp
        kilw = 12
      CASE ('mtvza')
        kilw = 7
        knbw  = maxval(HMTVZA(:)%NbWagon)
        kilsup = maxval(HMTVZA(:)%NbSupp)
      CASE DEFAULT
        WRITE(cl_error,'("Fichier BATORMAP incorrect : type ",A16," inconnu.")') kctype
>>>>>>> mf-CY46T1_bf.02
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ENDIF

END SUBROUTINE bator_initlong

END MODULE BATOR_INIT_MOD
!=============================================================


