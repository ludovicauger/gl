MODULE BATOR_INIT_MOD

USE PARKIND1, ONLY     : JPIM, JPRB, JPIB
USE YOMHOOK, ONLY      : LHOOK, DR_HOOK
USE BATOR_MODULE, ONLY : TS_SSMIS, TS_IASI, TS_SSMI, TS_AMSUA, TS_GEOWIND, TS_CRIS, &
                       & TS_AMSUB, TS_HIRS, TS_AIRS, TS_ATMS, TS_SEVIRI, SATOBSSEL, &
                       & SATOBSSID, SATOBSSURF, SATOBSSENS, SATOBSWIND, nmxsat, &
                       & TS_GMI, NFTS_SEVIRI,NF_SATOBSSEL,&
                       & inbobs, zdataloc, inbpool, nciotp, zsampl_radar, &
                       & abor1, netconfig, INbTypeNetcdf,&
                       & INbTypeObs, tconfig, TS_Gpssol,INbAllowedGpssol,GpssolMethod,&
                       & zent, ncinlv, ncioch, zwagon, ncivnm, &
                       & batnam, batout, it_date_slot, inbslot, ndate, CenterSlots, &
                       & idatdeb, idatfin, nreso, ncietm, ncidat, itnbopo, &
                       & inbotp, sigmao_coef, NScaWSolMax_DcdAscat, NReadMode_SatobFreq, LSCAT_REORDER,&
                       & llprint, nbsaut, ectero, nfreq_sev, nfreqvert_tphr, nlon_grib, nlat_grib, &
                       & lscat_uvbycell, ecterr_ascat25_uvbycell, ecterr_oscat50_uvbycell, & 
                       & ecterr_hscat50_uvbycell, ecterr_rscat50_uvbycell, &
                       & nulobi, nulfln, ipactif, ippassif, nabsi, rabsi, ratmsz, ratmsz, &
                       & rdtdz, ncisid, ncilon, ncilat, ncirln, ncilbo, ncilet, nabso, rabso, &
                       & radians, rcoef, ratmst, ratmsp, prpaob, ncialt, ncirfl, ncistd, &
                       & ncitla, ncitlo, ncizon, ncippp, nciprl, ncivar, nciflg, ref_stat, &
                       & jpxrads, naeolus_hdrperbrc, idx_aeolus_hdr, idx_aeolus_hdr_cal, &
                       & idx_aeolus_1b, idx_aeolus_2b, idx_aeolus_auxmet, naeolus_variable, &
                       & naeolus_spectrometer, naeolus_tripod_corr, LVARBC_APD, &
                       & llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3, NbMaxLevels, &
                       & NbTempMaxLevels,TempSondOrTraj,TempSondSplit, NbMinLevelHr, &
                       & ElimTemp0, ElimPilot0, LPacome, Origine,&
                       & LPERTOBS, NMEMBER, SATMINALTI, PaobProdList, PaobDomain, PaobDist, &
                       & PaobLevel, FORCE_MTD_POOL_BALANCE, PACKETSIZE_POOL_BALANCE, &
                       & LATMS_MANDATORY_AVG, LSSMIS_MANDATORY_AVG, &
                       & LAMSUB_MANDATORY_AVG, LSAPHIR_MANDATORY_AVG
USE BATOR_IMPR_MOD, ONLY : BATOR_IMPRINIT
USE BATOR_POOL_BALANCE_MOD, ONLY  : POOL_BALANCE_INIT, POOL_BALANCE_NOBS, POOL_BALANCE_IOBS_NPOOL
USE YOMCOCTP, ONLY     : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT, NPAOB, NSCATT, &
                       & NSCAT3SQ, NSCAT6SQ, NRADAR, NGTHRB, NSRSCD, NATSCD, NSHTCD, &
                       & NROCSH, SUCOCTP
USE YOMANA, ONLY       : NANDAT, NANTIM
USE YOMCMA, ONLY       : NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMERSCA, ONLY     : ASCAT_XYGRID
USE YOMOBS, ONLY       : LMKCMARPL
USE YOMVNMB, ONLY      : NVNUMB
USE YOMCST, ONLY       : RPI, RD, RG
USE VARNO_MODULE, ONLY : VARNO
USE YOMLUN, ONLY       : NULNAM, NULOUT
                         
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
!-------------------------------------------------------------


  REAL(KIND=JPRB)     :: Z_VAL
  REAL(KIND=JPRB)     :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM)  :: xx, iretalloc

#include "bator_namelist.nam.h"

!#include "posnam.intfb.h"
#include "sucmad1.intfb.h"
#include "suvnmb.intfb.h"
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
  call SETCOMCM(NULOUT)       ! yomcma
  call SUCOCTP(NULOUT)       ! yomcoctp
  call SUCMAD1                ! yomcmddr
  call SUVNMB(NULOUT)         ! nvnumb
  call SUDYNCORE          ! yomdyncore
  call SUCST(NULOUT,20000101,0,0) ! yomcst
  close(BATNAM)

!--------PASSIF/ACTIF-------------------------------
  IPACTIF(:) = 0 
  IPPASSIF(:) = 0
  IPPASSIF(VARNO%PWC) = 1   ! eau precipitable
  IPPASSIF(VARNO%RR) = 1   ! RR
  IPPASSIF(VARNO%N) = 1   ! nebulosite totale
  IPPASSIF(VARNO%SFALL) = 1   ! quantite de neige

! valeurs manquantes
  NABSI    = 999999           !  input
  RABSI    = 1.7000E+38_JPRB  !  input
  NABSO    =  2147483647      ! output = nmdi
  RABSO    = -2147483647_JPRB ! output = rmdi

! constantes yomnumc
  RADIANS = RPI / 180.

! init yomdirs
  NO1DVLV = 43; NO1DVVA = 7 ; NO1DVSLV = 16   ! tovs pre-processes
  NO1DVLVS = 40; NO1DVVAS = 7 ; NO1DSLVS = 15 ! ssmi

! constante interne liee a yomcst
  RCOEF = RD * LOG(10._JPRB) / RG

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
  RATMSZ(1:9)=(/     0._JPRB,  11000._JPRB,  20000._JPRB,  32100._JPRB, &
              & 47400._JPRB,  51400._JPRB,  71700._JPRB,  85700._JPRB, &
              & 100000._JPRB /)  
  RDTDZ(1:9) =(/  -6.5E-3_JPRB,       0._JPRB,    1.E-3_JPRB, &
              & 2.75E-3_JPRB,       0._JPRB, -2.75E-3_JPRB, &
              & -1.97E-3_JPRB,       0._JPRB,       0._JPRB /)  
  RATMST(1:9)=(/  288.15_JPRB , 216.65_JPRB , 216.65_JPRB, 228.75_JPRB, &
              & 270.825_JPRB, 270.825_JPRB, 215._JPRB  , 187.42_JPRB, &
              & 187.42_JPRB /)  
  RATMSP(1:9)=(/  101325._JPRB             , 22632.84416564186_JPRB , 5475.256102080419_JPRB, &
              & 855.242499193597_JPRB,    104.993475601419_JPRB,   63.391525334372_JPRB, &
              & 3.602902265547_JPRB,      0.333210677676_JPRB,    0.024586801041_JPRB /)  

! niveaux paob
  PRPAOB(1:3)=(/ 99000._JPRB, 96500._JPRB, 93500._JPRB /)

! altitude minimale pour un satellite (m)
  SATMINALTI = 90000._JPRB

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
 
  REF_STAT( 1:19,1)=(/100000._JPRB, 95000._JPRB, 90000._JPRB, &
                    & 85000._JPRB, 80000._JPRB, 70000._JPRB, 60000._JPRB, &
                    & 50000._JPRB, 40000._JPRB, 30000._JPRB, 25000._JPRB, &
                    & 20000._JPRB, 15000._JPRB, 10000._JPRB,  7000._JPRB, &
                    & 5000._JPRB,  3000._JPRB,  2000._JPRB,  1000._JPRB /)  
  REF_STAT( 1:19,2)=(/  78.45_JPRB,  80.41_JPRB,  84.34_JPRB, &
                    & 88.26_JPRB,  92.18_JPRB,  97.09_JPRB, 112.78_JPRB, &
                    & 125.53_JPRB, 141.22_JPRB, 160.83_JPRB, 173.58_JPRB, &
                    & 188.29_JPRB, 221.63_JPRB, 245.17_JPRB, 268.70_JPRB, &
                    & 294.20_JPRB, 323.62_JPRB, 348.14_JPRB, 392.27_JPRB /)  
  REF_STAT( 1:19,3)=(/   1.90_JPRB,   1.80_JPRB,   1.70_JPRB, &
                    & 1.60_JPRB,   1.50_JPRB,   1.40_JPRB,   1.40_JPRB, &
                    & 1.40_JPRB,   1.40_JPRB,   1.50_JPRB,   1.60_JPRB, &
                    & 1.70_JPRB,   1.80_JPRB,   1.90_JPRB,   2.00_JPRB,  &
                    & 2.10_JPRB,   2.20_JPRB,   2.30_JPRB,   2.40_JPRB /)  
  REF_STAT( 1:19,4)=(/   2.50_JPRB,   2.50_JPRB,   2.50_JPRB, &
                    & 2.60_JPRB,   2.70_JPRB,   2.80_JPRB,   3.20_JPRB, &
                    & 3.50_JPRB,   3.90_JPRB,   4.20_JPRB,   4.40_JPRB, &
                    & 4.60_JPRB,   4.60_JPRB,   4.60_JPRB,   4.60_JPRB,  &
                    & 4.70_JPRB,   5.00_JPRB,   5.20_JPRB,   5.40_JPRB /)  
  REF_STAT( 1:19,5)=(/  24.17_JPRB,  20.64_JPRB,  16.74_JPRB, &
                    & 13.54_JPRB,  10.91_JPRB,   8.57_JPRB,   6.35_JPRB, &
                    & 5.13_JPRB,   4.05_JPRB,   3.58_JPRB,   3.50_JPRB, &
                    & 3.36_JPRB,   2.72_JPRB,   2.47_JPRB,   2.28_JPRB,  &
                    & 2.10_JPRB,   1.90_JPRB,   1.80_JPRB,   1.54_JPRB /)  
  REF_STAT( 1:19,6)=(/ 430000_JPRB, 440000_JPRB, 460000_JPRB, &
                    & 470000_JPRB, 470000_JPRB, 480000_JPRB, 480000_JPRB, &
                    & 490000_JPRB, 500000_JPRB, 530000_JPRB, 540000_JPRB, &
                    & 560000_JPRB, 660000_JPRB, 730000_JPRB, 800000_JPRB,  &
                    & 860000_JPRB, 890000_JPRB, 920000_JPRB,1000000_JPRB /)  

  ECTERO(:,:,:,:) = RABSO
  Z_VAL=8.0_JPRB * RG
! ECTERO(iotp, istp, ivnm, niveau)   istp=1,2 pour synop   1 � 5 pour satob  cf ecrerrstat
! SYNOP : variables initialisees 1, 11, 39, 41, 42, 58, 80, 92 - non init. 7, 91
  ECTERO(NSYNOP,:,1,1)=Z_VAL                                         ! geopotentiel    itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,39,1)=1.4_JPRB                                     ! temperatures    itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,1,41:42,1)=2.0_JPRB                                  ! vents  itsp=1
  ECTERO(NSYNOP,2,41:42,1)=3.0_JPRB                                  ! vents  itsp=2 (ship)
  ECTERO(NSYNOP,:,58,1)=0.1_JPRB                                     ! humidite        itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,80,1)=0.1_JPRB ; ECTERO(NSYNOP,:,92,1)=0.1_JPRB    ! RR, q neige     itsp=1 ou 2 (ship)
  ECTERO(NSYNOP,:,11,1)=1.5_JPRB                                     ! Ts  itsp=1 ou 2 (ship)

! AIREP : variables initialisees 2, 3, 4
  ECTERO(NAIREP,1,2,1:19)=(/ 1.4_JPRB, 1.3_JPRB, 1.2_JPRB, 1.1_JPRB, &    ! airep tempe
                           & 1.0_JPRB, 1.0_JPRB, 1.0_JPRB, 1.0_JPRB, 1.0_JPRB, 1.1_JPRB,  &
                           & 1.1_JPRB, 1.2_JPRB, 1.3_JPRB, 1.4_JPRB, 1.5_JPRB, 1.6_JPRB, &
                           & 1.7_JPRB, 1.8_JPRB, 2.1_JPRB /)
 !  ECTERO(NAIREP,1,2,1:19) = ECTERO(NAIREP,1,2,1:19) / 1.1_JPRB
  ECTERO(NAIREP,1,3,1:19)=(/ 2.3_JPRB, 2.3_JPRB, 2.3_JPRB, 2.2_JPRB, &  ! airep vent
                           & 2.2_JPRB, 2.3_JPRB, 2.4_JPRB, 2.5_JPRB, 2.7_JPRB, 3.0_JPRB, &
                           & 3.1_JPRB, 3.1_JPRB, 3.1_JPRB, 3.1_JPRB, 3.1_JPRB, 3.1_JPRB, &
                           & 3.2_JPRB, 3.3_JPRB, 3.8_JPRB /)
  ECTERO(NAIREP,1,4,1:19) = ECTERO(NAIREP,1,3,1:19)

! NSATOB : variables initialisees 3, 4
  ECTERO(NSATOB,1,3,1:19)=REF_STAT(1:19,4)*1.1_JPRB  ! Meteosat
  ECTERO(NSATOB,2,3,1:19)=REF_STAT(1:19,4)*1.1_JPRB  ! Goes
  ECTERO(NSATOB,3,3,1:19)=REF_STAT(1:19,4)*1.3_JPRB  ! sat. japonais
  ECTERO(NSATOB,4,3,1:19)=REF_STAT(1:19,4)*1.4_JPRB  ! sat. indien
  ECTERO(NSATOB,5,3,1:19)=REF_STAT(1:19,4)*1.5_JPRB  ! autre
  ECTERO(NSATOB,:,4,1:19)=ECTERO(NSATOB,:,3,1:19)
  ECTERO(NSATOB,1,2,1:19)=(/ 1.7_JPRB, 1.6_JPRB, 1.5_JPRB, 1.4_JPRB, &  ! Meteosat
                          & 1.4_JPRB, 1.3_JPRB, 1.3_JPRB, 1.3_JPRB, 1.3_JPRB, 1.4_JPRB, &
                          & 1.5_JPRB, 1.5_JPRB, 1.6_JPRB, 1.6_JPRB, 1.6_JPRB, 1.7_JPRB, &
                          & 1.8_JPRB, 1.9_JPRB, 2.0_JPRB /)
  ECTERO(NSATOB,2,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! Goes
  ECTERO(NSATOB,3,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! sat. japonais
  ECTERO(NSATOB,4,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! sat. indien
  ECTERO(NSATOB,5,2,1:19)=ECTERO(NSATOB,1,2,1:19) ! autre

! DRIBU (buoy) : variables initialisees 1, 11, 39, 41, 42
  ECTERO(NDRIBU,1,1,1)=Z_VAL                                       ! geopotentiel    buoy
  ECTERO(NDRIBU,1,39,1)=1.4_JPRB                                   ! temperature
  ECTERO(NDRIBU,1,41:42,1)=3.0_JPRB                                ! vents
  ECTERO(NDRIBU,1,11,1)=1.5_JPRB                                   ! Ts

! TEMP : variables initialisees 1, 2, 3, 4, 11, 29, 39, 41, 42, 58   non initialise : 7, 11
  ECTERO(NTEMP,1,1,1:19)=(/  8.0_JPRB,  8.2_JPRB,  8.6_JPRB, &            ! geopotentiel
                         & 9.0_JPRB,  9.4_JPRB,  9.9_JPRB, 11.4_JPRB, 12.7_JPRB, &
                         & 14.0_JPRB, 16.0_JPRB, 15.7_JPRB, 17.2_JPRB, 20.1_JPRB, &
                         & 22.0_JPRB, 24.4_JPRB, 27.0_JPRB, 30.0_JPRB, 31.5_JPRB, &
                         & 36.0_JPRB /)  
  ECTERO(NTEMP,1,1,:)=ECTERO(NTEMP,1,1,:)*RG
  ECTERO(NTEMP,1,2,1:19)=(/ 1.0_JPRB, 0.95_JPRB, 0.9_JPRB, 0.85_JPRB, &    ! tempes
                         & 0.8_JPRB, 0.7_JPRB, 0.6_JPRB, 0.6_JPRB, 0.7_JPRB, 0.8_JPRB, &
                         & 0.8_JPRB, 0.9_JPRB, 0.9_JPRB, 1.0_JPRB, 1.0_JPRB, 1.1_JPRB, &
                         & 1.1_JPRB, 1.2_JPRB, 1.5_JPRB /)
  ECTERO(NTEMP,1,2,1:19) = ECTERO(NTEMP,1,2,1:19) * 1.3_JPRB
  ECTERO(NTEMP,1,39,1:19) = ECTERO(NTEMP,1,2,1:19)
  ECTERO(NTEMP,1,3,1:19)=(/ 2.1_JPRB, 2.1_JPRB, 2.1_JPRB, 2.2_JPRB, &  ! vents
                         & 2.2_JPRB, 2.2_JPRB, 2.3_JPRB, 2.4_JPRB, 2.5_JPRB, 2.6_JPRB, &
                         & 2.7_JPRB, 2.8_JPRB, 2.8_JPRB, 2.9_JPRB, 2.9_JPRB, 2.9_JPRB, &
                         & 3.0_JPRB, 3.1_JPRB, 3.8_JPRB /)
  ECTERO(NTEMP,1,4,1:19) = ECTERO(NTEMP,1,3,1:19)
  ECTERO(NTEMP,1,41,1:19) = ECTERO(NTEMP,1,3,1:19)
  ECTERO(NTEMP,1,42,1:19) = ECTERO(NTEMP,1,3,1:19)
  ECTERO(NTEMP,1,29,:) = 0.12_JPRB                           ! temp hum relative
  ECTERO(NTEMP,1,58,:) = 0.12_JPRB                           ! temp hum relative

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
  ECTERO(NSCATT,:,124:125,1)    = 1.80_JPRB !default sigmao value from global tuning; only for (u/v) onwards cy37t1_bf 
  LSCAT_UVBYCELL(:)=.FALSE.
 !ASCAT wind errors, NSCAT3, 1st idx of last dim of ECTERO
  !mean errors depending on u/v components (ARPEGE frame)
  ECTERO(NSCATT,NSCAT3SQ,125,1) = 1.39_JPRB !u (o-g)
  ECTERO(NSCATT,NSCAT3SQ,124,1) = 1.54_JPRB !v
  !ratio(error(u)) = f(cellno), cellno=1,42,1
  ECTERR_ASCAT25_UVBYCELL(:,125) = &
    & (/0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,  &
    &   0.98_JPRB,0.99_JPRB,0.99_JPRB,0.99_JPRB,0.99_JPRB,0.99_JPRB,  &
    &   1.00_JPRB,1.00_JPRB,1.01_JPRB,1.01_JPRB,1.02_JPRB,1.03_JPRB,  &
    &   1.03_JPRB,1.04_JPRB,1.05_JPRB,1.05_JPRB,1.04_JPRB,1.03_JPRB,  &
    &   1.03_JPRB,1.02_JPRB,1.01_JPRB,1.01_JPRB,1.00_JPRB,1.00_JPRB,  &
    &   0.99_JPRB,0.99_JPRB,0.99_JPRB,0.99_JPRB,0.99_JPRB,0.98_JPRB,  &
    &   0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB/)
  !ratio(error(v)) = f(cellno), cellno=1,42,1
  ECTERR_ASCAT25_UVBYCELL(:,124) = &
    & (/0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,  &
    &   0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.99_JPRB,0.99_JPRB,  &
    &   1.00_JPRB,1.01_JPRB,1.01_JPRB,1.02_JPRB,1.03_JPRB,1.03_JPRB,  &
    &   1.04_JPRB,1.04_JPRB,1.04_JPRB,1.04_JPRB,1.04_JPRB,1.04_JPRB,  &
    &   1.03_JPRB,1.03_JPRB,1.02_JPRB,1.01_JPRB,1.01_JPRB,1.00_JPRB,  &
    &   0.99_JPRB,0.99_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,  &
    &   0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB,0.98_JPRB/)  
 !OSCAT wind errors, NSCAT6, 1st idx of last dim of ECTERO
  !mean errors depending on u/v components (ARPEGE frame)
  ECTERO(NSCATT,NSCAT6SQ,125,1) = 1.45_JPRB !u (o-g)
  ECTERO(NSCATT,NSCAT6SQ,124,1) = 1.45_JPRB !v
  !ratio(error(u)) = f(cellno), cellno=1,36,1
  ECTERR_OSCAT50_UVBYCELL(:,125) = &
    & (/1.03_JPRB,1.03_JPRB,1.02_JPRB,1.00_JPRB,0.98_JPRB,0.96_JPRB,  &
    &   0.94_JPRB,0.93_JPRB,0.93_JPRB,0.94_JPRB,0.96_JPRB,0.98_JPRB,  &
    &   1.00_JPRB,1.02_JPRB,1.04_JPRB,1.07_JPRB,1.08_JPRB,1.08_JPRB,  &
    &   1.08_JPRB,1.08_JPRB,1.07_JPRB,1.04_JPRB,1.02_JPRB,1.00_JPRB,  &
    &   0.98_JPRB,0.96_JPRB,0.94_JPRB,0.93_JPRB,0.93_JPRB,0.94_JPRB,  &
    &   0.96_JPRB,0.98_JPRB,1.00_JPRB,1.02_JPRB,1.03_JPRB,1.03_JPRB/) 
  !ratio(error(v)) = f(cellno), cellno=1,36,1
  ECTERR_OSCAT50_UVBYCELL(:,124) = &
    & (/1.02_JPRB,1.02_JPRB,1.02_JPRB,1.01_JPRB,0.99_JPRB,0.97_JPRB,  &
    &   0.96_JPRB,0.95_JPRB,0.95_JPRB,0.96_JPRB,0.97_JPRB,0.98_JPRB,  &
    &   1.00_JPRB,1.01_JPRB,1.03_JPRB,1.04_JPRB,1.05_JPRB,1.06_JPRB,  &
    &   1.06_JPRB,1.05_JPRB,1.04_JPRB,1.03_JPRB,1.01_JPRB,1.00_JPRB,  &
    &   0.98_JPRB,0.97_JPRB,0.96_JPRB,0.95_JPRB,0.95_JPRB,0.96_JPRB,  &
    &   0.97_JPRB,0.99_JPRB,1.01_JPRB,1.02_JPRB,1.02_JPRB,1.02_JPRB/)
 !HSCAT wind errors, NSCAT6, 2nd idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,2) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,2) = idem !v
  !ratio(error(u)) = f(cellno), cellno=1,38,1
  ECTERR_HSCAT50_UVBYCELL(:,125) = 1.00_JPRB !default values:
  ECTERR_HSCAT50_UVBYCELL(:,124) = 1.00_JPRB !  no cross-track modulation
 !RSCAT wind errors, NSCAT6, 3rd idx of last dim of ECTERO
  !mean errors depending on u/v components
  !ECTERO(NSCATT,NSCAT6SQ,125,3) = TBD by namelist, depending on the application !u
  !ECTERO(NSCATT,NSCAT6SQ,124,3) = idem !v
  !ratio(error(u)) = f(cellno), cellno=1,21,1
  ECTERR_RSCAT50_UVBYCELL(:,125) = 1.00_JPRB !default values:
  ECTERR_RSCAT50_UVBYCELL(:,124) = 1.00_JPRB !  no cross-track modulation

! RADAR : 
  ECTERO(NRADAR,1,192,:) = 1.5_JPRB
  ECTERO(NRADAR,1,195,:) = 1.5_JPRB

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
  NFREQ_SEV=5
  NLON_GRIB=1150
  NLAT_GRIB=700
  ZSAMPL_RADAR=5000.
  LVARBC_APD=.FALSE.

  LMKCMARPL(:,:)=.FALSE. ! init lmkcmarpl !VOIR coherence ds screening avec declaration commune
  LSCAT_REORDER(:)=.FALSE.
  ASCAT_XYGRID=25000._JPRB

  INbTypeObs       = 100   ! nombre de blocs de donnees BUFR contenus dans param.cfg par defaut
  INbTypeNetcdf    = 1     ! nombre de blocs de donnees NETCDF contenus dans param.cfg par defaut
  INbAllowedGpssol = 500   ! nombre de GPSSOL autorise par defaut dans list.gpssol
  GpssolMethod     = 'NULL'! methode de selection des Gpssol : 'MEAN' pour moyenne/Timeslot,
                           !'CENT' pour l'obs la plus proche du centre du timeslot

  llignore_tpd = .FALSE.   ! activate tangent point drift (gpsro)
  ll_applyqc1  = .TRUE.    ! see SUBROUTINE Gpsro in bator_decodbufr_mod.F90 
  ll_applyqc2  = .TRUE.    ! see SUBROUTINE Gpsro in bator_decodbufr_mod.F90
  ll_applyqc3  = .TRUE.    ! see SUBROUTINE Gpsro in bator_decodbufr_mod.F90
  NbMaxLevels  = 300       ! (gpsro max number of levels)

  NbTempMaxLevels = 5000   ! tempomm max number of levels
  TempSondOrTraj  = .TRUE. ! true = sondage vertical, false = trajectoire
  TempSondSplit   = .FALSE.! true = on coupe le radiosondage/timeslot, false = profil simple
                           ! si TempSondOrTraj = false, n'a aucun effet.
  ElimTemp0       = .TRUE. ! suppression des TEMP sans delta lat/lon/time si .TRUE.
  ElimPilot0      = .TRUE. ! suppression des PILOT sans delat lat/lon/time si .TRUE.
  NFREQVERT_TPHR  = 100
  NbMinLevelHr    = 200    ! nombre minimum de niveaux pour un temp HR

  LPacome         = .FALSE.! autorise les radome francais si .TRUE.
  Origine(1:20)   = -1     ! on rejette tous les radome francais par defaut

  PaobProdList(1:10) = (/-9,-9,-9,-9,-9,-9,-9,-9,-9,-9/) ! aucun centre par defaut
  PaobDomain(1:5)    = (/0.,0.,0.,0.,0./)                ! domaine nul par defaut
  PaobLevel(1:4)     = (/100000,85000,70000,50000/)      ! niveaux
  PaobDist(1,1:3)    = (/100000,200000,NABSI/)           ! distances
  PaobDist(2,1:3)    = (/10000,100000,200000/)

  FORCE_MTD_POOL_BALANCE = 0    ! Imposer la methode de repartition de charge
  PACKETSIZE_POOL_BALANCE = 64  ! Taille des packets pour la répartition de charge

! ----->> structure initialisation for each satellite sensor
!         default : no data will be extracted
  DO xx=-1,NMxSat
    TS_AMSUA(xx)%t_select   = SATOBSSEL(1,0,-9,-9,.TRUE.,15,-9,.TRUE.) 
    TS_AMSUA(xx)%t_satsid   = SATOBSSID(-9,.TRUE.) 
    TS_AMSUB(xx)%t_select   = SATOBSSEL(1,2,-9,-9,.TRUE.,5,-9,.TRUE.) 
    TS_AMSUB(xx)%t_satsens  = SATOBSSENS(-9,.TRUE.) 
    TS_ATMS(xx)%t_select    = SATOBSSEL(1,0,-9,-9,.FALSE.,22,-9,.TRUE.)
    TS_ATMS(xx)%t_satsens   = SATOBSSENS(-9,.TRUE.)
    TS_SSMIS(xx)%t_select   = SATOBSSEL(66,6,-9,-9,.TRUE.,24,-9,.TRUE.) 
    TS_SSMIS(xx)%t_satsid   = SATOBSSID(-9,.TRUE.) 
    TS_SSMI(xx)%t_select    = SATOBSSEL(1,2,-9,-9,.TRUE.,7,-9,.TRUE.) 
    TS_SSMI(xx)%t_satsid    = SATOBSSID(-9,.TRUE.) 
    TS_SSMI(xx)%t_surf      = SATOBSSURF(.FALSE.,.TRUE.) 
    TS_HIRS(xx)%t_select    = SATOBSSEL(1,1,-9,-9,.TRUE.,19,-9,.TRUE.) 
    TS_IASI(xx)%t_select    = SATOBSSEL(0,0,-9,-9,.TRUE.,500,-9,.TRUE.) 
    TS_CRIS(xx)%t_select    = SATOBSSEL(0,0,-9,-9,.TRUE.,331,-9,.TRUE.)
    TS_AIRS(xx)%t_select    = SATOBSSEL(2,1,-9,-9,.FALSE.,324,-9,.TRUE.) 
    TS_GEOWIND(xx)%t_select = SATOBSWIND('TBD',0,.FALSE.,-9,-9,.TRUE.)
    TS_SEVIRI(xx)%t_select  = SATOBSSEL(0,0,-1,-1,.FALSE.,12,-9,.TRUE.)
    TS_SEVIRI(xx)%t_satsens = SATOBSSENS(-9,.TRUE.)
    TS_GMI(xx)%t_select     = SATOBSSEL(1,0,-1,-1,.FALSE.,9,-1,.TRUE.)
    NFTS_SEVIRI(xx)         = NF_SATOBSSEL(1,8,-9,.TRUE.)
  ENDDO

! ----->> actual (38t1) default values for SEVIRI selection structure
  TS_SEVIRI(55)%t_select%ChannelsList(1:8) = (/4,5,6,7,8,9,10,11/)
  TS_SEVIRI(55)%t_satsens%ModSensor = -1
  TS_SEVIRI(56)%t_select%ChannelsList(1:8) = (/4,5,6,7,8,9,10,11/)
  TS_SEVIRI(56)%t_satsens%ModSensor = -1
  TS_SEVIRI(257)%t_select%ChannelsList(1:4) = (/2,3,4,6/)
  TS_SEVIRI(257)%t_satsens%ModSensor = 22
  TS_SEVIRI(259)%t_select%ChannelsList(1:4) = (/2,3,4,6/)
  TS_SEVIRI(259)%t_satsens%ModSensor = 22

! ----->> actual (36t1) default values for AMSUA selection structure
!  TS_AMSUA(206)%t_select%ChannelsList(:) = -1
  TS_AMSUA(206)%t_select%TabFov(1:15) = (/ 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29 /)
  TS_AMSUA(206)%t_select%TabFovInterlace(1:15) = (/ 2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 /) 
  TS_AMSUA(206)%t_satsid%ModSid = -1
!  TS_AMSUA(207)%t_select%ChannelsList(:) = -1
  TS_AMSUA(207)%t_select%TabFov(1:15) = (/ 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29 /)
  TS_AMSUA(207)%t_select%TabFovInterlace(1:15) = (/ 2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 /)
  TS_AMSUA(207)%t_satsid%ModSid = -1
!  TS_AMSUA(209)%t_select%ChannelsList(:) = -1
  TS_AMSUA(209)%t_select%TabFov(1:15) = (/ 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29 /)
  TS_AMSUA(209)%t_select%TabFovInterlace(1:15) = (/ 2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 /)
  TS_AMSUA(209)%t_satsid%ModSid = -1
!  TS_AMSUA(223)%t_select%ChannelsList(:) = -1
  TS_AMSUA(223)%t_select%TabFov(1:15) = (/ 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29 /)
  TS_AMSUA(223)%t_select%TabFovInterlace(1:15) = (/ 2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 /)
  TS_AMSUA(223)%t_satsid%ModSid = -1
!  TS_AMSUA(4)%t_select%ChannelsList(:) = -1
  TS_AMSUA(4)%t_select%TabFov(1:15) = (/ 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29 /)
  TS_AMSUA(4)%t_select%TabFovInterlace(1:15) = (/ 2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 /)
  TS_AMSUA(4)%t_satsid%ModSid = -1
!  TS_AMSUA(784)%t_select%ChannelsList(:) = -1
  TS_AMSUA(784)%t_select%TabFov(1:15) = (/ 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29 /)
  TS_AMSUA(784)%t_select%TabFovInterlace(1:15) = (/ 2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 /)
  TS_AMSUA(784)%t_satsid%ModSid = 222

! ----->> actual (36t1) default values for AMSUB selection structure
!  TS_AMSUB(207)%t_select%ChannelsList(:) = -1
  TS_AMSUB(207)%t_select%TabFov(1:15) = (/ 2,8,14,20,26,32,38,44,50,56,62,68,74,80,86 /)
  TS_AMSUB(207)%t_select%TabFovInterlace(1:15) = (/ 5,11,17,23,29,35,41,47,53,59,65,71,77,83,89 /)
  TS_AMSUB(207)%t_satsens%ModSensor = -1
!  TS_AMSUB(208)%t_select%ChannelsList(:) = -1
  TS_AMSUB(208)%t_select%TabFov(1:15) = (/ 2,8,14,20,26,32,38,44,50,56,62,68,74,80,86 /)
  TS_AMSUB(208)%t_select%TabFovInterlace(1:15) = (/ 5,11,17,23,29,35,41,47,53,59,65,71,77,83,89 /)
  TS_AMSUB(208)%t_satsens%ModSensor = -1
!  TS_AMSUB(209)%t_select%ChannelsList(:) = -1
  TS_AMSUB(209)%t_select%TabFov(1:15) = (/ 2,8,14,20,26,32,38,44,50,56,62,68,74,80,86 /)
  TS_AMSUB(209)%t_select%TabFovInterlace(1:15) = (/ 5,11,17,23,29,35,41,47,53,59,65,71,77,83,89 /)
  TS_AMSUB(209)%t_satsens%ModSensor = -1
!  TS_AMSUB(4)%t_select%ChannelsList(:) = -1
  TS_AMSUB(4)%t_select%TabFov(1:15) = (/ 2,8,14,20,26,32,38,44,50,56,62,68,74,80,86 /)
  TS_AMSUB(4)%t_select%TabFovInterlace(1:15) = (/ 5,11,17,23,29,35,41,47,53,59,65,71,77,83,89 /)
  TS_AMSUB(4)%t_satsens%ModSensor = 15
!  TS_AMSUB(223)%t_select%ChannelsList(:) = -1
  TS_AMSUB(223)%t_select%TabFov(1:15) = (/ 2,8,14,20,26,32,38,44,50,56,62,68,74,80,86 /)
  TS_AMSUB(223)%t_select%TabFovInterlace(1:15) = (/ 5,11,17,23,29,35,41,47,53,59,65,71,77,83,89 /)
  TS_AMSUB(223)%t_satsens%ModSensor = 15

! ----->> actual (37t1) default values for ATMS selection structure
  TS_ATMS(224)%t_select%TabFov(:)= -1
  TS_ATMS(224)%t_select%ChannelsList(:) = -1
  TS_ATMS(224)%t_satsens%ModSensor = 19

! ----->> actual (36t1) default values for HIRS selection structure
!  TS_HIRS(207)%t_select%ChannelsList(:) = -1
  TS_HIRS(207)%t_select%TabFov(1:14) = (/ 1,5,9,13,17,21,25,29,33,37,41,45,49,53 /)
  TS_HIRS(207)%t_select%TabFovInterlace(1:14) = (/ 3,7,11,15,19,23,27,31,35,39,43,47,51,55 /)
!  TS_HIRS(208)%t_select%ChannelsList(:) = -1
  TS_HIRS(208)%t_select%TabFov(1:14) = (/ 1,5,9,13,17,21,25,29,33,37,41,45,49,53 /)
  TS_HIRS(208)%t_select%TabFovInterlace(1:14) = (/ 3,7,11,15,19,23,27,31,35,39,43,47,51,55 /)
!  TS_HIRS(4)%t_select%ChannelsList(:) = -1
  TS_HIRS(4)%t_select%TabFov(1:14) = (/ 1,5,9,13,17,21,25,29,33,37,41,45,49,53 /)
  TS_HIRS(4)%t_select%TabFovInterlace(1:14) = (/ 3,7,11,15,19,23,27,31,35,39,43,47,51,55 /)
!  TS_HIRS(223)%t_select%ChannelsList(:) = -1
  TS_HIRS(223)%t_select%TabFov(1:14) = (/ 1,5,9,13,17,21,25,29,33,37,41,45,49,53 /)
  TS_HIRS(223)%t_select%TabFovInterlace(1:14) = (/ 3,7,11,15,19,23,27,31,35,39,43,47,51,55 /)

! ----->> actual (36t1) default values for SSMI selection structure
  DO xx=13, 15
    TS_SSMI(xx)%t_select%ChannelsList(:) = -1
    TS_SSMI(xx)%t_select%TabFov(1:11) = (/ 1,7,13,19,25,31,37,43,49,55,61 /)
    TS_SSMI(xx)%t_select%TabFovInterlace(1:11) = (/ 4,10,16,22,28,34,40,46,52,58,64 /)
    TS_SSMI(xx)%t_satsid%ModSid = xx + 233
    TS_SSMI(xx)%t_surf%SurfList(5) = .TRUE.
  ENDDO 

! ----->> actual (36t1) default values for SSMIS selection structure
  TS_SSMIS(249)%t_select%ChannelsList(:) = -1
  TS_SSMIS(249)%t_select%TabFov(1:15) = (/ 1,5,9,13,17,21,25,29,33,37,41,45,49,53,57 /) 
  TS_SSMIS(249)%t_select%TabFovInterlace(1:15) = (/ 3,7,11,15,19,23,27,31,35,39,43,47,51,55,59 /)
  TS_SSMIS(249)%t_satsid%ModSid = -1
  DO xx=285, 286
    TS_SSMIS(xx)%t_select%ChannelsList(:) = -1
    TS_SSMIS(xx)%t_select%TabFov(1:15) = (/ 1,5,9,13,17,21,25,29,33,37,41,45,49,53,57 /)
    TS_SSMIS(xx)%t_select%TabFovInterlace(1:15) = (/ 3,7,11,15,19,23,27,31,35,39,43,47,51,55,59 /)
    TS_SSMIS(xx)%t_satsid%ModSid = -1
  ENDDO

! ----->> actual (36t1) default values for IASI selection structure
  TS_IASI(4)%t_select%NbChannels = 314
  TS_IASI(4)%t_select%ChannelsList(:) = -1
  TS_IASI(4)%t_select%TabFov(1:15) = (/ 1,9,17,25,33,41,49,57,65,73,81,89,97,105,113 /)
  TS_IASI(4)%t_select%TabFovInterlace(1:15) = (/ 5,13,21,29,37,45,53,61,69,77,85,93,101,109,117 /)
  TS_IASI(3)%t_select%NbChannels = 314
  TS_IASI(3)%t_select%ChannelsList(:) = -1

! ----->> actual (38t1) default values for CRIS selection structure (ECMWF & MF)
  TS_CRIS(224)%t_select%ChannelsList(1:331) = (/    1,    3,    5,    7,    9,   11,   13,   15,   17,   19, &
                                               &   21,   23,   25,   27,   29,   31,   33,   35,   37,   39, &
                                               &   41,   43,   45,   47,   49,   51,   53,   55,   57,   59, &
                                               &   61,   63,   65,   67,   69,   71,   73,   75,   77,   79, &
                                               &   81,   83,   85,   87,   89,   91,   93,   95,   97,   99, &
                                               &  101,  103,  105,  107,  109,  111,  113,  117,  121,  125, &
                                               &  127,  129,  131,  133,  137,  141,  145,  147,  149,  153, &
                                               &  157,  161,  165,  169,  173,  177,  181,  185,  189,  193, &
                                               &  197,  201,  205,  209,  213,  217,  221,  225,  229,  233, &
                                               &  237,  241,  245,  249,  253,  257,  261,  265,  269,  273, &
                                               &  277,  281,  285,  289,  293,  297,  301,  305,  309,  313, &
                                               &  317,  321,  325,  329,  333,  337,  341,  345,  349,  353, &
                                               &  357,  361,  365,  369,  373,  377,  381,  385,  389,  393, &
                                               &  397,  401,  405,  409,  413,  417,  421,  425,  429,  433, &
                                               &  437,  441,  445,  449,  453,  457,  461,  465,  469,  473, &
                                               &  477,  481,  485,  489,  493,  497,  501,  505,  509,  513, &
                                               &  517,  521,  525,  529,  533,  537,  541,  545,  549,  553, &
                                               &  557,  561,  565,  569,  573,  577,  581,  585,  589,  593, &
                                               &  597,  601,  605,  609,  613,  617,  621,  625,  629,  633, &
                                               &  637,  641,  645,  649,  653,  657,  661,  665,  669,  673, &
                                               &  677,  681,  685,  689,  693,  697,  701,  705,  709,  713, &
                                               &  717,  721,  725,  729,  733,  737,  741,  745,  749,  753, &
                                               &  757,  761,  765,  769,  773,  777,  781,  785,  789,  793, &
                                               &  797,  801,  805,  809,  813,  817,  821,  825,  829,  833, &
                                               &  837,  841,  845,  849,  853,  857,  861,  865,  869,  873, &
                                               &  877,  881,  885,  889,  893,  897,  901,  905,  909,  913, &
                                               &  917,  921,  925,  929,  933,  937,  941,  945,  949,  953, &
                                               &  957,  961,  965,  969,  973,  977,  981,  985,  989,  993, &
                                               &  997, 1001, 1005, 1009, 1013, 1017, 1021, 1025, 1029, 1033, &
                                               & 1037, 1041, 1045, 1049, 1053, 1057, 1061, 1065, 1069, 1073, &
                                               & 1077, 1081, 1085, 1089, 1093, 1097, 1101, 1105, 1109, 1113, &
                                               & 1117, 1121, 1125, 1129, 1133, 1137, 1141, 1145, 1149, 1153, &
                                               & 1157, 1161, 1165, 1169, 1173, 1177, 1181, 1185, 1189, 1193, &
                                               & 1251 /)
  TS_CRIS(224)%t_select%TabFov(1:30) = (/ 5,14,23,32,41,50,59,68,77,86,95,104,113,122,131,140,149,158,167, &
                                       &  176,185,194,203,212,221,230,239,248,257,266 /)
  TS_CRIS(224)%t_select%TabFovInterlace(1:30) = (/ 5,14,23,32,41,50,59,68,77,86,95,104,113,122,131,140,149, &
                                                & 158,167,176,185,194,203,212,221,230,239,248,257,266 /)

! NESDIS SELECTION
!  TS_CRIS(224)%t_select%ChannelsList(1:399) = (/ 27,28,31,32,33,37,49,51,53,59,61,63,64,65,67,69,71,&
!   & 73,75,79,80,81,83,85,87,88,89,93,95,96,99,101,102,104,106,107,111,113,116,120,123,124,125,126,&
!   & 130,132,133,136,137,138,142,143,144,145,147,148,150,151,153,154,155,157,158,159,160,161,162,163,&
!   & 164,165,166,168,170,171,173,175,181,183,198,208,211,216,224,228,236,238,242,248,266,268,279,283,&
!   & 311,317,330,333,334,338,340,341,342,349,352,358,361,364,366,367,368,378,390,391,392,394,395,396,&
!   & 397,398,399,404,427,447,464,473,482,484,501,529,556,557,558,560,561,562,564,565,566,569,573,574,&
!   & 577,580,581,584,585,587,590,591,594,597,598,601,604,607,611,614,616,617,619,622,626,628,634,637,&
!   & 638,640,641,642,644,646,647,650,651,652,654,655,657,659,663,667,670,707,710,713,716,730,735,736,&
!   & 739,743,744,746,748,751,754,755,756,757,758,760,761,762,763,766,767,768,771,772,773,776,777,778,&
!   & 779,780,782,783,784,785,786,787,788,789,790,791,792,794,796,798,800,802,803,804,806,807,808,809,&
!   & 811,812,814,816,819,820,821,822,823,824,825,826,827,828,829,830,831,832,833,834,835,836,838,839,&
!   & 840,842,843,844,845,846,847,848,849,850,851,852,853,854,856,861,862,864,865,866,867,869,871,872,&
!   & 874,876,878,879,880,884,886,887,888,889,890,900,921,924,927,945,991,994,1007,1015,1030,1094,1106,&
!   & 1130,1132,1133,1135,1142,1147,1148,1149,1150,1151,1152,1153,1154,1155,1156,1157,1158,1159,1160,1161,&
!   & 1162,1163,1164,1165,1166,1167,1168,1169,1170,1171,1172,1173,1174,1175,1177,1178,1179,1180,1181,1187,&
!   & 1189,1190,1192,1193,1194,1196,1197,1198,1199,1200,1202,1203,1204,1206,1207,1208,1210,1212,1214,1215,&
!   & 1217,1218,1220,1222,1224,1226,1228,1229,1231,1232,1234,1235,1236,1237,1238,1239,1241,1242,1243,1244,&
!   & 1245,1247,1250,1270,1271,1282,1285,1288,1290,1293,1298,1301 /)

! ----->> actual (36t1) default values for AIRS selection structure
  TS_AIRS(784)%t_select%ChannelsList(:) = -1
  TS_AIRS(784)%t_select%TabFov(1:35) = (/ 13,14,15,19,20,21,25,26,27,31,32,33,37,38,39,43,44,45,&
                                        & 49,50,51,55,56,57,61,62,63,67,68,69,73,74,75,79,80 /)

! ----->> actual (36t1) default values for GEOWIND selection structure
  DO xx=3,4
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1) = .TRUE.
  ENDDO
  TS_GEOWIND(54)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
  TS_GEOWIND(54)%t_select%LCanal(1:3) = (/.TRUE.,.TRUE.,.TRUE./)
  DO xx=55,57
    TS_GEOWIND(xx)%t_select%CSeries = 'MSG'
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1:3) = (/.TRUE.,.TRUE.,.TRUE./)
  ENDDO
  DO xx=171,172
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1:3) = (/.TRUE.,.TRUE.,.TRUE./)
  ENDDO
  DO xx=173,174  ! Himawari 8 onwards (Himawari Third Generation), multispectral instrument AHI
    TS_GEOWIND(xx)%t_select%CSeries = 'HTG'
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1:3) = (/.TRUE.,.TRUE.,.TRUE./)
  ENDDO
  DO xx=206,209
    TS_GEOWIND(xx)%t_select%DataStream(14:15,176) = 1   ! Barrow,Rothera/CIMSS
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1) = .TRUE.
  ENDDO
  DO xx=223,224
    TS_GEOWIND(xx)%t_select%DataStream(14:15,176) = 1    ! Barrow,Rothera/CIMSS
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1) = .TRUE.
  ENDDO
  DO xx=254,258
    TS_GEOWIND(xx)%t_select%CSeries = 'GOES-M'
    TS_GEOWIND(xx)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
    TS_GEOWIND(xx)%t_select%LCanal(1:3) = (/.TRUE.,.TRUE.,.TRUE./)
  ENDDO
  TS_GEOWIND(259)%t_select%CSeries = 'GOES-P'
  TS_GEOWIND(259)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
  TS_GEOWIND(259)%t_select%LCanal(1:3) = (/.TRUE.,.TRUE.,.TRUE./)
  TS_GEOWIND(783)%t_select%DataStream(10:13,176) = 1    ! Tromso,McMurdo,Sodankyla,Fairbanks/CIMSS
  TS_GEOWIND(783)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
  TS_GEOWIND(783)%t_select%LCanal(1:5) = (/.TRUE.,.TRUE.,.TRUE.,.FALSE.,.TRUE./)
  TS_GEOWIND(784)%t_select%DataStream(10:13,176) = 1    ! Tromso,McMurdo,Sodankyla,Fairbanks/CIMSS
  TS_GEOWIND(784)%t_select%ICepCanal(1:7) = (/1,2,0,-9,5,-9,3/)
  TS_GEOWIND(784)%t_select%LCanal(1:5) = (/.TRUE.,.TRUE.,.TRUE.,.FALSE.,.TRUE./)

  TS_GEOWIND(:)%t_select%QiTemplate(254) = 3
  TS_GEOWIND(54)%t_select%QiTemplate(254) = 1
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
  SIGMAO_COEF(:)=.9_JPRB

! Initialisation des variables de perturbation des observations
  LPERTOBS=.FALSE.
  NMEMBER=0

  OPEN (BATNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED',ERR=901)
  READ (BATNAM,NADIRS,ERR=902,END=903)
901 CONTINUE
  CLOSE(BATNAM)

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
  ECTERO(NSCATT,NSCAT6SQ,124:125,1) = ECTERO(NSCATT,NSCAT6SQ,124:125,1) * SIGMAO_COEF(NSCATT)

  ALLOCATE(tconfig(INbTypeObs),STAT=iretalloc)
  IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate tconfig(:)")
  ALLOCATE(netconfig(INbTypeNetcdf),STAT=iretalloc)
  IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate netconfig(:)")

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

  WRITE(BATOUT,'("ZSAMPL_RADAR    = ",F14.5)') ZSAMPL_RADAR
  WRITE(BATOUT,'("NbTempMaxLevels = ", I5)') NbTempMaxLevels
  WRITE(BATOUT,'("TempSondOrTraj  = ", L8)') TempSondOrTraj
  WRITE(BATOUT,'("TempSondSplit   = ",L8)') TempSondSplit
  WRITE(BATOUT,'("NbMinLevelHr    = ",I3.3)') NbMinLevelHr
  WRITE(BATOUT,'("PaobDomain      = ",4(F7.2,1x),F4.2)') PaobDomain
  WRITE(BATOUT,'("PaobProdList    = ",10(i3,1x))') PaobProdList
  WRITE(BATOUT,'("LPacome         = ",L8)') LPacome
  WRITE(BATOUT,'("Origine         = ",20(I3,1x))') Origine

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

SUBROUTINE bator_initgene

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

  INTEGER(KIND=JPIM) :: jobs, jw, inlv, icodmes, inws, iovnm, jwagon
  INTEGER(KIND=JPIM) :: ipool, iotp, isst, iretalloc, IndexObsMax
  INTEGER(KIND=JPIM) :: itslot(INBOBS)
  INTEGER(KIND=JPIM) :: itdate(INBOBS), itheure(INBOBS)
  LOGICAL            :: LL_FLAG60SEC(INBOBS)
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_INITGENE',0,ZHOOK_HANDLE)
  ALLOCATE (ZDATALOC(INBOBS,9),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR :  bator_initgene() cannot allocate memory for ZDATALOC(:,:)')
  ZDATALOC(:,:) = 0

  jwagon      = 0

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
!===============================================================================

SUBROUTINE bator_initdate

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    03/2005
!       initialisation des dates
!  F. Guillaume : fichier ficdate obligatoire
!                 rajout de la difference de temps du centre
!                 du slot / debut du slot en secondes
!                 - tient compte des secondes 9/2014
!-------------------------------------------------------------

  INTEGER(KIND=JPIM) :: j, iret
  INTEGER(KIND=JPIM) :: FinSeconds, DebSeconds, JumpDay
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_INITDATE',0,ZHOOK_HANDLE)

! initialisation itsl   cf to_odb.F90
  NANDAT = NDATE
  NANTIM = NRESO*10000
  IT_DATE_SLOT(:,:)=0
  CenterSlots(:,:) = 0
  OPEN(55,FILE='ficdate',ACTION='read',FORM='formatted',STATUS='old',IOSTAT=iret)
  IF (iret /= 0) THEN
    CALL Abor1("** ERROR -  BATOR_INITDATE : cannot find ficdate file")
  ENDIF
  DO j=0,INBSLOT
    READ(55,'(i8,i6)') IT_DATE_SLOT(j,1),IT_DATE_SLOT(j,2)
  ENDDO
  DO j=0,INBSLOT-1
    IF (it_date_slot(j,2) > it_date_slot(j+1,2)) THEN 
      JumpDay = 86400
    ELSE
      JumpDay = 0
    ENDIF
    DebSeconds = (it_date_slot(j,2)/10000) * 3600 + (MOD(it_date_slot(j,2),10000)/100) * 60
    FinSeconds = JumpDay + (it_date_slot(j+1,2)/10000) * 3600 + (MOD(it_date_slot(j+1,2),10000)/100) * 60
    CenterSlots(j+1,3) = MOD(DebSeconds + (FinSeconds - DebSeconds) / 2,86400)
    CenterSlots(j+1,2) = MOD((CenterSlots(j+1,3) / 3600),24) * 10000 + &
                       & (MOD(CenterSlots(j+1,3),3600) / 60) * 100 + &
                       & MOD(MOD(CenterSlots(j+1,3),3600),60)
    IF (it_date_slot(j,2) > CenterSlots(j+1,2)) THEN
      CenterSlots(j+1,1) = it_date_slot(j+1,1)
    ELSE
      CenterSlots(j+1,1) = it_date_slot(j,1)
    ENDIF
    WRITE(BATOUT,'("Centerslot(",I2,") ",I8,1X,I6," - sec. ",I5)') j+1, CenterSlots(j+1,1), CenterSlots(j+1,2),&
                                                              & CenterSlots(j+1,3)
  ENDDO
  CLOSE(55)
  IDATDEB = (IT_DATE_SLOT(0,1)-20000000)*10000+IT_DATE_SLOT(0,2)/100
  IDATFIN = (IT_DATE_SLOT(INBSLOT,1)-20000000)*10000+IT_DATE_SLOT(INBSLOT,2)/100

  IF (LHOOK) CALL DR_HOOK('BATOR_INITDATE',1,ZHOOK_HANDLE)
END SUBROUTINE bator_initdate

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
      CASE ('saphir')
        knbw   =  6
        kilsup = 10
        kilw   =  7
      CASE ('amsub')
        knbw   =  5
        kilsup = 10
        kilw   =  7
      CASE ('atms')
        knbw   =  TS_ATMS(-1)%t_select%nbchannels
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
        kilsup = 14
      CASE ('sev')
        knbw   = TS_SEVIRI(-1)%t_select%nbchannels
        kilsup = 9
        kilw   = 7
      CASE ('gpsro') ! Allow for a maximum of 'NbMaxLevels' levels per profile.
        knbw   =   1
        kilw   =   9
        kilsup =   5
        kcoobs =   NbMaxLevels
      CASE ('ssmi')
        knbw   =  7
        kilsup = 10
        kilw   =  7
      CASE ('ssmis')
        knbw   = 24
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
      CASE ('aeolus') !TOCH
        kcoobs = naeolus_hdrperbrc
        knbw   = naeolus_variable !* kcoobs !TOCH
        kilsup = 3
      CASE ('synop')
        knbw = 13
        kilsup = 1
      CASE ('buoyomm','moored')
        knbw = 6
        kilsup = 0
      CASE ('drift')
        knbw = 4
        kilsup = 0
      CASE ('temp')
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
      CASE ('cyclo')
        kcoobs = 25 ! cyclone + paobvent
        knbw = 4
        kilsup = 0
      CASE ('gmi')
        knbw = 9
        kilw = 7
        kilsup = 10
      CASE DEFAULT
        WRITE(cl_error,'("Fichier REFDATA incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ELSEIF(TRIM(kcdata) == 'GRIB') THEN  
    kilsup = 0
    SELECT CASE (kctype)
      CASE ('sev')
        knbw   =  8
        kilsup = 12
        kilw   =  7
      CASE ('sevb')
        knbw   =  8
        kilsup = 12
        kilw   =  7
      CASE DEFAULT
        WRITE(cl_error,'("Fichier REFDATA incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ELSEIF (TRIM(kcdata) == 'NETCDF') THEN
    SELECT CASE (kctype)
      CASE ('seviri')
        knbw   =  8
        kilsup = 12
        kilw   =  7
      CASE DEFAULT
        WRITE(cl_error,'("Fichier REFDATA incorrect : type ",A16," inconnu.")') kctype
        CALL Abor1(TRIM(cl_error))
    END SELECT
  ENDIF

END SUBROUTINE bator_initlong

END MODULE BATOR_INIT_MOD
!=============================================================

