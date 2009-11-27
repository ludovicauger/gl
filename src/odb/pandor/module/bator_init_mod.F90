MODULE BATOR_INIT_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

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
!-------------------------------------------------------------
! Modifications  ODB
!  18/01/2000 : Puech D. : utilisation des yom arpege
!         -> bator_init, bator_initarp
!  10/04/2007 : Trojakova A. : initialization of NLON_GRIB,NLAT_GRIB
!                              and case sevb 
!  04/10/2007 : Samuel Westrelin : ajout ECTERO(NPAOB,vent surface et altitude)
!-------------------------------------------------------------

USE BATOR_IMPR_MOD
USE YOMCOCTP, ONLY : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT, NPAOB, NSCATTSQ, NSCAT2SQ, NSCAT3SQ, NRADAR
USE YOMCMA, ONLY : NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMERSCA, ONLY : ASCAT_RESOL
USE YOMOBS, ONLY : LMKCMARPL
USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RPI, RD, RG
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMDYNCORE, ONLY : RCORIOI

implicit none
REAL(KIND=JPRB) :: Z_VAL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "bator_namelist.h"

! - 0 -  declarations et initialisations
!--------------------------------------------

! unites logiques
IF (LHOOK) CALL DR_HOOK('BATOR_INITLOC',0,ZHOOK_HANDLE)
BATOUT   = 6     
NULOBI   = 11
NULFLN   = 13
BATNAM   = 14
NULNAM   = 4

! ------ init arpege ------------------------
open (NULNAM,STATUS='OLD',FORM='FORMATTED',ERR=904)
call SETCOMCM(NULOUT)       ! yomcma
call SUCMOCTP(NULOUT)       ! yomcoctp
call SUCMAD1                ! yomcmddr
call SUVNMB(NULOUT)         ! nvnumb
call SUDYNCORE              ! yomdyncore
call SUCST(NULOUT,20000101,0,0) ! yomcst
close(NULNAM)

!--------PASSIF/ACTIF-------------------------------
IPACTIF(:) = 0 
IPPASSIF(:) = 0
IPPASSIF(NVNUMB( 6)) = 1   ! eau precipitable
IPPASSIF(NVNUMB(34)) = 1   ! RR
IPPASSIF(NVNUMB(45)) = 1   ! nebulosite totale
IPPASSIF(NVNUMB(46)) = 1   ! quantite de neige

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
! ECTERO(iotp, istp, ivnm, niveau)   istp=1,2 pour synop   1 à 5 pour satob  cf ecrerrstat
! SYNOP : variables initialisees 1, 11, 39, 41, 42, 58, 80, 92 - non init. 7, 91
ECTERO(NSYNOP,:,1,1)=Z_VAL                                         ! geopotentiel    itsp=1 ou 2 (ship)
ECTERO(NSYNOP,:,39,1)=1.4_JPRB                                     ! temperatures    itsp=1 ou 2 (ship)
ECTERO(NSYNOP,1,41:42,1)=2.0_JPRB                                  ! vents  itsp=1
ECTERO(NSYNOP,2,41:42,1)=3.0_JPRB                                  ! vents  itsp=2 (ship)
ECTERO(NSYNOP,:,58,1)=0.1_JPRB                                     ! humidite        itsp=1 ou 2 (ship)
ECTERO(NSYNOP,:,80,1)=0.1_JPRB ; ECTERO(NSYNOP,:,92,1)=0.1_JPRB    ! RR, q neige     itsp=1 ou 2 (ship)
ECTERO(NSYNOP,:,11,1)=1.5_JPRB                                     ! Ts  itsp=1 ou 2 (ship)

! AIREP : variables initialisees 2, 3, 4
ECTERO(NAIREP,1,2,1:19)=(/ 1.9_JPRB, 1.8_JPRB, 1.7_JPRB, 1.6_JPRB, &    ! airep tempe
 & 1.5_JPRB, 1.4_JPRB, 1.4_JPRB, 1.4_JPRB, 1.4_JPRB, 1.5_JPRB,  &
 & 1.6_JPRB, 1.7_JPRB, 1.8_JPRB, 1.9_JPRB, 2.0_JPRB, 2.1_JPRB, &
 & 2.2_JPRB, 2.3_JPRB, 2.4_JPRB /)  
ECTERO(NAIREP,1,2,1:19) = ECTERO(NAIREP,1,2,1:19) / 1.1_JPRB
ECTERO(NAIREP,1,3,1:19)=(/ 2.5_JPRB, 2.5_JPRB, 2.5_JPRB, 2.6_JPRB, &  ! airep vent
 & 2.7_JPRB, 2.8_JPRB, 3.2_JPRB, 3.4_JPRB, 3.8_JPRB, 4.0_JPRB, &
 & 4.1_JPRB, 4.2_JPRB, 4.2_JPRB, 4.2_JPRB, 4.2_JPRB, 4.3_JPRB, &
 & 4.6_JPRB, 4.8_JPRB, 5.0_JPRB /) 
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
ECTERO(NTEMP,1,2,1:19)=(/ 1.0_JPRB, 0.9_JPRB, 0.9_JPRB, 0.9_JPRB, &    ! tempes
 & 0.9_JPRB, 0.9_JPRB, 0.9_JPRB, 0.95_JPRB, 1.0_JPRB, 1.0_JPRB, &
 & 1.0_JPRB, 1.0_JPRB, 1.0_JPRB, 1.0_JPRB, 1.0_JPRB, 1.05_JPRB, &
 & 1.1_JPRB, 1.2_JPRB, 1.2_JPRB /)  
ECTERO(NTEMP,1,2,1:19) = ECTERO(NTEMP,1,2,1:19) / 1.2_JPRB
ECTERO(NTEMP,1,39,1:19) = ECTERO(NTEMP,1,2,1:19)
ECTERO(NTEMP,1,3,1:19)=(/ 2.3_JPRB, 2.3_JPRB, 2.3_JPRB, 2.4_JPRB, &  ! vents
 & 2.5_JPRB, 2.5_JPRB, 2.8_JPRB, 3.0_JPRB, 3.3_JPRB, 3.6_JPRB, &
 & 3.7_JPRB, 3.8_JPRB, 3.8_JPRB, 3.8_JPRB, 3.8_JPRB, 3.9_JPRB, &
 & 4.1_JPRB, 4.3_JPRB, 4.5_JPRB /)  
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


! RADAR : 
ECTERO(NRADAR,1,192,:) = 1.5_JPRB
ECTERO(NRADAR,1,195,:) = 1.5_JPRB

! init des tableaux pointeurs, compteurs de donnees
!-------------------------------------------------------------------
INBOTP(:) = 0    ! nb d'obs par type d'obs

! init du nombre de stations radar
!---------------------------------
JPXRADS = 0

!--------NAMELIST ----------------------------------
! initialisation namelist

! lecture des namelists
LLPRINT=.false.
NFREQ_SEV=5
NLON_GRIB=1150
NLAT_GRIB=700
LSEVIRIBIN=.FALSE.
LIASILOC=.FALSE.
LMFBUFR=.TRUE.

LMKCMARPL(:,:)=.FALSE. ! init lmkcmarpl !VOIR coherence ds screening avec declaration commune
LMKCMARPL(2,9)=.TRUE.
AQUA_FOV_SAUT  = 0; AQUA_SCL_SAUT  =   0; AQUA_FOV_BEGI  =   1
AQUA_SCL_BEGI  = 1; AQUA_FOV_END   = 999; AQUA_SCL_END   = 999
AIRS_FOV_SAUT  = 0; AIRS_SCL_SAUT  =   0; AIRS_FOV_BEGI  =   1
AIRS_SCL_BEGI  = 1; AIRS_FOV_END   = 999; AIRS_SCL_END   = 999
AMSUA_FOV_SAUT = 0; AMSUA_SCL_SAUT =   0; AMSUA_FOV_BEGI =   1
AMSUA_SCL_BEGI = 1; AMSUA_FOV_END  = 999; AMSUA_SCL_END  = 999
AMSUB_FOV_SAUT = 0; AMSUB_SCL_SAUT =   0; AMSUB_FOV_BEGI =   1
AMSUB_SCL_BEGI = 1; AMSUB_FOV_END  = 999; AMSUB_SCL_END  = 999
HIRS_FOV_SAUT  = 0; HIRS_SCL_SAUT  =   0; HIRS_FOV_BEGI  =   1
HIRS_SCL_BEGI  = 1; HIRS_FOV_END   = 999; HIRS_SCL_END   = 999
SSMI_FOV_SAUT  = 0; SSMI_SCL_SAUT  =   0; SSMI_FOV_BEGI  =   1
SSMI_SCL_BEGI  = 1; SSMI_FOV_END   = 999; SSMI_SCL_END   = 999
ASCAT_RESOL=25000._JPRB

LAMVMAP_SATBYCH(:,:)=.FALSE.
LAMVMAP_SATBYCH(:,1:3)=.TRUE. ! AMV from IR/VIS/cloudy WV
!LAMVMAP_SATBYCH(:,4)=.TRUE. ! AMV from several combined channels
!LAMVMAP_SATBYCH(:,5)=.TRUE. ! AMV from clear sky WV
!LAMVMAP_SATBYCH(:,6)=.TRUE. ! AMV from ozone
!LAMVMAP_SATBYCH(:,7)=.TRUE. ! AMV from (cloudy or clear sky) WV

open (BATNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED',ERR=901)
read (BATNAM,NADIRS,ERR=902,END=903)
901 continue
close(BATNAM)

if (LLPRINT) call bator_imprinit
LLPRINT=.false.

IF (LHOOK) CALL DR_HOOK('BATOR_INITLOC',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs ------------------
902  continue
WRITE(BATOUT,'(''bator_init : namelist - erreur de lecture '')')
STOP 1

903  continue
WRITE(BATOUT,'(''bator_init : namelist - fin de fichier sans NADIRS '')')
STOP 1

904  continue
WRITE(BATOUT,'(''bator_init : namelist - fin de fichier sans NAMDYNCORE et NAMSCEN '')')
STOP 1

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
!-------------------------------------------------------------

USE YOMCOCTP, ONLY : NGTHRB, NSRSCD, NATSCD, NTEMP, &
              NSHTCD, NROCSH, NSCATT
USE YOMVNMB, ONLY : NVNUMB
implicit none

INTEGER(KIND=JPIM) :: jobs, jw, inlv, icodmes, inws, iovnm, jwagon
INTEGER(KIND=JPIM) :: inbp0, ipool, iotp, isst
INTEGER(KIND=JPIM) :: itslot(INBOBS)
INTEGER(KIND=JPIM) :: itdate(INBOBS), itheure(INBOBS)
logical :: LL_FLAG60SEC(INBOBS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_INITGENE',0,ZHOOK_HANDLE)
allocate ( ZDATALOC(INBOBS,8) )
ZDATALOC(:,:)=0

inbp0=(INBOBS/INBPOOL)+1

jwagon=0
do jobs=1,INBOBS
  inlv = int(ZENT(jobs,NCINLV))
  iotp = int(ZENT(jobs,NCIOTP))
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  inws = 0

! decompte des vents
  do jw=1,inlv
    iovnm = int(ZWAGON(jwagon+jw,NCIVNM))
    if ( icodmes /= NGTHRB ) THEN  
      if ( iovnm == NVNUMB( 1) .or. iovnm == NVNUMB( 2) .or. &
       &  (iovnm == NVNUMB(56) .and. iotp /= NSCATT) ) &
       & inws = inws + 1  
    endif
  enddo
  ZDATALOC(jobs,1) = inlv + inws

! initialisation pour timeslots
  itdate(jobs)=int(ZENT(jobs,NCIDAT))
  itheure(jobs)=int(ZENT(jobs,NCIETM))
  itslot(jobs)=1
  LL_FLAG60SEC(jobs)=.false.

! determination du pool
  ipool=(jobs/inbp0)+1  ! numero de pool
  ZDATALOC(jobs,6)=ipool
  ITNBOPO(ipool)=ITNBOPO(ipool)+1
  INBOTP(iotp)=INBOTP(iotp)+1

! initialisation pour sst
  isst=0
  if ((icodmes == NSRSCD).or.(icodmes == NATSCD).or. &
  & ((iotp == NTEMP).and.(icodmes /= NSHTCD).and.(icodmes /= NROCSH))) then
    do jw=1,inlv
      if (int(ZWAGON(jwagon+jw,NCIVNM)) == NVNUMB(12)) isst=1
    enddo 
  endif    
  ZDATALOC(jobs,8) = isst

  jwagon=jwagon+inlv
enddo
write(BATOUT,*) 'Nb de wagons en final : ',int(sum(ZDATALOC(:,1)))

if (INBSLOT > 1) then
  call tslotdb(INBOBS,itdate,itheure,itslot,INBSLOT,IT_DATE_SLOT,LL_FLAG60SEC)
  do jobs=1,INBOBS
    ZDATALOC(jobs,7)=itslot(jobs)
  enddo
else
  ZDATALOC(:,7)=1
endif

IF (LHOOK) CALL DR_HOOK('BATOR_INITGENE',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_initgene
!===============================================================================

SUBROUTINE bator_initdate

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    03/2005
!       initialisation des dates
!-------------------------------------------------------------

USE yomana, only : NANDAT, NANTIM
implicit none

INTEGER(KIND=JPIM) :: j
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_INITDATE',0,ZHOOK_HANDLE)

! initialisation itsl   cf to_odb.F90
NANDAT = NDATE
NANTIM = NRESO*10000
IT_DATE_SLOT(:,:)=0
open(55,FILE='ficdate')
do j=0,INBSLOT
  read(55,'(i8,i6)') IT_DATE_SLOT(j,1),IT_DATE_SLOT(j,2)
enddo
!x IDATDEB=IT_DATE_SLOT(0,1)*100+IT_DATE_SLOT(0,2)/10000
!x IDATFIN=IT_DATE_SLOT(INBSLOT,1)*100+IT_DATE_SLOT(INBSLOT,2)/10000
IDATDEB=(IT_DATE_SLOT(0,1)-20000000)*10000+IT_DATE_SLOT(0,2)/100
IDATFIN=(IT_DATE_SLOT(INBSLOT,1)-20000000)*10000+IT_DATE_SLOT(INBSLOT,2)/100

IF (LHOOK) CALL DR_HOOK('BATOR_INITDATE',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_initdate

!=============================================================

SUBROUTINE bator_initsoh(kcd1soh)

INTEGER(KIND=JPIM), INTENT(OUT) :: kcd1soh
INTEGER(KIND=JPIM) :: j

! initialisation pour tovs  pre-processes
!----------------------------------------
kcd1soh = 0
do j=0,5
  kcd1soh = IBSET(kcd1soh,j)
enddo

! initialisation pour ssmi
!----------------------------------------
do j=10,14
  kcd1soh = IBSET(kcd1soh,j)
enddo

! initialisation pour tovs  brut
!----------------------------------------
kcd1soh = IBSET(kcd1soh,20)
kcd1soh = IBSET(kcd1soh,21)
kcd1soh = IBSET(kcd1soh,25)

RETURN
END SUBROUTINE bator_initsoh

!=============================================================

SUBROUTINE bator_initlong(kcdata,kctype,kcoobs,knbw,kilw,kilsup)

! kcoobs   1 bloc bufr -> kcoobs observations
! knbw = BUFR/GRIB : nb de wagon / observations
!        OBSOUL : nb total de wagons -> -9 = pas defini
! kilw = longueur d'un wagon
! kilsup = longueur des infos complementaires 

CHARACTER(len=8), INTENT(IN) :: kcdata
CHARACTER(len=16),  INTENT(IN) :: kctype
INTEGER(KIND=JPIM), INTENT(OUT) :: kcoobs,kilw,kilsup
INTEGER(KIND=JPIB) :: knbw

kcoobs=1 
knbw=-9 ; kilw=5 

if (trim(kcdata) == 'OBSOUL') then 
  kilsup=-999  ! format variable
elseif (trim(kcdata) == 'BUFR') then 
  kilsup=0
  select case (kctype)
    case ('airs')
      knbw=324 ; kilsup=11
    case ('aqua', 'amsua')
      knbw=15 ; kilsup=10
    case ('amsub')
      knbw=5 ; kilsup=10
    case ('ascat')
      knbw=8 ;kilw=14 ; kilsup=5
    case ('ersuwi')
      knbw=11 ;kilw=11 ; kilsup=5
    case ('hirs')
      knbw=19 ; kilsup=10
    case ('geowind')
      knbw=2 ; kilsup=8
    case ('sev')
      knbw=8 ; kilsup=9
    case ('qscat')
      knbw=16 ; kilsup=5
    case ('gpsro') ! Allow for a maximum of 300 levels per profile.
      knbw=1; kilw=9; kilsup=5; kcoobs=300
    case ('ssmi')
      knbw=7 ; kilsup=10
    case ('radarv')
      knbw=3; kilw=12; kilsup=0; kcoobs=262144
    case ('iasi')
      knbw=314 ; kilsup=11 ! for local use "knbw" can be bigger
                           ! it seems that this value is updated
                           ! when reading the iasi file (?)-RR
  end select
elseif(trim(kcdata) == 'GRIB') then  
  kilsup=0
  select case (kctype)
    case ('sev')
      knbw=8 ; kilsup=12
    case ('sevb')
      knbw=8 ; kilsup=12
  end select
endif

RETURN
END SUBROUTINE bator_initlong

END MODULE BATOR_INIT_MOD
!=============================================================
