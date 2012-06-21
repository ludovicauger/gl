SUBROUTINE RRTM_ECRT_140GP_MCICA &
 &( KL  , klon , klev, KCOLS ,&
 &  paer, paph , pap , &
 &  pts , pth  , pt  , &
 &  PEMIS, PEMIW , &
 &  pq     , pcco2, pozn, pcldf, ptaucldi , &
 &  PCLDFRAC, PTAUCLD, PCOLDRY, PWKL, PWX , &
 &  PTAUAERL, PAVEL  , PTAVEL , PZ  , PTZ, PTBOUND, PSEMISS, KREFLECT)  

!     Reformatted for F90 by JJMorcrette, ECMWF, 980714

!     Read in atmospheric profile from ECMWF radiation code, and prepare it
!     for use in RRTM.  Set other RRTM input parameters.  Values are passed
!     back through existing RRTM arrays and commons.

!- Modifications

!     2000-05-15 Deborah Salmond  Speed-up
!     JJMorcrette 20050110  McICA version

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARRRTM  , ONLY : JPBAND   ,JPXSEC   ,JPLAY   ,&
 & JPINPX  
USE YOERDI   , ONLY : RCH4     ,RN2O    ,RCFC11  ,RCFC12
USE YOESW    , ONLY : RAER

!------------------------------Arguments--------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON! Number of atmospheres (longitudes) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV! Number of atmospheric layers 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOLS

REAL(KIND=JPRB)   ,INTENT(IN)    :: PAER(KLON,6,KLEV) ! Aerosol optical thickness
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) ! Interface pressures (Pa)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) ! Layer pressures (Pa)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON) ! Surface temperature (K)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTH(KLON,KLEV+1) ! Interface temperatures (K)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) ! Layer temperature (K)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KLON) ! Non-window surface emissivity
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIW(KLON) ! Window surface emissivity
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) ! H2O specific humidity (mmr)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCO2 ! CO2 mass mixing ratio
REAL(KIND=JPRB)   ,INTENT(IN)    :: POZN(KLON,KLEV) ! O3 mass mixing ratio

REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDF(KLON,KCOLS,KLEV)    ! Cloud fraction
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAUCLDI(KLON,KLEV,KCOLS) ! Cloud optical depth

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLDFRAC(KCOLS,JPLAY)   ! Cloud fraction
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAUCLD(JPLAY,KCOLS)    ! Spectral optical thickness

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOLDRY(JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWKL(JPINPX,JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWX(JPXSEC,JPLAY) ! Amount of trace gases
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAUAERL(JPLAY,JPBAND) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAVEL(JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAVEL(JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTZ(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTBOUND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSEMISS(JPBAND) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KREFLECT 

!      real rch4                       ! CH4 mass mixing ratio
!      real rn2o                       ! N2O mass mixing ratio
!      real rcfc11                     ! CFC11 mass mixing ratio
!      real rcfc12                     ! CFC12 mass mixing ratio
!- from AER
!- from PROFILE             
!- from SURFACE             
REAL(KIND=JPRB) :: ztauaer(5)
REAL(KIND=JPRB) :: ZAMD                  ! Effective molecular weight of dry air (g/mol)
REAL(KIND=JPRB) :: ZAMW                  ! Molecular weight of water vapor (g/mol)
REAL(KIND=JPRB) :: ZAMCO2                ! Molecular weight of carbon dioxide (g/mol)
REAL(KIND=JPRB) :: ZAMO                  ! Molecular weight of ozone (g/mol)
REAL(KIND=JPRB) :: ZAMCH4                ! Molecular weight of methane (g/mol)
REAL(KIND=JPRB) :: ZAMN2O                ! Molecular weight of nitrous oxide (g/mol)
REAL(KIND=JPRB) :: ZAMC11                ! Molecular weight of CFC11 (g/mol) - CFCL3
REAL(KIND=JPRB) :: ZAMC12                ! Molecular weight of CFC12 (g/mol) - CF2CL2
REAL(KIND=JPRB) :: ZAVGDRO               ! Avogadro's number (molecules/mole)
REAL(KIND=JPRB) :: ZGRAVIT               ! Gravitational acceleration (cm/sec2)

! Atomic weights for conversion from mass to volume mixing ratios; these
!  are the same values used in ECRT to assure accurate conversion to vmr
data ZAMD   /  28.970_JPRB    /
data ZAMW   /  18.0154_JPRB   /
data ZAMCO2 /  44.011_JPRB    /
data ZAMO   /  47.9982_JPRB   /
data ZAMCH4 /  16.043_JPRB    /
data ZAMN2O /  44.013_JPRB    /
data ZAMC11 / 137.3686_JPRB   /
data ZAMC12 / 120.9140_JPRB   /
data ZAVGDRO/ 6.02214E23_JPRB /
data ZGRAVIT/ 9.80665E02_JPRB /

INTEGER(KIND=JPIM) :: IATM, IMOL, IXMAX, J1, J2, JAE, JKL, JK, JCOLS
INTEGER(KIND=JPIM) :: ITMOL, INXMOL

REAL(KIND=JPRB) :: ZAMM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ***

! *** mji
! Initialize all molecular amounts and aerosol optical depths to zero here, 
! then pass ECRT amounts into RRTM arrays below.

!      DATA ZWKL /MAXPRDW*0.0/
!      DATA ZWX  /MAXPROD*0.0/
!      DATA KREFLECT /0/

! Activate cross section molecules:
!     NXMOL     - number of cross-sections input by user
!     IXINDX(I) - index of cross-section molecule corresponding to Ith
!                 cross-section specified by user
!                 = 0 -- not allowed in RRTM
!                 = 1 -- CCL4
!                 = 2 -- CFC11
!                 = 3 -- CFC12
!                 = 4 -- CFC22
!      DATA KXMOL  /2/
!      DATA KXINDX /0,2,3,0,31*0/

!      IREFLECT=KREFLECT
!      NXMOL=KXMOL

IF (LHOOK) CALL DR_HOOK('RRTM_ECRT_140GP_MCICA',0,ZHOOK_HANDLE)
KREFLECT=0
INXMOL=2

DO J1=1,35
! IXINDX(J1)=0
  DO J2=1,KLEV
    PWKL(J1,J2)=0.0_JPRB 
  ENDDO
ENDDO
!IXINDX(2)=2
!IXINDX(3)=3

!     Set parameters needed for RRTM execution:
IATM    = 0
!      IXSECT  = 1
!      NUMANGS = 0
!      IOUT    = -1
IXMAX   = 4

!     Bands 6,7,8 are considered the 'window' and allowed to have a
!     different surface emissivity (as in ECMWF).  Eli wrote this part....
PSEMISS(1)  = PEMIS(KL)
PSEMISS(2)  = PEMIS(KL)
PSEMISS(3)  = PEMIS(KL)
PSEMISS(4)  = PEMIS(KL)
PSEMISS(5)  = PEMIS(KL)
PSEMISS(6)  = PEMIW(KL)
PSEMISS(7)  = PEMIW(KL)
PSEMISS(8)  = PEMIW(KL)
PSEMISS(9)  = PEMIS(KL)
PSEMISS(10) = PEMIS(KL)
PSEMISS(11) = PEMIS(KL)
PSEMISS(12) = PEMIS(KL)
PSEMISS(13) = PEMIS(KL)
PSEMISS(14) = PEMIS(KL)
PSEMISS(15) = PEMIS(KL)
PSEMISS(16) = PEMIS(KL)

!     Set surface temperature.  

PTBOUND = pts(KL)

!     Install ECRT arrays into RRTM arrays for pressure, temperature,
!     and molecular amounts.  Pressures are converted from Pascals
!     (ECRT) to mb (RRTM).  H2O, CO2, O3 and trace gas amounts are 
!     converted from mass mixing ratio to volume mixing ratio.  CO2
!     converted with same dry air and CO2 molecular weights used in 
!     ECRT to assure correct conversion back to the proper CO2 vmr.
!     The dry air column COLDRY (in molec/cm2) is calculated from 
!     the level pressures PZ (in mb) based on the hydrostatic equation
!     and includes a correction to account for H2O in the layer.  The
!     molecular weight of moist air (amm) is calculated for each layer.
!     Note: RRTM levels count from bottom to top, while the ECRT input
!     variables count from the top down and must be reversed here.

ITMOL = 6
PZ(0) = paph(KL,klev+1)/100._JPRB
PTZ(0) = pth(KL,klev+1)
DO JK = 1, KLEV
  PAVEL(JK) = pap(KL,KLEV-JK+1)/100._JPRB
  PTAVEL(JK) = pt(KL,KLEV-JK+1)
  PZ(JK) = paph(KL,KLEV-JK+1)/100._JPRB
  PTZ(JK) = pth(KL,KLEV-JK+1)
  PWKL(1,JK) = pq(KL,KLEV-JK+1)*ZAMD/ZAMW
  PWKL(2,JK) = pcco2*ZAMD/ZAMCO2
  PWKL(3,JK) = pozn(KL,KLEV-JK+1)*ZAMD/ZAMO
  PWKL(4,JK) = rn2o*ZAMD/ZAMN2O
  PWKL(6,JK) = rch4*ZAMD/ZAMCH4
  ZAMM = (1-PWKL(1,JK))*ZAMD + PWKL(1,JK)*ZAMW
  PCOLDRY(JK) = (PZ(JK-1)-PZ(JK))*1.E3_JPRB*ZAVGDRO/(ZGRAVIT*ZAMM*(1+PWKL(1,JK)))
ENDDO

!- Fill RRTM aerosol arrays with operational ECMWF aerosols,
!  do the mixing and distribute over the 16 spectral intervals

DO JK=1,KLEV
  JKL=KLEV-JK+1
!       DO JAE=1,5
  JAE=1
  ZTAUAER(JAE) =&
   & RAER(JAE,1)*PAER(KL,1,JKL)+RAER(JAE,2)*PAER(KL,2,JKL)&
   & +RAER(JAE,3)*PAER(KL,3,JKL)+RAER(JAE,4)*PAER(KL,4,JKL)&
   & +RAER(JAE,5)*PAER(KL,5,JKL)+RAER(JAE,6)*PAER(KL,6,JKL)  
  PTAUAERL(JK, 1)=ZTAUAER(1)
  PTAUAERL(JK, 2)=ZTAUAER(1)
  JAE=2
  ZTAUAER(JAE) =&
   & RAER(JAE,1)*PAER(KL,1,JKL)+RAER(JAE,2)*PAER(KL,2,JKL)&
   & +RAER(JAE,3)*PAER(KL,3,JKL)+RAER(JAE,4)*PAER(KL,4,JKL)&
   & +RAER(JAE,5)*PAER(KL,5,JKL)+RAER(JAE,6)*PAER(KL,6,JKL)  
  PTAUAERL(JK, 3)=ZTAUAER(2)
  PTAUAERL(JK, 4)=ZTAUAER(2)
  PTAUAERL(JK, 5)=ZTAUAER(2)
  JAE=3
  ZTAUAER(JAE) =&
   & RAER(JAE,1)*PAER(KL,1,JKL)+RAER(JAE,2)*PAER(KL,2,JKL)&
   & +RAER(JAE,3)*PAER(KL,3,JKL)+RAER(JAE,4)*PAER(KL,4,JKL)&
   & +RAER(JAE,5)*PAER(KL,5,JKL)+RAER(JAE,6)*PAER(KL,6,JKL)  
  PTAUAERL(JK, 6)=ZTAUAER(3)
  PTAUAERL(JK, 8)=ZTAUAER(3)
  PTAUAERL(JK, 9)=ZTAUAER(3)
  JAE=4
  ZTAUAER(JAE) =&
   & RAER(JAE,1)*PAER(KL,1,JKL)+RAER(JAE,2)*PAER(KL,2,JKL)&
   & +RAER(JAE,3)*PAER(KL,3,JKL)+RAER(JAE,4)*PAER(KL,4,JKL)&
   & +RAER(JAE,5)*PAER(KL,5,JKL)+RAER(JAE,6)*PAER(KL,6,JKL)  
  PTAUAERL(JK, 7)=ZTAUAER(4)
  JAE=5
  ZTAUAER(JAE) =&
   & RAER(JAE,1)*PAER(KL,1,JKL)+RAER(JAE,2)*PAER(KL,2,JKL)&
   & +RAER(JAE,3)*PAER(KL,3,JKL)+RAER(JAE,4)*PAER(KL,4,JKL)&
   & +RAER(JAE,5)*PAER(KL,5,JKL)+RAER(JAE,6)*PAER(KL,6,JKL)  
!       END DO
  PTAUAERL(JK,10)=ZTAUAER(5)
  PTAUAERL(JK,11)=ZTAUAER(5)
  PTAUAERL(JK,12)=ZTAUAER(5)
  PTAUAERL(JK,13)=ZTAUAER(5)
  PTAUAERL(JK,14)=ZTAUAER(5)
  PTAUAERL(JK,15)=ZTAUAER(5)
  PTAUAERL(JK,16)=ZTAUAER(5)
ENDDO

DO J2=1,KLEV
  DO J1=1,JPXSEC
    PWX(J1,J2)=0.0_JPRB
  ENDDO
ENDDO

DO JK = 1, KLEV
!- Set cross section molecule amounts from ECRT; convert to vmr
  PWX(2,JK) = rcfc11*ZAMD/ZAMC11
  PWX(3,JK) = rcfc12*ZAMD/ZAMC12
  PWX(2,JK) = PCOLDRY(JK) * PWX(2,JK) * 1.E-20_JPRB
  PWX(3,JK) = PCOLDRY(JK) * PWX(3,JK) * 1.E-20_JPRB

!- Here, all molecules in WKL and WX are in volume mixing ratio; convert to
!  molec/cm2 based on COLDRY for use in RRTM

  DO IMOL = 1, ITMOL
    PWKL(IMOL,JK) = PCOLDRY(JK) * PWKL(IMOL,JK)
  ENDDO    
ENDDO

!- McICA: No overlap; simple copy of optical thickness; layer cloud cover is 0. or 1.
!
DO JK=1,KLEV
  DO JCOLS=1,KCOLS
    PCLDFRAC(JCOLS,JK)=PCLDF(KL,JCOLS,JK)
    PTAUCLD(JK,JCOLS) =PTAUCLDI(KL,JK,JCOLS)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RRTM_ECRT_140GP_MCICA',1,ZHOOK_HANDLE)
END SUBROUTINE RRTM_ECRT_140GP_MCICA
