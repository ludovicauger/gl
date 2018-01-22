SUBROUTINE SU_AERP(YDEAERATM,YDML_PHY_AER,YDCOMPO)

!**** *SU_AERP*   - INITIALIZE MODULES YOEAERSRC, YOEAERSNK

!     PURPOSE.
!     --------
!           INITIALIZE YOEAERSRC AND YOEAERSNK, THE MODULES THAT CONTAINS 
!           COEFFICIENTS NEEDED TO RUN THE PROGNOSTIC AEROSOLS

!**   INTERFACE.
!     ----------
!        *CALL* *SU_AERP

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        YOEAERSRC, YOEAERSNK, YOEAERATM

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE *ECMWF*
!        from O.BOUCHER (LOA, 1998-03) 

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2004-05-10
!        JJMorcrette 20070222 9bins for SS and DU for testing
!        SRémy       20160308 Update of conversion rates for SO2 to SO4
!        SRémy       20160621 dry matter SS, update of RHO, RMMD
!        SRémy       20160916 Add nitrates
!        SRémy       20170420 Wet deposition fraction for SS increased (0.2 -> 0.9)
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_AEROSOL_MOD , ONLY : MODEL_PHYSICS_AEROSOL_TYPE
USE PARKIND1  ,ONLY : JPRB , JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK



USE YOEAERATM , ONLY : TEAERATM
USE YOMCOMPO  , ONLY : TCOMPO
USE YOMLUN    , ONLY : NULOUT

IMPLICIT NONE


!*       0.5   LOCAL VARIABLES
!              ---------------

TYPE(TEAERATM),INTENT(INOUT):: YDEAERATM
TYPE(MODEL_PHYSICS_AEROSOL_TYPE),INTENT(INOUT):: YDML_PHY_AER
TYPE(TCOMPO),INTENT(INOUT):: YDCOMPO
INTEGER(KIND=JPIM) :: IDU, ISS
INTEGER(KIND=JPIM) :: JL, JOFFSET_NIT

!-- sea-salt (3 or 9 bins)
REAL(KIND=JPRB) :: ZSSFLX3(3),ZFRSS3(3),ZVDEPOCS3(3),ZVDEPSIS3(3),ZVDEPLDS3(3),ZVDEPLIS3(3)
REAL(KIND=JPRB) :: ZSSFLX9(9),ZFRSS9(9),ZVDEPOCS9(9),ZVDEPSIS9(9),ZVDEPLDS9(9),ZVDEPLIS9(9)
REAL(KIND=JPRB) :: ZVSEDOCS3(3),ZVSEDSIS3(3),ZVSEDLDS3(3),ZVSEDLIS3(3)
REAL(KIND=JPRB) :: ZVSEDOCS9(9),ZVSEDSIS9(9),ZVSEDLDS9(9),ZVSEDLIS9(9)
REAL(KIND=JPRB) :: ZMMD_SS3(3)
REAL(KIND=JPRB) :: ZMMD_SS9(9)

!-- desert dust (3 or 9 bins)
REAL(KIND=JPRB) :: ZMMD_DD3(3),ZRHO_DD3(3),ZFRDD3(3),ZVDEPOCD3(3),ZVDEPSID3(3),ZVDEPLDD3(3),ZVDEPLID3(3)
REAL(KIND=JPRB) :: ZMMD_DD9(9),ZRHO_DD9(9),ZFRDD9(9),ZVDEPOCD9(9),ZVDEPSID9(9),ZVDEPLDD9(9),ZVDEPLID9(9)
REAL(KIND=JPRB) :: ZVSEDOCD3(3),ZVSEDSID3(3),ZVSEDLDD3(3),ZVSEDLID3(3)
REAL(KIND=JPRB) :: ZVSEDOCD9(9),ZVSEDSID9(9),ZVSEDLDD9(9),ZVSEDLID9(9)

LOGICAL :: LLSS, LLDU, LLOM, LLBC, LLSU, LLVOL, LLNI, LLAM

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU_AERP',0,ZHOOK_HANDLE)
ASSOCIATE(RGRATE=>YDEAERATM%RGRATE, RMASSE=>YDEAERATM%RMASSE, &
 & LAERNITRATE=>YDCOMPO%LAERNITRATE, &
 & LSEASALT_RH80=>YDEAERATM%LSEASALT_RH80, &
 & RALPHAR=>YDML_PHY_AER%YREAERSNK%RALPHAR, RALPHAS=>YDML_PHY_AER%YREAERSNK%RALPHAS, &
 & RFRAER=>YDML_PHY_AER%YREAERSNK%RFRAER, RFRBC=>YDML_PHY_AER%YREAERSNK%RFRBC, RFRDD=>YDML_PHY_AER%YREAERSNK%RFRDD, &
 & RFRIF=>YDML_PHY_AER%YREAERSNK%RFRIF, RFROM=>YDML_PHY_AER%YREAERSNK%RFROM, RFRSO4=>YDML_PHY_AER%YREAERSNK%RFRSO4, &
 & RFRNI=>YDML_PHY_AER%YREAERSNK%RFRNI,RFRAM=>YDML_PHY_AER%YREAERSNK%RFRAM, &
 & RFRSS=>YDML_PHY_AER%YREAERSNK%RFRSS, RFRVSO4=>YDML_PHY_AER%YREAERSNK%RFRVSO4, &
 & RHO_ICE=>YDML_PHY_AER%YREAERSNK%RHO_ICE, RHO_WAT=>YDML_PHY_AER%YREAERSNK%RHO_WAT, &
 & RMMD_DD=>YDML_PHY_AER%YREAERSNK%RMMD_DD, RRHO_DD=>YDML_PHY_AER%YREAERSNK%RRHO_DD, &
 & RMMD_NI=>YDML_PHY_AER%YREAERSNK%RMMD_NI, RRHO_NI=>YDML_PHY_AER%YREAERSNK%RRHO_NI, &
 & RMMD_SS=>YDML_PHY_AER%YREAERSNK%RMMD_SS, RRHO_SS=>YDML_PHY_AER%YREAERSNK%RRHO_SS, &
 & RRHTAB=>YDML_PHY_AER%YREAERSNK%RRHTAB, RSSGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RSSGROWTH_RHTAB, &
 & RSSDENS_RHTAB=>YDML_PHY_AER%YREAERSNK%RSSDENS_RHTAB, &
 & RSO2CV1=>YDML_PHY_AER%YREAERSNK%RSO2CV1, &
 & RSO2CV2=>YDML_PHY_AER%YREAERSNK%RSO2CV2, RSUCV1=>YDML_PHY_AER%YREAERSNK%RSUCV1, &
 & RSUCV2=>YDML_PHY_AER%YREAERSNK%RSUCV2, RVDEPBC=>YDML_PHY_AER%YREAERSNK%RVDEPBC, &
 & RVDEPDU=>YDML_PHY_AER%YREAERSNK%RVDEPDU, RVDEPOM=>YDML_PHY_AER%YREAERSNK%RVDEPOM, &
 & RVDEPNI=>YDML_PHY_AER%YREAERSNK%RVDEPNI, RVDEPAM=>YDML_PHY_AER%YREAERSNK%RVDEPAM, &
 & RVDEPSS=>YDML_PHY_AER%YREAERSNK%RVDEPSS, RVDEPSU=>YDML_PHY_AER%YREAERSNK%RVDEPSU, &
 & RVDPLIC=>YDML_PHY_AER%YREAERSNK%RVDPLIC, RVDPLND=>YDML_PHY_AER%YREAERSNK%RVDPLND, &
 & RVDPOCE=>YDML_PHY_AER%YREAERSNK%RVDPOCE, RVDPSIC=>YDML_PHY_AER%YREAERSNK%RVDPSIC, &
 & RVSEDBC=>YDML_PHY_AER%YREAERSNK%RVSEDBC, RVSEDDU=>YDML_PHY_AER%YREAERSNK%RVSEDDU, &
 & RVSEDNI=>YDML_PHY_AER%YREAERSNK%RVSEDNI, RVSEDAM=>YDML_PHY_AER%YREAERSNK%RVSEDAM, &
 & RVSEDLIC=>YDML_PHY_AER%YREAERSNK%RVSEDLIC, RVSEDLND=>YDML_PHY_AER%YREAERSNK%RVSEDLND, &
 & RVSEDOCE=>YDML_PHY_AER%YREAERSNK%RVSEDOCE, RVSEDOM=>YDML_PHY_AER%YREAERSNK%RVSEDOM, &
 & RVSEDSIC=>YDML_PHY_AER%YREAERSNK%RVSEDSIC, RVSEDSS=>YDML_PHY_AER%YREAERSNK%RVSEDSS, &
 & RVSEDSU=>YDML_PHY_AER%YREAERSNK%RVSEDSU, RVSO2CV1=>YDML_PHY_AER%YREAERSNK%RVSO2CV1, &
 & RVSO2CV2=>YDML_PHY_AER%YREAERSNK%RVSO2CV2, RWDEPBC=>YDML_PHY_AER%YREAERSNK%RWDEPBC, &
 & RWDEPDU=>YDML_PHY_AER%YREAERSNK%RWDEPDU, RWDEPOM=>YDML_PHY_AER%YREAERSNK%RWDEPOM, &
 & RWDEPNI=>YDML_PHY_AER%YREAERSNK%RWDEPNI, RWDEPAM=>YDML_PHY_AER%YREAERSNK%RWDEPAM, &
 & RWDEPSS=>YDML_PHY_AER%YREAERSNK%RWDEPSS, RWDEPSU=>YDML_PHY_AER%YREAERSNK%RWDEPSU, R_R=>YDML_PHY_AER%YREAERSNK%R_R, &
 & R_S=>YDML_PHY_AER%YREAERSNK%R_S, &
 & NMAXTAER=>YDML_PHY_AER%YREAERSRC%NMAXTAER, NTYPAER=>YDML_PHY_AER%YREAERSRC%NTYPAER, &
 & RSSFLX=>YDML_PHY_AER%YREAERSRC%RSSFLX, &
 & RVDEPVOL=>YDML_PHY_AER%YREAERVOL%RVDEPVOL, RVSEDVOL=>YDML_PHY_AER%YREAERVOL%RVSEDVOL, &
 & RWDEPVOL=>YDML_PHY_AER%YREAERVOL%RWDEPVOL)

!-- For the ECMWF model, the following tables when dimensioned to 12 
!   can refer to 12 values of RH
!      (RHTAB, RHHO_SS)
!   or to 12 types/bins of aerosols with the following mapping: NTYPAER
!     1       1- 3  sea-salt  0.03 - 0.5 -  5  - 20 microns
!     2       4- 6  dust      0.03 - 0.5 - 0.9 - 20 microns
!     3       7- 8  POM    hydrophilic, hydrophobic
!     4       9-10  BC     hydrophilic, hydrophobic
!     5      11-12  SO4/SO2 including sulfate prognostic stratospheric aerosols
!     (SO4 is 11)
!     6      13-14  Nitrate fine and coarse
!     7      15     Ammonium
!     8      16     fly ash
!     9      17-18   volcanic SO2/SO4
!      (RVDPOCE, RVDSIC, RVDPLND, RVDPLIC)
!      (RVSEDOCE)

!-- parameters are:
! RFRxx       efficiency for in-cloud scavenging
! RALPHAR, S  efficiency for below-cloud scavenging
! RVDPyy      speed relevant to dry deposition
! RVSEDzz     speed relevant to sedimentation



!*      0.    INITIALISATION
!             --------------

RSSFLX(:)  = 0._JPRB
RFRSS(:)   = 0._JPRB

RMMD_DD(:) = 0._JPRB
RRHO_DD(:) = 0._JPRB
RMMD_SS(:) = 0._JPRB
RRHO_SS(:) = 0._JPRB
RMMD_NI(:) = 0._JPRB
RRHO_NI(:) = 0._JPRB
RFRDD(:)   = 0._JPRB

RVDPOCE(:) = 0._JPRB
RVDPSIC(:) = 0._JPRB
RVDPLND(:) = 0._JPRB
RVDPLIC(:) = 0._JPRB

RVSEDOCE(:)= 0._JPRB

LLSS=.FALSE.
LLDU=.FALSE.
LLNI=.FALSE.
LLAM=.FALSE.
LLOM=.FALSE.
LLBC=.FALSE.
LLSU=.FALSE.
LLVOL=.FALSE.

JOFFSET_NIT=0

!*      1.    PARAMETERS RELATED TO AEROSOL TYPES
!             -----------------------------------

! maximum possible number of aerosol types
NMAXTAER=9


!*      2.    PARAMETERS RELATED TO SOURCES/SINKS
!             -----------------------------------

!- Rules of thummb for potential adjustment:
! *  FRxx efficiency parameter for in-cloud scavenging 
!         the greater, the more efficient (via an negative exponential)
! *  ALPHAR, ALPHAS efficiency for below-cloud scavenging
!         the greater, the more efficient (directly proportional)
! *  VSED sedimentation coefficient
!         the greater, the larger the sedimentation flux
! *  VDEP dry deposition 
!         the greater, the larger the loss in the lowermost layer

R_R = 0.001_JPRB
R_S = 0.001_JPRB

RFRAER = 0.5_JPRB

!*      2.1   SEA SALT
!             -------- 
!-- parameters related to SEA SALT: 12 relates to 12 values of relative humidity

RRHTAB = (/ 0._JPRB, 10._JPRB, 20._JPRB, 30._JPRB, 40._JPRB, 50._JPRB&
       & , 60._JPRB, 70._JPRB, 80._JPRB, 85._JPRB, 90._JPRB, 95._JPRB /)

! SS hygroscopic growth (Tang et al 1997)

RSSGROWTH_RHTAB = (/ 1._JPRB, 1._JPRB, 1._JPRB, 1._JPRB, 1.442_JPRB, 1.555_JPRB,&
                   & 1.666_JPRB, 1.799_JPRB, 1.988_JPRB, 2.131_JPRB, 2.361_JPRB, 2.876_JPRB/)
RSSDENS_RHTAB = (/2160._JPRB ,2160._JPRB ,2160._JPRB,  2160._JPRB,  1451.6_JPRB, 1367.9_JPRB,&
          &       1302.9_JPRB,1243.2_JPRB,1182.7_JPRB, 1149.5_JPRB,1111.6_JPRB, 1063.1_JPRB/)

RHO_WAT = 1000._JPRB
RHO_ICE = 500._JPRB


!-- PARAMETERS DEPENDENT ON NUMBER OF BINS
!   -------------------------------------- 

!N.B. Fluxes of sea salt for each size bin are given in mg m-2 s-1 at wind 
!     speed of 1 m s-1 at 10m height (at 80% RH) in OB's seasalt.F
!     RSSFLX also in mg m-2 s-1       
ZSSFLX3  = (/ 4.85963536E-09_JPRB, 4.15358556E-07_JPRB, 5.04905813E-07_JPRB /)

ZMMD_SS3 = (/ 0.30_JPRB, 3.00_JPRB, 10.00_JPRB /)

!-- related to wet deposition: 
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
!ZFRSS3   = (/  0.5_JPRB,  0.5_JPRB,   0.5_JPRB /)
!  parameter f
!ZFRSS3   = (/  0.7_JPRB,  0.7_JPRB,   0.7_JPRB /)
!ZFRSS3   = (/  0.2_JPRB,  0.2_JPRB,   0.2_JPRB /)
ZFRSS3   = (/  0.9_JPRB,  0.2_JPRB,   0.2_JPRB /)
!-- for tests with "no" wet deposition
!!ZFRSS3   = (/  0.1E-09_JPRB,  0.1E-09_JPRB,   0.1E-09_JPRB /)

!--  related to sedimentation: 
!   computed off-line by gems_ss.f (in vsed_ss.txt, 9th colum is 80%)
!-- original LMD
! -- SR 06/2016, use 80% values, more realistic than 0% values

ZVSEDOCS3 = (/  0.240E-04_JPRB,  0.195E-02_JPRB,  0.180E-01_JPRB /)
ZVSEDSIS3 = (/  0.240E-04_JPRB,  0.195E-02_JPRB,  0.180E-01_JPRB /)
ZVSEDLDS3 = (/  0.240E-04_JPRB,  0.195E-02_JPRB,  0.180E-01_JPRB /)
ZVSEDLIS3 = (/  0.240E-04_JPRB,  0.195E-02_JPRB,  0.180E-01_JPRB /)
!-- for tests with "no" sedimentation of sea salt aerosol
!ZVSEDOCS3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)
!ZVSEDSIS3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)
!ZVSEDLDS3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)
!ZVSEDLIS3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)

!-- related to dry deposition
! adapted from LMDZ   (m s-1)
!ZVDEPOCS3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
!ZVDEPSIS3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
!ZVDEPLDS3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
!ZVDEPLIS3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
! - dry deposition velocity (ms-1) (Reddy et al., 2005, Table 1)
!  v_d 1.10 cm s-1 for Re_SS <= 1 um
!  v_d 1.20 (oceans) - 1.50 (other) for Re_SS > 1 um
ZVDEPOCS3  = (/ 1.100E-02_JPRB , 1.150E-02_JPRB ,  1.200E-02_JPRB /)
ZVDEPSIS3  = (/ 1.100E-02_JPRB , 1.200E-02_JPRB ,  1.500E-02_JPRB /)
ZVDEPLDS3  = (/ 1.100E-02_JPRB , 1.200E-02_JPRB ,  1.500E-02_JPRB /)
ZVDEPLIS3  = (/ 1.100E-02_JPRB , 1.200E-02_JPRB ,  1.500E-02_JPRB /)
!-- for tests with "no" deposition of sea salt aerosol
!ZVDEPOCS3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)
!ZVDEPSIS3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)
!ZVDEPLDS3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)
!ZVDEPLIS3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)

!N.B. Fluxes of sea salt for each size bin are given in mg m-2 s-1 at wind 
!     speed of 1 m s-1 at 10m height (at 80% RH) in OB's seasalt.F
!     RSSFLX also in mg m-2 s-1       
ZSSFLX9 = (/ 1.36417419E-10_JPRB, 3.46521922E-10_JPRB, 7.53073937E-10_JPRB, 3.62362051E-09_JPRB,&
  &          1.62356013E-08_JPRB, 8.62133902E-08_JPRB, 3.12909776E-07_JPRB, 2.46328341E-07_JPRB,&
  &          2.58577359E-07_JPRB /)

!-- empirically adjusted
ZMMD_SS9 = (/  0.042_JPRB, 0.081_JPRB, 0.170_JPRB, 0.353_JPRB, 0.792_JPRB,&
  &            1.711_JPRB, 3.543_JPRB, 7.951_JPRB,17.122_JPRB /)

ZFRSS9   = (/   0.5_JPRB ,  0.5_JPRB ,  0.5_JPRB ,  0.5_JPRB ,  0.5_JPRB ,&
  &             0.5_JPRB ,  0.5_JPRB ,  0.5_JPRB ,  0.5_JPRB  /)

!-  computed off-line by gems_ss_9bins.f (in vsed_ss.txt, 9th colum is 80%)

ZVSEDOCS9 = (/ 8.46E-07_JPRB,2.17E-06_JPRB,6.17E-06_JPRB,2.57E-05_JPRB,9.34E-05_JPRB,&
  &            4.08E-04_JPRB,2.19E-03_JPRB,8.41E-03_JPRB,3.00E-02_JPRB /)
ZVSEDSIS9 = (/ 8.46E-07_JPRB,2.17E-06_JPRB,6.17E-06_JPRB,2.57E-05_JPRB,9.34E-05_JPRB,&
  &            4.08E-04_JPRB,2.19E-03_JPRB,8.41E-03_JPRB,3.00E-02_JPRB /)
ZVSEDLDS9 = (/ 8.46E-07_JPRB,2.17E-06_JPRB,6.17E-06_JPRB,2.57E-05_JPRB,9.34E-05_JPRB,&
  &            4.08E-04_JPRB,2.19E-03_JPRB,8.41E-03_JPRB,3.00E-02_JPRB /)
ZVSEDLIS9 = (/ 8.46E-07_JPRB,2.17E-06_JPRB,6.17E-06_JPRB,2.57E-05_JPRB,9.34E-05_JPRB,&
  &            4.08E-04_JPRB,2.19E-03_JPRB,8.41E-03_JPRB,3.00E-02_JPRB /)


! adapted from LMDZ   (m s-1)

ZVDEPOCS9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)
ZVDEPSIS9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)
ZVDEPLDS9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)
ZVDEPLIS9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)

ISS=NTYPAER(1)

IF (ISS == 9) THEN
  RMMD_SS(1:9) = ZMMD_SS9(1:9)
  RSSFLX(1:9)  = ZSSFLX9(1:9)
  RFRSS(1:9)   = ZFRSS9(1:9)

  RVDPOCE(1:9) = ZVDEPOCS9(1:9)
  RVDPSIC(1:9) = ZVDEPSIS9(1:9)
  RVDPLND(1:9) = ZVDEPLDS9(1:9)
  RVDPLIC(1:9) = ZVDEPLIS9(1:9)

  RVSEDOCE(1:9)= ZVSEDOCS9(1:9)
  RVSEDSIC(1:9)= ZVSEDSIS9(1:9)
  RVSEDLND(1:9)= ZVSEDLDS9(1:9)
  RVSEDLIC(1:9)= ZVSEDLIS9(1:9)
ELSE
  RMMD_SS(1:3) = ZMMD_SS3(1:3)
  RSSFLX(1:3)  = ZSSFLX3(1:3)
  RFRSS(1:3)   = ZFRSS3(1:3)

  RVDPOCE(1:3) = ZVDEPOCS3(1:3)
  RVDPSIC(1:3) = ZVDEPSIS3(1:3)
  RVDPLND(1:3) = ZVDEPLDS3(1:3)
  RVDPLIC(1:3) = ZVDEPLIS3(1:3)

  RVSEDOCE(1:3)= ZVSEDOCS3(1:3)
  RVSEDSIC(1:3)= ZVSEDSIS3(1:3)
  RVSEDLND(1:3)= ZVSEDLDS3(1:3)
  RVSEDLIC(1:3)= ZVSEDLIS3(1:3)
ENDIF

IF (LSEASALT_RH80) THEN
  RRHO_SS(1:ISS) = RSSDENS_RHTAB(9)
ELSE
  RRHO_SS(1:ISS) = RSSDENS_RHTAB(1)
  RMMD_SS(1:ISS) = RMMD_SS(1:ISS) / RSSGROWTH_RHTAB(9)
ENDIF






!*      2.2   DESERT DUST
!             ----------- 

!-- ECMWF 3 bins of desert dust

!- parameters related to DESERT DUST  (ECMWF 3 bins)
!  bins are 0.03 - 0.55 -  0.9  - 20 microns

ZMMD_DD3(1:3) = (/ 0.54997_JPRB, 0.82554_JPRB, 19.9988_JPRB /)
ZRHO_DD3(1:3) = (/ 2600._JPRB, 2600._JPRB, 2600._JPRB /)

!-- related to wet deposition
!-- based on LMD-Z
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
!ZFRDD3(1:3)   = (/   0.5_JPRB,   0.5_JPRB,   0.5_JPRB /)
!  parameter f
ZFRDD3(1:3)   = (/   0.7_JPRB,   0.7_JPRB,   0.7_JPRB /)
!-- for tests with "no" wet deposition
!!ZFRDD3(1:3)   = (/   0.1E-09_JPRB,   0.1E-09_JPRB,   0.1E-09_JPRB /)

!-- related to sedimentation
!-- based on LMD-Z; original GEMS
!-  computed off-line by gems_dust.f  (in vsed_ss.txt, 9th colum is 80%)
ZVSEDOCD3 = (/ 0.6904E-04_JPRB, 0.1982E-03_JPRB, 0.1962E-02_JPRB /)
ZVSEDSID3 = (/ 0.6904E-04_JPRB, 0.1982E-03_JPRB, 0.1962E-02_JPRB /)
ZVSEDLDD3 = (/ 0.6904E-04_JPRB, 0.1982E-03_JPRB, 0.1962E-02_JPRB /)
ZVSEDLID3 = (/ 0.6904E-04_JPRB, 0.1982E-03_JPRB, 0.1962E-02_JPRB /)
!-- for tests with "no" sedimentation of dust aerosols
!ZVSEDOCD3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)
!ZVSEDSID3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)
!ZVSEDLDD3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)
!ZVSEDLID3 = (/  0.100E-09_JPRB,  0.100E-09_JPRB,  0.100E-09_JPRB /)

!-- related to dry deposition
!-- based on LMD-Z; original GEMS
!-- same values as sea-salt as in full and simplified LMD models
!ZVDEPOCD3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
!ZVDEPSID3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
!ZVDEPLDD3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
!ZVDEPLID3  = (/ 0.100E-02_JPRB , 0.110E-01_JPRB ,  0.145E-01_JPRB /)
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
!  v_d 0.02 cm s-1 for Re_DU <= 1 um
!  v_d 1.20 cm s-1 for Re_DU > 1 um
ZVDEPOCD3  = (/ 0.020E-02_JPRB , 0.100E-02_JPRB ,  1.200E-02_JPRB /)
ZVDEPSID3  = (/ 0.020E-02_JPRB , 0.100E-02_JPRB ,  1.200E-02_JPRB /)
ZVDEPLDD3  = (/ 0.020E-02_JPRB , 0.100E-02_JPRB ,  1.200E-02_JPRB /)
ZVDEPLID3  = (/ 0.020E-02_JPRB , 0.100E-02_JPRB ,  1.200E-02_JPRB /)
!-- for tests with "no" dry deposition of dust aerosols
!ZVDEPOCD3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)
!ZVDEPSID3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)
!ZVDEPLDD3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)
!ZVDEPLID3  = (/ 0.100E-09_JPRB , 0.100E-09_JPRB ,  0.100E-09_JPRB /)

!-- ECMWF 9 bins of desert dust
!  bins are 0.03 - 0.05 - 0.10 - 0.20 - 0.50 - 1.00 - 2.00 - 5.00 - 10.00 - 20.00 microns

ZMMD_DD9 = (/  0.042_JPRB, 0.081_JPRB, 0.170_JPRB, 0.353_JPRB, 0.792_JPRB,&
  &            1.711_JPRB, 3.543_JPRB, 7.951_JPRB,17.122_JPRB /)
ZRHO_DD9 = (/  2600._JPRB, 2600._JPRB, 2600._JPRB, 2600._JPRB, 2600._JPRB,&
  &            2600._JPRB, 2600._JPRB, 2600._JPRB, 2600._JPRB /)
ZFRDD9   = (/    0.5_JPRB,   0.5_JPRB,   0.5_JPRB,   0.5_JPRB,   0.5_JPRB,&
  &              0.5_JPRB,   0.5_JPRB,   0.5_JPRB,   0.5_JPRB /)

!-  computed off-line by gems_dust_9bins.f  (sedimentation velocity m s-1)

ZVSEDOCD9 = (/ 1.859E-06_JPRB, 4.848E-06_JPRB, 1.393E-05_JPRB, 6.145E-05_JPRB, 2.144E-04_JPRB,&
  &            7.393E-04_JPRB, 3.013E-03_JPRB, 1.379E-02_JPRB, 5.055E-02_JPRB /)
ZVSEDSID9 = (/ 1.859E-06_JPRB, 4.848E-06_JPRB, 1.393E-05_JPRB, 6.145E-05_JPRB, 2.144E-04_JPRB,&
  &            7.393E-04_JPRB, 3.013E-03_JPRB, 1.379E-02_JPRB, 5.055E-02_JPRB /)
ZVSEDLDD9 = (/ 1.859E-06_JPRB, 4.848E-06_JPRB, 1.393E-05_JPRB, 6.145E-05_JPRB, 2.144E-04_JPRB,&
  &            7.393E-04_JPRB, 3.013E-03_JPRB, 1.379E-02_JPRB, 5.055E-02_JPRB /)
ZVSEDLID9 = (/ 1.859E-06_JPRB, 4.848E-06_JPRB, 1.393E-05_JPRB, 6.145E-05_JPRB, 2.144E-04_JPRB,&
  &            7.393E-04_JPRB, 3.013E-03_JPRB, 1.379E-02_JPRB, 5.055E-02_JPRB /)

! adapted from LMDZ   (m s-1)

ZVDEPOCD9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)
ZVDEPSID9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)
ZVDEPLDD9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)
ZVDEPLID9 = (/ 0.10E-02_JPRB, 0.10E-02_JPRB, 0.10E-02_JPRB, 0.20E-02_JPRB, 0.40E-02_JPRB,&
 &             0.70E-02_JPRB, 1.00E-02_JPRB, 1.21E-02_JPRB, 1.65E-02_JPRB /)



IDU=NTYPAER(2)

IF (IDU == 9) THEN
  RMMD_DD(1:9) = ZMMD_DD9(1:9)
  RRHO_DD(1:9) = ZRHO_DD9(1:9)
  RFRDD(1:9)   = ZFRDD9(1:9)

  RVDPOCE(1:9) = ZVDEPOCD9(1:9)
  RVDPSIC(1:9) = ZVDEPSID9(1:9)
  RVDPLND(1:9) = ZVDEPLDD9(1:9)
  RVDPLIC(1:9) = ZVDEPLID9(1:9)

  RVSEDOCE(1:9)= ZVSEDOCD9(1:9)
  RVSEDSIC(1:9)= ZVSEDSID9(1:9)
  RVSEDLND(1:9)= ZVSEDLDD9(1:9)
  RVSEDLIC(1:9)= ZVSEDLID9(1:9)
ELSE
  RMMD_DD(1:3) = ZMMD_DD3(1:3)
  RRHO_DD(1:3) = ZRHO_DD3(1:3)
  RFRDD(1:3)   = ZFRDD3(1:3)

  RVDPOCE(4:6) = ZVDEPOCD3(1:3)
  RVDPSIC(4:6) = ZVDEPSID3(1:3)
  RVDPLND(4:6) = ZVDEPLDD3(1:3)
  RVDPLIC(4:6) = ZVDEPLID3(1:3)

  RVSEDOCE(4:6)= ZVSEDOCD3(1:3)
  RVSEDSIC(4:6)= ZVSEDSID3(1:3)
  RVSEDLND(4:6)= ZVSEDLDD3(1:3)
  RVSEDLIC(4:6)= ZVSEDLID3(1:3)
ENDIF


IF (NTYPAER(1) /= 9 .AND. NTYPAER(2) /= 9) THEN

!*      2.3   OTHER AEROSOLS (to be improved later!)
!             --------------
!- parameters related to other aerosol types

!- particulate organic matter POM (-philic, -phobic)
!-- efficiency for scavenging: revised from original LMD-Z full model
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
!  RFROM = (/  0.7_JPRB,  0.05_JPRB /)
!  parameter f
  RFROM = (/  0.7_JPRB,  0.00_JPRB /)
!-- for tests with "no" wet deposition
!  RFROM = (/  0.1E-09_JPRB,  0.1E-09_JPRB /)

!-- related to dry deposition
!-- based on LMD-Z; original GEMS
! not Reddy et al., 2005, Table 1
!  RVDPOCE(7:8) = (/   0.28E-02_JPRB,   0.28E-02_JPRB /)
!  RVDPSIC(7:8) = (/   0.17E-02_JPRB,   0.17E-02_JPRB /)
!  RVDPLND(7:8) = (/   0.14E-02_JPRB,   0.14E-02_JPRB /)
!  RVDPLIC(7:8) = (/   0.17E-02_JPRB,   0.17E-02_JPRB /)
! Reddy et al., 2005, Table 1
  RVDPOCE(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVDPSIC(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVDPLND(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVDPLIC(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
!-- for tests with "no" sedimentation
!  RVDPOCE(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVDPSIC(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVDPLND(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVDPLIC(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)

!-- related to sedimentation
! (m s-1)     NB: no explicit sedimentation originally accounted for in LMD-Z
!-- values as in 36R1
  RVSEDOCE(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDSIC(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLND(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLIC(7:8) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)

!-- a la M7
!  RVSEDOCE(7:8) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!  RVSEDSIC(7:8) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!  RVSEDLND(7:8) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!  RVSEDLIC(7:8) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!-- for tests with "no" sedimentation
!  RVSEDOCE(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVSEDSIC(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVSEDLND(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVSEDLIC(7:8) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)


!- black carbon BC (-philic, -phobic)
!-- efficiency for scavenging: revised from original LMD-Z full model
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
!  RFRBC = (/  0.7_JPRB,  0.05_JPRB /)
!  parameter f
  RFRBC = (/  0.7_JPRB,  0.00_JPRB /)
!-- for tests with "no" wet deposition
!  RFRBC = (/  0.1E-09_JPRB,  0.1E-09_JPRB /)

!-- related to dry deposition
!-- based on LMD-Z; original GEMS
! not Reddy et al., 2005, Table 1
!  RVDPOCE(9:10) = (/   0.28E-02_JPRB,   0.28E-02_JPRB /)
!  RVDPSIC(9:10) = (/   0.17E-02_JPRB,   0.17E-02_JPRB /)
!  RVDPLND(9:10) = (/   0.14E-02_JPRB,   0.14E-02_JPRB /)
!  RVDPLIC(9:10) = (/   0.17E-02_JPRB,   0.17E-02_JPRB /)
! Reddy et al., 2005, Table 1
  RVDPOCE(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVDPSIC(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVDPLND(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVDPLIC(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
!-- for tests with "no" dry deposition
!  RVDPOCE(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVDPSIC(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVDPLND(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVDPLIC(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)

!-- related to sedimentation
! (m s-1)     NB: no explicit sedimentation originally accounted for in LMD-Z
!-- values as in 36R1
  RVSEDOCE(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDSIC(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLND(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLIC(9:10) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)

!-- a la M7
!  RVSEDOCE(9:10) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!  RVSEDSIC(9:10) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!  RVSEDLND(9:10) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!  RVSEDLIC(9:10) = (/   0.30E-03_JPRB,   0.10E-03_JPRB /)
!-- for tests with "no" sedimentation
!  RVSEDOCE(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVSEDSIC(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVSEDLND(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)
!  RVSEDLIC(9:10) = (/   0.10E-09_JPRB,   0.10E-09_JPRB /)


!- sulfate (SO4 / SO2)
!-- efficiency for scavenging: revised from original LMD-Z full model
! for SO4 directly from LMD-Z, for SO2 averaged of the explicit LMD-Z
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
! RFRSO4 = (/ 0.8_JPRB, 0.2_JPRB /)
!  parameter f
  RFRSO4 = (/ 0.7_JPRB, 0.2_JPRB /)
!-- for tests with "no" wet deposition
!  RFRSO4 = (/ 0.1E-09_JPRB, 0.1E-09_JPRB /)

!- for info: M.Schulz (private comm.)  global numbers from HTAP model simulations
!  dry dep.SO2 > wet dep.SO2 (ratio 4:1)
!  dry dep.SO4 < wet.dep.SO4 (ratio 1:6)

!-- dry deposition
!-- original based om LMD-Z
!  RVDPOCE(11:12) = (/ 0.05E-02_JPRB, 0.70E-02_JPRB /)
!  RVDPSIC(11:12) = (/ 0.25E-02_JPRB, 0.20E-02_JPRB /)
!  RVDPLND(11:12) = (/ 0.25E-02_JPRB, 0.30E-02_JPRB /)
!  RVDPLIC(11:12) = (/ 0.25E-02_JPRB, 0.20E-02_JPRB /)

!-- for SO2, based on are-wide average from TM5 
! consistent with average (in terms of dry deposition speed) of Table 8.6.3. from Smith et al., 2003
! EMEP Report 2003 (www.emep.int/UniDoc/node11.html)! ocean taken as wet, low NH3
! land taken as 0.5*(wet+dry), 0.5*(low+highNH3)
! ice/snow  as 0.5*(wet+dry), low NH3
! for SO4 also Reddy et al., 2005, Table 1
  RVDPOCE(11:12) = (/ 0.15E-02_JPRB, 0.15E-01_JPRB /)
  RVDPSIC(11:12) = (/ 0.25E-02_JPRB, 0.30E-02_JPRB /)
  RVDPLND(11:12) = (/ 0.25E-02_JPRB, 0.50E-02_JPRB /)
  RVDPLIC(11:12) = (/ 0.25E-02_JPRB, 0.10E-02_JPRB /)
!-- for tests with "no" dry deposition
!  RVDPOCE(11:12) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)
!  RVDPSIC(11:12) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)
!  RVDPLND(11:12) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)
!  RVDPLIC(11:12) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)

!-- related to sedimentation
! (m s-1)     NB: no explicit sedimentation originally accounted for SO2 in LMD-Z
!-- values as in 36R1
  RVSEDOCE(11:12) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDSIC(11:12) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLND(11:12) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLIC(11:12) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)

!-- a la M7
!  RVSEDOCE(11:12) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!  RVSEDSIC(11:12) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!  RVSEDLND(11:12) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!  RVSEDLIC(11:12) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!-- for tests with "no" sedimentation
!  RVSEDOCE(11:12) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)
!  RVSEDSIC(11:12) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)
!  RVSEDLND(11:12) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)
!  RVSEDLIC(11:12) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)

!-- coefficients describing the transfer from SO2 to SO4 as function of latitude
! -- GEMS original from LMD model, as in Huneeus et al., 2009, $3.1, eq.3, p.215
!  RSO2CV1 = 8.0_JPRB
!  RSO2CV2 = 5.0_JPRB
! -- adjusted     
!  RSO2CV1 = 7.5_JPRB
!  RSO2CV2 = 7.0_JPRB    
! -- from Météo-France
  RSO2CV1 = 4.0_JPRB
  RSO2CV2 = 3.5_JPRB    

!- Nitrates/Ammonium
!-- related to sedimentation
! (m s-1)   
  RVSEDOCE(13:14) = (/1.0226E-04_JPRB,   1.3352E-03_JPRB /)
  RVSEDSIC(13:14) = (/1.0226E-04_JPRB,   1.3352E-03_JPRB /)
  RVSEDLND(13:14) = (/1.0226E-04_JPRB,   1.3352E-03_JPRB /)
  RVSEDLIC(13:14) = (/1.0226E-04_JPRB,   1.3352E-03_JPRB /)

  RVSEDOCE(15) = 0.10E-02_JPRB
  RVSEDSIC(15) = 0.10E-02_JPRB
  RVSEDLND(15) = 0.10E-02_JPRB
  RVSEDLIC(15) = 0.10E-02_JPRB

!-- RMMD and rho
  RMMD_NI(1:2) = (/ 1.1498594_JPRB, 3.5939109_JPRB/)
  RRHO_NI(1:2) = (/ 1769._JPRB, 1769._JPRB /)

!-- dry deposition
  RVDPOCE(13:15) = (/0.15E-02_JPRB, 0.15E-02_JPRB, 0.15E-02_JPRB/)
  RVDPSIC(13:15) = (/0.15E-02_JPRB, 0.15E-02_JPRB, 0.15E-02_JPRB /)
  RVDPLND(13:15) = (/0.15E-02_JPRB, 0.15E-02_JPRB, 0.15E-02_JPRB /)
  RVDPLIC(13:15) = (/0.15E-02_JPRB, 0.15E-02_JPRB, 0.15E-02_JPRB /)

  RFRNI(1:2) = (0.4_JPRB,0.4_JPRB)
  RFRAM = 0.4_JPRB

!- fly ash
  RFRIF  = 0.8_JPRB
  IF (LAERNITRATE) THEN
    JOFFSET_NIT=3
  ENDIF
!-- related to dry deposition
  RVDPOCE(13+JOFFSET_NIT) = 0.20E-02_JPRB
  RVDPSIC(13+JOFFSET_NIT) = 0.20E-02_JPRB
  RVDPLND(13+JOFFSET_NIT) = 0.20E-02_JPRB
  RVDPLIC(13+JOFFSET_NIT) = 0.20E-02_JPRB

!-- related to sedimentation
!  LMDZ: no explicit sedimentation accounted for for fly ash
!-- adjusted visually ... but depends very much on how the source strength is defined
  RVSEDOCE(13+JOFFSET_NIT) = 0.50E-01_JPRB
  RVSEDSIC(13+JOFFSET_NIT) = 0.50E-01_JPRB
  RVSEDLND(13+JOFFSET_NIT) = 0.50E-01_JPRB
  RVSEDLIC(13+JOFFSET_NIT) = 0.50E-01_JPRB

!- volcanic sulfate (SO4 / SO2)  NB: EVERYTHING IS AS OF 2013+JOFFSET_NIT0729 SIMILAR TO TROP.SO2/SO4
!-- efficiency for scavenging: revised from original LMD-Z full model
! for SO4 directly from LMD-Z, for SO2 averaged of the explicit LMD-Z
! fraction of aerosols in aqueous phase for in-cloud scavenging (Reddy et al., 2005, Table 1)
! RFRVSO4 = (/ 0.8_JPRB, 0.2_JPRB /)
!  parameter f
  RFRVSO4 = (/ 0.7_JPRB, 0.2_JPRB /)
!-- for tests with "no" wet deposition
!  RFRVSO4 = (/ 0.1E-09_JPRB, 0.1E-09_JPRB /)

!- for info: M.Schulz (private comm.)  global numbers from HTAP model simulations
!  dry dep.SO2 > wet dep.SO2 (ratio 4:1)
!  dry dep.SO4 < wet.dep.SO4 (ratio 1:6)

!-- dry deposition
!-- original based om LMD-Z
  RVDPOCE(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/ 0.05E-02_JPRB, 0.70E-02_JPRB /)
  RVDPSIC(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/ 0.25E-02_JPRB, 0.20E-02_JPRB /)
  RVDPLND(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/ 0.25E-02_JPRB, 0.30E-02_JPRB /)
  RVDPLIC(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/ 0.25E-02_JPRB, 0.20E-02_JPRB /)

!-- for SO2, based on are-wide average from TM5 
! consistent with average (in terms of dry deposition speed) of Table 8.6.3. from Smith et al., 2003
! EMEP Report 2003 (www.emep.int/UniDoc/node11.html)! ocean taken as wet, low NH3
! land taken as 0.5*(wet+dry), 0.5*(low+highNH3)
! ice/snow  as 0.5*(wet+dry), low NH3
! for SO4 also Reddy et al., 2005, Table 1
!  RVDPOCE(14:15) = (/ 0.05E-02_JPRB, 0.15E-01_JPRB /)
!  RVDPSIC(14:15) = (/ 0.25E-02_JPRB, 0.30E-02_JPRB /)
!  RVDPLND(14:15) = (/ 0.25E-02_JPRB, 0.50E-02_JPRB /)
!  RVDPLIC(14:15) = (/ 0.25E-02_JPRB, 0.10E-02_JPRB /)
!-- for tests with "no" dry deposition
!  RVDPOCE(14:15) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)
!  RVDPSIC(14:15) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)
!  RVDPLND(14:15) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)
!  RVDPLIC(14:15) = (/ 0.10E-09_JPRB, 0.10E-09_JPRB /)

!-- related to sedimentation
! (m s-1)     NB: no explicit sedimentation originally accounted for SO2 in LMD-Z
!-- values as in 36R1
  RVSEDOCE(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDSIC(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLND(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)
  RVSEDLIC(14+JOFFSET_NIT:15+JOFFSET_NIT) = (/   0.10E-02_JPRB,   0.10E-02_JPRB /)

!-- a la M7
!  RVSEDOCE(14:15) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!  RVSEDSIC(14:15) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!  RVSEDLND(14:15) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!  RVSEDLIC(14:15) = (/   0.50E-03_JPRB,   0.00E+00_JPRB /)
!-- for tests with "no" sedimentation
!  RVSEDOCE(14:15) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)
!  RVSEDSIC(14:15) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)
!  RVSEDLND(14:15) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)
!  RVSEDLIC(14:15) = (/   0.10E-09_JPRB,   0.00E+00_JPRB /)

!-- coefficients describing the transfer from SO2 to SO4 as function of latitude
! -- GEMS original from LMD model, as in Huneeus et al., 2009, $3.1, eq.3, p.215
! NB: the coefficients for the transfer from volcanic SO2 to SO4 are THE SAME as above
  RVSO2CV1 = 8.0_JPRB
  RVSO2CV2 = 5.0_JPRB

! -- adjusted     
!  RVSO2CV1 = 7.5_JPRB
!  RVSO2CV2 = 7.0_JPRB    



ENDIF



!-- related to wet deposition (below cloud scavenging)
!- NB: in LMD-Z, 15 values for all possible types of ECMWF aerosols (all the same except 12=SO2)
! original values from LMD model  (values as in 36R1)
RALPHAR = (/&
 & 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.001_JPRB,&
 & 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.000_JPRB, 0.001_JPRB, 0.001_JPRB, 0.001_JPRB, 0.005_JPRB, 0.001_JPRB, 0.001_JPRB /)
RALPHAS = (/&
 &  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,&
 &  0.01_JPRB,  0.01_JPRB,  0.01_JPRB,  0.00_JPRB,  0.01_JPRB,  0.01_JPRB,  0.01_JPRB, 0.05_JPRB,  0.01_JPRB,  0.01_JPRB /)

!-- a la M7
!RALPHAR = (/ &
! & 0.100E-2_JPRB, 0.100E-2_JPRB, 0.100E-2_JPRB, 0.100E-2_JPRB, 0.100E-2_JPRB, 0.100E-2_JPRB, &
! & 1.000E-4_JPRB, 5.000E-5_JPRB, 1.000E-4_JPRB, 5.000E-5_JPRB, 1.000E-3_JPRB, 3.500E-4_JPRB, &
! & 1.000E-3_JPRB, 1.000E-3_JPRB, 1.000E-3_JPRB /)
!RALPHAS = (/ &
! & 0.100E-1_JPRB, 0.100E-1_JPRB, 0.100E-1_JPRB, 0.100E-1_JPRB, 0.100E-1_JPRB, 0.100E-1_JPRB, &
! & 1.000E-3_JPRB, 5.000E-4_JPRB, 1.000E-3_JPRB, 5.000E-4_JPRB, 1.000E-2_JPRB, 3.500E-3_JPRB, &
! & 1.000E-2_JPRB, 1.000E-2_JPRB, 1.000E-2_JPRB /)
!-- for tests with "no" wet deposition whatsoever
!RALPHAR = (/ &
! & 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, &
! & 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, &
! & 0.1E-09_JPRB, 0.000_JPRB  , 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB /)
!RALPHAS = (/ &
! & 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, &
! & 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB, &
! & 0.1E-09_JPRB, 0.00_JPRB   , 0.1E-09_JPRB, 0.1E-09_JPRB, 0.1E-09_JPRB /)


!*      3.    PARAMETERS RELATED TO TRANSPORT WITHIN THE FREE ATMOSPHERE
!             ----------------------------------------------------------

!-- related to conversion between -phobic and -philic
RGRATE = 7.1E-06_JPRB

RMASSE = (/&
  &  6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB&
  &  , 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB&
  &, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB, 6.02E+23_JPRB /)






!*      4.    FOR SENSITIVITY STUDIES, ADJUSTED PARAMETERS FOR VARIOUS AEROSOL PROCESSES
!             --------------------------------------------------------------------------

IF (RVSEDSS(1) /= 0._JPRB .OR. RVSEDSS(2) /= 0._JPRB .OR. RVSEDSS(3) /= 0._JPRB) THEN
  LLSS=.TRUE.
  RVSEDOCE(1:3) = RVSEDSS(1:3)
  RVSEDSIC(1:3) = RVSEDSS(1:3)
  RVSEDLND(1:3) = RVSEDSS(1:3)
  RVSEDLIC(1:3) = RVSEDSS(1:3)
ENDIF
IF (RVDEPSS(1) /= 0._JPRB .OR. RVDEPSS(2) /= 0._JPRB .OR. RVDEPSS(3) /= 0._JPRB) THEN
  LLSS=.TRUE.
  RVDPOCE(1:3) = RVDEPSS(1:3)
  RVDPSIC(1:3) = RVDEPSS(1:3)
  RVDPLND(1:3) = RVDEPSS(1:3)
  RVDPLIC(1:3) = RVDEPSS(1:3)
ENDIF
IF (RWDEPSS(1) /= 0._JPRB .OR. RWDEPSS(2) /= 0._JPRB .OR. RWDEPSS(3) /= 0._JPRB) THEN
  LLSS=.TRUE.
  RALPHAR(1:3) = RWDEPSS(1:3)
  RALPHAS(1:3) = RWDEPSS(1:3)*10._JPRB
ENDIF

IF (RVSEDDU(1) /= 0._JPRB .OR. RVSEDDU(2) /= 0._JPRB .OR. RVSEDDU(3) /= 0._JPRB) THEN
  LLDU=.TRUE.
  RVSEDOCE(1:3) = RVSEDDU(1:3)
  RVSEDSIC(1:3) = RVSEDDU(1:3)
  RVSEDLND(1:3) = RVSEDDU(1:3)
  RVSEDLIC(1:3) = RVSEDDU(1:3)
ENDIF
IF (RVDEPDU(1) /= 0._JPRB .OR. RVDEPDU(2) /= 0._JPRB .OR. RVDEPDU(3) /= 0._JPRB) THEN
  LLDU=.TRUE.
  RVDPOCE(4:6) = RVDEPDU(1:3)
  RVDPSIC(4:6) = RVDEPDU(1:3)
  RVDPLND(4:6) = RVDEPDU(1:3)
  RVDPLIC(4:6) = RVDEPDU(1:3)
ENDIF
IF (RWDEPDU(1) /= 0._JPRB .OR. RWDEPDU(2) /= 0._JPRB .OR. RWDEPDU(3) /= 0._JPRB) THEN
  LLDU=.TRUE.
  RALPHAR(4:6) = RWDEPDU(1:3)
  RALPHAS(4:6) = RWDEPDU(1:3)*10._JPRB
ENDIF

IF (RVSEDOM(1) /= 0._JPRB .OR. RVSEDOM(2) /= 0._JPRB) THEN
  LLOM=.TRUE.
  RVSEDOCE(7:8) = RVSEDOM(1:2)
  RVSEDSIC(7:8) = RVSEDOM(1:2)
  RVSEDLND(7:8) = RVSEDOM(1:2)
  RVSEDLIC(7:8) = RVSEDOM(1:2)
ENDIF
IF (RVDEPOM(1) /= 0._JPRB .OR. RVDEPOM(2) /= 0._JPRB) THEN
  LLOM=.TRUE.
  RVDPOCE(7:8) = RVDEPOM(1:2)
  RVDPSIC(7:8) = RVDEPOM(1:2)
  RVDPLND(7:8) = RVDEPOM(1:2)
  RVDPLIC(7:8) = RVDEPOM(1:2)
ENDIF
IF (RWDEPOM(1) /= 0._JPRB .OR. RWDEPOM(2) /= 0._JPRB) THEN
  LLOM=.TRUE.
  RALPHAR(7:8) = RWDEPOM(1:2)
  RALPHAS(7:8) = RWDEPOM(1:2)*10._JPRB
ENDIF

IF (RVSEDBC(1) /= 0._JPRB .OR. RVSEDBC(2) /= 0._JPRB) THEN
  LLBC=.TRUE.
  RVSEDOCE(9:10) = RVSEDBC(1:2)
  RVSEDSIC(9:10) = RVSEDBC(1:2)
  RVSEDLND(9:10) = RVSEDBC(1:2)
  RVSEDLIC(9:10) = RVSEDBC(1:2)
ENDIF
IF (RVDEPBC(1) /= 0._JPRB .OR. RVDEPBC(2) /= 0._JPRB) THEN
  LLBC=.TRUE.
  RVDPOCE(9:10) = RVDEPBC(1:2)
  RVDPSIC(9:10) = RVDEPBC(1:2)
  RVDPLND(9:10) = RVDEPBC(1:2)
  RVDPLIC(9:10) = RVDEPBC(1:2)
ENDIF
IF (RWDEPBC(1) /= 0._JPRB .OR. RWDEPBC(2) /= 0._JPRB) THEN
  LLBC=.TRUE.
  RALPHAR(9:10) = RWDEPBC(1:2)
  RALPHAS(9:10) = RWDEPBC(1:2)*10._JPRB
ENDIF

!-- NB: no gravitational sedimentation on SO2
IF (RVSEDSU(1) /= 0._JPRB .OR. RVSEDSU(2) /= 0._JPRB) THEN
  LLSU=.TRUE.
  RVSEDOCE(11:12) = RVSEDSU(1:2)
  RVSEDSIC(11:12) = RVSEDSU(1:2)
  RVSEDLND(11:12) = RVSEDSU(1:2)
  RVSEDLIC(11:12) = RVSEDSU(1:2)
ENDIF
IF (RVDEPSU(1) /= 0._JPRB .OR. RVDEPSU(2) /= 0._JPRB) THEN
  LLSU=.TRUE.
  RVDPOCE(11:12) = RVDEPSU(1:2)
  RVDPSIC(11:12) = RVDEPSU(1:2)
  RVDPLND(11:12) = RVDEPSU(1:2)
  RVDPLIC(11:12) = RVDEPSU(1:2)
ENDIF
!-- NB: no wet deposition on SO2
IF (RWDEPSU(1) /= 0._JPRB .OR. RWDEPSU(2) /= 0._JPRB) THEN
  LLSU=.TRUE.
  RALPHAR(11:12) = RWDEPSU(1:2)
  RALPHAS(11:12) = RWDEPSU(1:2)*10._JPRB
ENDIF
IF (RSUCV1 /= 0._JPRB .AND. RSUCV2 /= 0._JPRB) THEN
  LLSU=.TRUE.
  RSO2CV1=RSUCV1
  RSO2CV2=RSUCV2
ENDIF

!-- Nitrates
IF (RVSEDNI(1) /= 0._JPRB .OR. RVSEDNI(2) /= 0._JPRB) THEN
  LLNI=.TRUE.
  RVSEDOCE(13:14) = RVSEDNI(1:2)
  RVSEDSIC(13:14) = RVSEDNI(1:2)
  RVSEDLND(13:14) = RVSEDNI(1:2)
  RVSEDLIC(13:14) = RVSEDNI(1:2)
ENDIF
IF (RVDEPNI(1) /= 0._JPRB .OR. RVDEPNI(2) /= 0._JPRB ) THEN
  LLNI=.TRUE.
  RVDPOCE(13:14) = RVDEPNI(1:2)
  RVDPSIC(13:14) = RVDEPNI(1:2)
  RVDPLND(13:14) = RVDEPNI(1:2)
  RVDPLIC(13:14) = RVDEPNI(1:2)
ENDIF
IF (RWDEPNI(1) /= 0._JPRB .OR. RWDEPNI(2) /= 0._JPRB) THEN
  LLNI=.TRUE.
  RALPHAR(13:14) = RWDEPNI(1:2)
  RALPHAS(13:14) = RWDEPNI(1:2)*10._JPRB
ENDIF

!-- Ammonium
IF (RVSEDAM /= 0._JPRB) THEN
  LLAM=.TRUE.
  RVSEDOCE(15) = RVSEDAM
  RVSEDSIC(15) = RVSEDAM
  RVSEDLND(15) = RVSEDAM
  RVSEDLIC(15) = RVSEDAM
ENDIF
IF (RVDEPAM /= 0._JPRB ) THEN
  LLAM=.TRUE.
  RVDPOCE(15) = RVDEPAM
  RVDPSIC(15) = RVDEPAM
  RVDPLND(15) = RVDEPAM
  RVDPLIC(15) = RVDEPAM
ENDIF
IF (RWDEPAM /= 0._JPRB) THEN
  LLAM=.TRUE.
  RALPHAR(15) = RWDEPAM
  RALPHAS(15) = RWDEPAM*10._JPRB
ENDIF

IF (RVSEDVOL /= 0._JPRB) THEN
  LLVOL=.TRUE.
  RVSEDOCE(13+JOFFSET_NIT) = RVSEDVOL
  RVSEDSIC(13+JOFFSET_NIT) = RVSEDVOL
  RVSEDLND(13+JOFFSET_NIT) = RVSEDVOL
  RVSEDLIC(13+JOFFSET_NIT) = RVSEDVOL
ENDIF
IF (RVDEPVOL /= 0._JPRB) THEN
  LLVOL=.TRUE.
  RVDPOCE(13+JOFFSET_NIT) = RVDEPVOL
  RVDPSIC(13+JOFFSET_NIT) = RVDEPVOL
  RVDPLND(13+JOFFSET_NIT) = RVDEPVOL
  RVDPLIC(13+JOFFSET_NIT) = RVDEPVOL
ENDIF
IF (RWDEPVOL /= 0._JPRB) THEN
  LLVOL=.TRUE.
  RALPHAR(13+JOFFSET_NIT) = RWDEPVOL
  RALPHAS(13+JOFFSET_NIT) = RWDEPVOL*10._JPRB
ENDIF

IF (LLSS) THEN
  WRITE(NULOUT,FMT='(" RVSEDSS(1:3)=",3E10.3," RVDEPSS(1:3)=",3E10.3," RALPHAR_S(1:3)=",6E10.3)')&
    & (RVSEDOCE(JL),JL=1,3),(RVDPOCE(JL),JL=1,3),(RALPHAR(JL),RALPHAS(JL),JL=1,3)
ENDIF
IF (LLDU) THEN
  WRITE(NULOUT,FMT='(" RVSEDDU(1:3)=",3E10.3," RVDEPDU(1:3)=",3E10.3," RALPHAR_S(4:6)=",6E10.3)')&
    & (RVSEDOCE(JL),JL=4,6),(RVDPOCE(JL),JL=4,6),(RALPHAR(JL),RALPHAS(JL),JL=4,6)
ENDIF
IF(LLOM) THEN
  WRITE(NULOUT,FMT='(" RVSEDOM(7:8)=",2E10.3," RVDEPOM(7:8)=",2E10.3," RALPHAR_S(7:8)=",4E10.3)')&
    & (RVSEDOCE(JL),JL=7,8),(RVDPOCE(JL),JL=7,8),(RALPHAR(JL),RALPHAS(JL),JL=7,8)
ENDIF
IF(LLBC) THEN
  WRITE(NULOUT,FMT='(" RVSEDBC(9:10)=",2E10.3," RVDEPBC(9:10)=",2E10.3," RALPHAR_S(9:10)=",4E10.3)')&
    & (RVSEDOCE(JL),JL=9,10),(RVDPOCE(JL),JL=9,10),(RALPHAR(JL),RALPHAS(JL),JL=9,10)
ENDIF
IF(LLSU) THEN
  WRITE(NULOUT,FMT='(" RVSEDSU(11:12)=",2E10.3," RVDEPSU(11:12)=",2E10.3," RALPHAR_S(11:12)=",4E10.3)')&
    & (RVSEDOCE(JL),JL=11,12),(RVDPOCE(JL),JL=11,12),(RALPHAR(JL),RALPHAS(JL),JL=11,12)
ENDIF
IF(LLNI) THEN
  WRITE(NULOUT,FMT='(" RVSEDNI(13:14)=",2E10.3," RVDEPNI(13:14)=",2E10.3," RALPHAR_S(13:14)=",4E10.3)')&
    & (RVSEDOCE(JL),JL=13,14),(RVDPOCE(JL),JL=13,14),(RALPHAR(JL),RALPHAS(JL),JL=13,14)
ENDIF
IF(LLAM) THEN
  WRITE(NULOUT,FMT='(" RVSEDAM(15)=",2E10.3," RVDEPAM(15)=",1E10.3," RALPHAR_S(15)=",2E10.3)')&
    & RVSEDOCE(15),RVDPOCE(15),RALPHAR(15),RALPHAS(15)
ENDIF
IF(LLSU .OR. LLVOL) THEN
  WRITE(NULOUT,FMT='(" RSO2CV1=",1E10.3," RSO2CV2=",1E10.3)')&
    & RSO2CV1,RSO2CV2
ENDIF
IF (LLVOL) THEN
  WRITE(NULOUT,FMT='(" RVSEDVOL=",E10.3," RALPHAR_S=",2E10.3)')&
    & RVSEDVOL,RALPHAR(13+JOFFSET_NIT),RALPHAS(13+JOFFSET_NIT)
ENDIF
!     ----------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU_AERP',1,ZHOOK_HANDLE)
END SUBROUTINE SU_AERP

