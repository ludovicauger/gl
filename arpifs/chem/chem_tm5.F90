 SUBROUTINE CHEM_TM5 &
 &    (KSTEP, KIDIA  , KFDIA , KLON, KLEV ,KVCLIS,  &
 &     PTSTEP ,PDELP, PRS1, PRSF1, PGEOH, PQP, PTP, &
 &     PLP, PIP, PAP,  PALB, PLSM, PCSZA, PGELAT, & 
 &     PGELAM, PGEMU,  PKOZO,  PDV, PCEN , PTENC1, PBUDR, PBUDJ, PJOUT) 

!**   DESCRIPTION 
!     ----------
!
!   TM5 routine for IFS chemistry 
!
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_TM5* IS CALLED FROM *CHEM_MAIN*.

! INPUTS:
! -------
! KSTEP : Time step 
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! KVCLIS : Number Cariolle chmeistry coefficinets 
! PTSTEP:  Time step in seconds 
! PDELP(KLON,KLEV)            : PRESSURE DELTA in PRESSURE UNITES      (Pa)
! PRS1(KLON,0:KLEV)           : HALF-LEVEL PRESSURE           (Pa)
! PRSF1(KLON,KLEV)            : FULL-LEVEL PRESSURE           (Pa)
! PQP     (KLON,KLEV)         :  SPECIFIC HUMIDITY            (kg/kg)
! PTP     (KLON,KLEV)         :  TEMPERATURE                  (K)
! PLP     (KLON,KLEV)         :  LCWC                         (kg/kg)
! PIP     (KLON,KLEV)         :  ICWC                         (kg/kg)
! PAP     (KLON,KLEV)         :  CLOD FRACTION                 0..1  
! PLSM    (KLON)              : land-sea-mask
! PALB(KLON)                  : Surface albedo
! PLSM(KLON)                  : Land Sea Mask albedo
! PCSZA(KLON)                 : COS of Solar Zenit Angle
! PGELAM(KLON)                : LONGITUDE (RADIANS)
! PGELAT(KLON)                : LATITUDE (RADIANS) 
! PGEMU(KLON)                 : SINE OF LATITUDE
! PDV(KLON,NCHEM_DV)          : DEPOSITION VELOCITIES in m/s (positive) 
! PCEN(KLON,KLEV,NCHEM)       : CONCENTRATION OF TRACERS           (kg/kg)
! PKOZO(KLON,KLEV,KVCLIS)     : PHOTOCHEMICAL COEFFICIENTS COMPUTED FROM A 2D PHOTOCHEMICAL MODEL (KVCLIS=8)!
! PBUDR(KLON,KLEV,NCHEM)      : TENDENCIES DUE TO GAS-PHASE REACTIONS WITH OH (kg/kg/s)
! PBUDJ(KLON,KLEV,NCHEM)      : TENDENCIES (loss) DUE TO PHOTOLYSIS (kg/kg/s)
!
! OUTPUTS:
! -------
! PTENC1  (KLON,KLEV,NCHEM)     : TENDENCY OF CONCENTRATION OF TRACERS BECAUSE OF CHEMISTRY (kg/kg s-1), no update
! PJOUT   (KLON,KLEV,NPHOTO+1)  : Photolysis rates O3 , NO2, tau for output 
!
! LOCAL:
! -------
!
! ZCVM0(KLON,NCHEM)       : initial volume ratios OF TRACERS           (molec/cm3)
! ZCVM1(KLON,NCHEM)       :         volume ratios OF TRACERS ; corrected for NOx  (molec/cm3)
! ZCVM (KLON,NCHEM+3)     : final   volume ratios OF TRACERS           (molec/cm3)
! ZRJ(KLON,NPHOTO)        : photolysis reaction rates
! ZRR(KLON,NREAC)         : reaction rates
! ZCC (KPROMA,KFLEV)      : OVERHEAD CLOUD COVER 
! ZTAUC (KPROMA,KFLEV)    : CLOUD OPTICAL THICKNESS 
! ZTCTAUC (KPROMA)        : Total optical depth
! ZPCO3 (KPROMA,KFLEV)    : O3 column        
!
! ZCR2(KLON,NPHOTO)        : accumulators for budget calculations: photolysis
! ZCR3(KLON,NREAC)         : accumulators for budget calculations: gas phase chemistry
!
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*
!        VINCENT HUIJNEN    *KNMI*
!        This source code is based on TM5 (*The TM5-community*)

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-07-22
!        TM5-implementation of RnPb   scheme               : 2009-09-07
!        TM5-implementation of TM5-chemistry code structure: 2009-09-08
!        TM5-implementation of CBM-IV scheme               : 2009-09-23
!        Further code cleaning                             : 2011-10-25



USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
! NCHEM : number of chemical species
! YCHEM : Data structure with Chemistry meta data 
USE YOM_YGFL , ONLY : NCHEM , YCHEM, NCHEM_DV
USE TM5_CHEM_MODULE, ONLY : NPHOTO, NREAC, N_EXTRA, IO3, ICH4, IHNO3, INO3, &
 & JH2O2, XMAIR, XMH2O, IACID, IAIR, IH2O, IO3S, IRN222,IPB210, INO, INO2, &
 & INO3_A, ISO4, INH3 , INH4
USE YOMCST   , ONLY : RMD, RG , RPI   
USE YOERDI   , ONLY : REPCLC
USE YOECLD   , ONLY : REPSEC

USE CHEM_MIX , ONLY : LCHEM_DIAC, LCHEM_JOUT, LCHEM_0NOX 
USE YOMRIP   , ONLY : NINDAT 

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KSTEP, KIDIA , KFDIA , KLON , KLEV, KVCLIS
REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB),INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PGEOH(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PQP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PLP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PIP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT)   :: PTENC1(KLON,KLEV,NCHEM)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,NCHEM) 
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON)                  
REAL(KIND=JPRB),INTENT(IN)    :: PALB(KLON)                   
REAL(KIND=JPRB),INTENT(IN)    :: PLSM(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PGELAT(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PGELAM(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PGEMU(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PDV(KLON,NCHEM_DV)
REAL(KIND=JPRB),INTENT(IN)    :: PKOZO(KLON,KLEV,KVCLIS)
REAL(KIND=JPRB),INTENT(OUT)   :: PBUDJ(KLON,KLEV,NCHEM) 
REAL(KIND=JPRB),INTENT(OUT)   :: PBUDR(KLON,KLEV,NCHEM) 
REAL(KIND=JPRB),INTENT(OUT)   :: PJOUT(KLON,KLEV,NPHOTO+1)  


!*       0.5   LOCAL VARIABLES
!              ---------------

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * Lat /Lon
REAL(KIND=JPRB) , DIMENSION(KLON)   :: ZLAT
REAL(KIND=JPRB) , DIMENSION(KLON)   :: ZLON

! * counters
INTEGER(KIND=JPIM) :: JK, JL, JT, JLEV
!INTEGER(KIND=JPIM) :: IDRYDEP

! * chemical data 
REAL(KIND=JPRB) , DIMENSION(KLON,NCHEM+3)   :: ZCVM
REAL(KIND=JPRB) , DIMENSION(KLON,NCHEM)     :: ZCVM0, ZCVM1 
REAL(KIND=JPRB) , DIMENSION(KLON,N_EXTRA)   :: ZYE 
REAL(KIND=JPRB) , DIMENSION(KLON)           :: ZAIRDM

! * METEO-INFO; should in final version come from IFS
REAL(KIND=JPRB)     :: ZT(KLON,0:KLEV)  ! Temp
REAL(KIND=JPRB)     :: ZL(KLON,0:KLEV)  ! LCWC
REAL(KIND=JPRB)     :: ZI(KLON,0:KLEV)  ! ICWC
REAL(KIND=JPRB)     :: ZQ(KLON,0:KLEV)  ! q
!REAL(KIND=JPRB)     :: ZHGT(KLON)       ! geopotential layer bottom  

! * Photolysis data: cloud/ozone info, actinic fluxes, photolysis rates
REAL(KIND=JPRB) , DIMENSION(KLON)        :: ZCLOUD_FR
REAL(KIND=JPRB) , DIMENSION(KLON,KLEV)   :: ZCC
REAL(KIND=JPRB) , DIMENSION(KLON,KLEV)   :: ZTAUC
!REAL(KIND=JPRB) , DIMENSION(KLON,KLEV)   :: ZTAUC_TM5
REAL(KIND=JPRB) , DIMENSION(KLON)        :: ZTCTAUC,ZTCTAUC_TM5
REAL(KIND=JPRB) , DIMENSION(KLON,KLEV)   :: ZPCO3
REAL(KIND=JPRB)                          :: ZCOLO3(KLON,0:KLEV)

REAL(KIND=JPRB) , DIMENSION(KLON,KLEV,NPHOTO) :: ZRJ 
REAL(KIND=JPRB) , DIMENSION(KLON,NPHOTO)      :: ZRJ_IN

! * reaction rates
REAL(KIND=JPRB) , DIMENSION(KLON,NREAC)  :: ZRR

! * budget accumulators
REAL(KIND=JPRB) , DIMENSION(KLON,NPHOTO) :: ZCR2 
REAL(KIND=JPRB) , DIMENSION(KLON,NREAC)  :: ZCR3 
! * EQSAM input / output parameters
REAL(KIND=JPRB)                          :: ZTR,ZWV,ZRRH,ZRH,ZCCS
REAL(KIND=JPRB)                          :: ZNH,ZNO3,ZSO4
REAL(KIND=JPRB) , DIMENSION(4)           :: ZYEQ
! * deposition velocities, optionally provided via IFS
REAL(KIND=JPRB) , DIMENSION(KLON,NREAC)  :: ZVD
! * EBI-solver variables
INTEGER(KIND=JPIM) :: IMAXIT,ITEREBI,IB
REAL(KIND=JPRB)                          :: ZDT_EBI, ZDISTFAC
! * O3 tendency from Cariolle chemistry 
REAL(KIND=JPRB) , DIMENSION(KLON,KLEV)   :: ZTENO3COR
REAL(KIND=JPRB)                          :: ZPMAXO3CAR,ZPMINO3CAR,ZPO3CAR_RATIO
! * tendencies from surface / stratospheric BC
REAL(KIND=JPRB) , DIMENSION(KLON)         :: ZTENBC
INTEGER(KIND=JPIM)                        :: IMONTH, IDAY  

REAL(KIND=JPRB)                           :: ZRGI, ZDELP, ZT0NO, ZT0NO2 
LOGICAL                                   :: LLCOD_TM5

! * Some debugging quantities
!REAL(KIND=JPRB) , DIMENSION(KLEV,NCHEM) :: MIN_CVM0,MAX_CVM0,MIN_CVM,MAX_CVM,MAX_PTENC
!REAL(KIND=JPRB) , DIMENSION(KLEV)  :: MAX_ZTAUC
!REAL(KIND=JPRB)                    :: MAX_ZTCTAUC



! ------------------------------------------------------------------
#include "fcttim.h"
!-------------------------------------------------------------------
!#include "abor1.intfb.h"
#include "tm5_cloud_info.intfb.h"
#include "tm5_photolysis_rates.intfb.h"
#include "tm5_calrates.intfb.h"
!#include "tm5_noy.intfb.h"
#include "tm5_do_ebi.intfb.h"
#include "tm5_eqsam.intfb.h"
#include "tm5_boundary_ch4.intfb.h"
#include "tm5_boundary_hno3.intfb.h"
#include "tm5_getextra.intfb.h"
#include "tm5_incbud.intfb.h"
#include "tm5_reacbud.intfb.h"
#include "cod_op.intfb.h"
#include "o3chem.intfb.h"
#include "tm5_sundis.intfb.h"
!-----------------------------------------------------------------------
! chemistry scheme name - this will later also come from external input
IF (LHOOK) CALL DR_HOOK('CHEM_TM5',0,ZHOOK_HANDLE )

! Lat / Lon

DO JL=KIDIA,KFDIA
  ZLAT(JL)=(180.0_JPRB/RPI)*PGELAT(JL)
  ZLON(JL)=(180.0_JPRB/RPI)*PGELAM(JL)
ENDDO

! day_time=KSTEP*PTSTEP
! write(NULOUT,'(a30,f10.2,f10.2)')' Time in s since start; dt ' ,day_time,ptstep


!  1.1  Compute full level O3 TC

ZRGI=1.0_JPRB/RG

DO JL=KIDIA,KFDIA
  ZCOLO3(JL,0)=0.0_JPRB
  ZT(JL,0)=PTP(JL,1)
  ZQ(JL,0)=PQP(JL,1)
  ZL(JL,0)=PLP(JL,1)
  ZI(JL,0)=PIP(JL,1)
ENDDO

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA
    ZDELP=PDELP(JL,JLEV)
    ZCOLO3(JL,JLEV)=ZCOLO3(JL,JLEV-1)+MAX(0.0_JPRB,PCEN(JL,JLEV,IO3))*ZDELP*ZRGI
    ZPCO3(JL,JLEV)=ZCOLO3(JL,JLEV)
    ZT(JL,JLEV)=PTP(JL,JLEV)
    ZQ(JL,JLEV)=PQP(JL,JLEV)
    ZL(JL,JLEV)=PLP(JL,JLEV)
    ZI(JL,JLEV)=PIP(JL,JLEV)
  ENDDO
ENDDO

! 1.2  Calculate integrated cloud cover above level - adapted from cldpp.f90

ZCC=0.0_JPRB

DO JL=KIDIA,KFDIA
  ZCC(JL,1)=1.0_JPRB-MIN(MAX(PAP(JL,1),REPCLC),1.0_JPRB-REPCLC)
ENDDO

DO JLEV=2,KLEV
  DO JL=KIDIA,KFDIA
    IF(PAP(JL,JLEV-1) < 1.0_JPRB-REPSEC) THEN
      ZCC(JL,JLEV)=ZCC(JL,JLEV-1)* &
       & (1.0_JPRB-MAX(PAP(JL,JLEV),PAP(JL,JLEV-1)))&
       & /(1.0_JPRB-MIN(PAP(JL,JLEV-1),1.0_JPRB-REPSEC))
    ELSE
     ZCC(JL,JLEV) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA
    ZCC(JL,JLEV)=MAX(0.0_JPRB,1.0_JPRB-ZCC(JL,JLEV))
  ENDDO
ENDDO


! 1.3 Initialize budget accumulation...
IF (LCHEM_DIAC) THEN
  PBUDJ(:,:,:) = 0.0_JPRB 
  PBUDR(:,:,:) = 0.0_JPRB 
ENDIF

! 1.4 calculate cloud optical depth 
! please note that the arguments to cod_op range from 0:KLEV 

LLCOD_TM5=.false.

IF (LLCOD_TM5 ) THEN
! * overhead cloud overlap as input
!  CALL TM5_cloud_info(KIDIA,KFDIA,KLON,KLEV,PRS1, ZL, ZI, ZCC, ZTCTAUC ,ZTAUC, ZCLOUD_FR)
! * Cloud cover as input
  CALL TM5_cloud_info(KIDIA,KFDIA,KLON,KLEV,PRS1, ZL, ZI, PAP, ZTCTAUC ,ZTAUC, ZCLOUD_FR)
ELSE
! * IFS scheme
  CALL COD_OP(KLON,KFDIA,1, ZQ, ZT, PRS1, PRSF1 , PLSM, ZL, ZI, ZTCTAUC ,ZTAUC)
! * optionally additionally calculate ZCLOUD_FR based on TM5 routine
!  CALL TM5_cloud_info(KIDIA,KFDIA,KLON,KLEV,PRS1, ZL, ZI, PAP, ZTCTAUC_TM5 ,ZTAUC_TM5, ZCLOUD_FR)
ENDIF
! 1.5    calculate photolysis rates
!        ZCC (KPROMA,KFLEV)   - CLOUD COVER ABOVE        (required INPUT)
!        ZTAUC (KPROMA,KFLEV) - CLOUD OPTICAL THICKNESS  (required INPUT)
!        ZTCTAUC (KPROMA)     - Total optical depth      (required INPUT)
!        ZPCO3 (KPROMA,KFLEV) - O3 column                (required INPUT)

!* Use IFS integrated cloud cover
CALL TM5_photolysis_rates(KIDIA, KFDIA, KLON, KLEV, ZPCO3, PTP, PCSZA, PALB, ZCC(:,KLEV), ZTAUC, ZTCTAUC, &
   &          ZRJ, PRSF1, PRS1(:,KLEV))

!* Optionally use TM5 overhead cloud cover
!CALL TM5_photolysis_rates(KIDIA, KFDIA, KLON, KLEV, ZPCO3, PTP, PCSZA, PALB, ZCLOUD_FR, ZTAUC, ZTCTAUC, &
!   &          ZRJ, PRSF1, PRS1(:,KLEV))

! 1.6 adjust photolysis rate to sund earth distance variation
IMONTH=NMM(NINDAT)
IDAY=NDD(NINDAT)
CALL TM5_SUNDIS(IMONTH,IDAY,ZDISTFAC)
! apply correction
DO JT = 1, NPHOTO
  DO JLEV=1,KLEV
    DO JL=KIDIA,KFDIA
     ZRJ(JL,JLEV,JT) =ZDISTFAC *  ZRJ(JL,JLEV,JT)
    ENDDO
  ENDDO
ENDDO

!
! 1.7  for PZRJ output: Output photolysis rates
IF (LCHEM_JOUT) THEN
DO JT = 1, NPHOTO
  DO JLEV=1,KLEV
    DO JL=KIDIA,KFDIA
     PJOUT(JL,JLEV,JT) = ZRJ(JL,JLEV,JT)
    ENDDO
  ENDDO
ENDDO
!    for PZRJ output
 DO JL=KIDIA,KFDIA
   PJOUT(JL,1,NPHOTO+1) = ZTCTAUC(JL)
   PJOUT(JL,2,NPHOTO+1) = PALB(JL)
   PJOUT(JL,3,NPHOTO+1) = ZCLOUD_FR(JL)
   PJOUT(JL,4,NPHOTO+1) = ZPCO3(JL,KLEV)
   PJOUT(JL,5,NPHOTO+1) = ZTCTAUC_TM5(JL)
   PJOUT(JL,6,NPHOTO+1) = ZCC(JL,KLEV)
ENDDO

  
ENDIF

! 1.8 Store some cloud-related quantities in empty budget terms
IF (LCHEM_DIAC) THEN
    DO JL=KIDIA,KFDIA
    ! add some photolysis quantities (ZCLOUD_FR / ZTCTAUC) 
    ! into Pb & Rn photolysis entries at surface level...
      PBUDJ(JL,KLEV,IRN222)=ZCLOUD_FR(JL)
      PBUDJ(JL,KLEV,IPB210)=ZTCTAUC(JL)
    ENDDO
    DO JL=KIDIA,KFDIA
      PBUDR(JL,KLEV,IRN222)=ZCC(JL,KLEV)
      PBUDR(JL,KLEV,IPB210)=MAXVAL(PAP(JL,1:KLEV))
    ENDDO
ENDIF  

!2.0 loop over levels for solving chemistry
DO JK=1,KLEV

!* 2.1 Fill ZYE, an array containing 'extra' variables required for chemistry
   CALL TM5_GETEXTRA(KIDIA,KFDIA,KLON,KLEV,JK,PDELP,PRSF1,PTP,PLP,PIP,PCEN,ZYE)
 
!2.2 calculate reaction rates ZRR using pre-calculated, temperature-dependent values 
!    also finalize evaluation of ZRJ
   DO JT=1,NPHOTO
     ZRJ_IN(:,JT)=ZRJ(:,JK,JT)
   ENDDO
   CALL TM5_CALRATES(KIDIA, KFDIA, KLON, JK, KLEV, PTP, PRSF1 , PQP,PAP, PIP,PLP, ZYE, ZRJ_IN, ZRR)     

!2.3 convert concentrations (mass mixing ratios) to #/cm3
   DO JL=KIDIA,KFDIA
!*   ZAIRD(JL) = 7.24291e24_JPRB*PRSF1(JL,JK)/PTP(JL,JK)  * 1e-3_JPRB *1.0e-6_JPRB * 10.0_JPRB
!*   ZAIRD(JL) = 7.24291e24_JPRB*PRSF1(JL,JK)/PTP(JL,JK)  * 1e-3_JPRB *1.0e-6_JPRB * 10.0_JPRB
!*   mutiply with RMD (dry air molar mass) for efficiency  
     ZAIRDM(JL) = (7.24291e16_JPRB*PRSF1(JL,JK)/PTP(JL,JK)) * RMD
!*   fill some extra fields, required for budget calculations:
     ZCVM(JL,iair)=ZAIRDM(JL) / RMD
     ZCVM(JL,ih2o)=PQP(JL,JK)*ZAIRDM(JL)/xmh2o
     ZCVM(JL,iacid)=0.
     DO JT=1,NCHEM
       IF (TRIM(YCHEM(JT)%CNAME) /= "PSC" ) THEN   
!*       assure positivity for initial concentrations
         ZCVM0(JL,JT) = MAX(PCEN(JL,JK,JT) / YCHEM(JT)%RMOLMASS *ZAIRDM(JL) ,0._JPRB) 
!*       ZCVM0(JL,JT) =     PCEN(JL,JK,JT) / YCHEM(JT)%RMOLMASS *ZAIRDM(JL) 
       ELSE
!*       PSC is not part of chemistry 
         ZCVM0(JL,JT) = 0.0_JPRB   
       ENDIF 
!*     initialize final (ZCVM) and intermediate (ZCVM1) concentrations
       ZCVM(JL,JT)  = ZCVM0(JL,JT)   
       ZCVM1(JL,JT) = ZCVM0(JL,JT)
     ENDDO
   ENDDO


!2.4 Treatment of dry deposition within chemistry:
   ZVD(:,:) = 0.0_JPRB
! see new routine CHEM_DRYDEP 
!   IF ( .NOT. LCHEM_DDFLX )THEN
!   !   deposition velocities are applied in chemistry!!'
!      IF (JK == KLEV) then 
!         DO JL=KIDIA,KFDIA
!           ZHGT(JL) =  PGEOH(JL,KLEV-1)  * ZRGI  ! height in meter
!         ENDDO
!         IDRYDEP=0 
!         DO  JT=1,NCHEM
!           IF (YCHEM(JT)%IGRIBDV > 0 ) THEN
!             IDRYDEP=IDRYDEP+1
!             DO JL=KIDIA,KFDIA
!               ZVD(JL,JT) =  PDV(JL,IDRYDEP) / ZHGT(JL)  
!             ENDDO 
!           ENDIF 
!         ENDDO 
!      ENDIF 
!   ENDIF 

!2.5 set ZCR2 / ZCR3 budget accumulators for this level to zero.
   IF (LCHEM_DIAC) THEN
      ZCR2(:,:) = 0._JPRB
      ZCR3(:,:) = 0._JPRB
   ENDIF

!2.6 Initialize NOy components - should not be used!!!
   ! CALL TM5_NOy_mass_init(KIDIA,KFDIA,KLON,ZCVM1)

!3.0 Perform iterations for chemical solver
   ITEREBI=MAX(1_JPIM,NINT(PTSTEP/1350_JPIM))  !needed if PTSTEP > 2400
   ZDT_EBI=PTSTEP/ITEREBI
   DO IB=1_JPIM,ITEREBI  


!3.1  wet sulphur/ammonia chemistry
      CALL WETS(KIDIA, KFDIA, KLON,ZDT_EBI,PTP(:,JK),PAP(:,JK),ZCVM1,ZCVM,ZYE)

      IMAXIT=8_JPIM ! maximum EBI iterations
      IF(KLEV+1-JK<=4) IMAXIT = IMAXIT*2   ! surface layers more iterations
!3.2  Call 'euler backward integration' - solver for individual levels
      CALL TM5_DO_EBI(KIDIA, KFDIA, KLON, IMAXIT, ZDT_EBI, ZRR, ZRJ_IN, ZCVM1,ZYE, ZCVM, ZVD)

!3.3   Perform NOy mass correction step - depreciated
       ! CALL TM5_NOy_MASS_END(KIDIA,KFDIA,KLON,ZCVM1,ZCVM,ZVD,ZDT_EBI)


      IF (LCHEM_DIAC) THEN
!3.4     increase budget accumulators ZCR2 and ZCR3 (photolysis / gas-phase chem)
         CALL TM5_INCBUD(KIDIA, KFDIA, KLON, ZRR, ZRJ_IN, ZCVM, ZCR2, ZCR3  )
      ENDIF

!3.5 Update initial concentrations in solver
      DO JL=KIDIA,KFDIA
        DO JT=1,NCHEM 
          ZCVM1(JL,JT) = ZCVM(JL,JT)
        ENDDO
      ENDDO

   ENDDO ! iterebi

!3.6 Check on final concentrations  - should not be necessary
   !  DO JL=KIDIA,KFDIA
   !    DO JT=1,NCHEM 
   !      ZCVM(JL,JT) = max(ZCVM(JL,JT),0.0_JPRB)
   !    ENDDO
   !  ENDDO

!3.7 add budgets for this timestep
   IF (LCHEM_DIAC) THEN
      CALL TM5_REACBUD(KIDIA, KFDIA, KLON, KLEV, JK, ITEREBI, ZAIRDM, ZCR2, ZCR3, PBUDJ, PBUDR) 
   ENDIF

!4.0 Eqsam solver for aerosol- gas phase interaction
   DO JL=KIDIA,KFDIA
   
      ! Calculate RH - relative humidity
      ZTR = 1._JPRB - 373.15/PTP(JL,JK)
      ZWV=exp((((-.1299_JPRB*ZTR-.6445)*ZTR-1.976_JPRB)*ZTR+13.3185_JPRB)*ZTR)
      ! use ZVM(JL,ih2o), but devide by RMD, as this was not done above!
      ZRRH = ZCVM(JL,ih2o)/RMD*PTP(JL,JK)/(1013.25*ZWV*7.24e16)
      ZRH = 0.01_JPRB*max(0.01_JPRB, min(ZRRH, 99.9_JPRB ) )   ! 0-0.999 scale!
      ! scale relative humidity to cloudfree part
      ! assuming 100% rh in the cloudy part, but never smaller than 0.75!
      IF (ZRH > 0.90) THEN 
         ZCCS = PAP(JL,JK)
         IF((1._JPRB - ZCCS) > tiny(ZCCS)) ZRH = MAX(0.75_JPRB, (ZRH-ZCCS)/(1._JPRB - ZCCS)) 
      ENDIF
      
      ZNH = (ZCVM(JL,INH3) + ZCVM(JL,INH4))/6.02e23_JPRB * 1e6_JPRB ! molec/cm3 -> mol/m3
      ZNO3 = (ZCVM(JL,INO3_A) + ZCVM(JL,IHNO3))/6.02e23_JPRB * 1e6_JPRB ! molec/cm3 -> mol/m3
      ZSO4 = ZCVM(JL,ISO4)/6.02e23_JPRB*1e6_JPRB ! molec/cm3 -> mol/m3 . SO4 is ony used in input
      CALL TM5_EQSAM(PTP(JL,JK),ZRH,ZNH,ZNO3,ZSO4,ZYEQ)
      
      ZCVM(JL,IHNO3) = ZYEQ(1)*6.02e23*1e-6 !  mol/m3 -> molec/cm3 
      ZCVM(JL,INH3)  = ZYEQ(2)*6.02e23*1e-6
      ZCVM(JL,INH4)  = ZYEQ(3)*6.02e23*1e-6
      ZCVM(JL,INO3_A)= ZYEQ(4)*6.02e23*1e-6
      
   ENDDO



!5.0 convert concentration tendencies to mass mixing ratio
   DO JL=KIDIA,KFDIA
     DO JT=1,NCHEM 
       IF (TRIM(YCHEM(JT)%CNAME) /= "PSC") THEN 
         PTENC1(JL,JK,JT) =   (ZCVM(JL,JT)-ZCVM0(JL,JT)) * YCHEM(JT)%RMOLMASS /(ZAIRDM(JL)*PTSTEP)
       ELSE
         PTENC1(JL,JK,JT) = 0.0_JPRB        
       ENDIF  
     ENDDO
   ENDDO



ENDDO ! loop over levels

!6.0  cariolle ozone chemistry  

ZTENO3COR(KIDIA:KFDIA,1:KLEV) = 0.0_JPRB

! for O3S 
 CALL O3CHEM ( KIDIA, KFDIA, KLON, 1, KLEV, KVCLIS, PGEMU, PCSZA, &
    & PRS1, PRSF1, PKOZO, PDELP, PTP, PCEN(:,:,IO3S), &
    & PTENC1(:,:,IO3S))

! for O3
 CALL O3CHEM ( KIDIA, KFDIA, KLON, 1, KLEV, KVCLIS, PGEMU, PCSZA, &
    & PRS1, PRSF1, PKOZO, PDELP, PTP, PCEN(:,:,IO3), &
    & ZTENO3COR)

!ENDIF

! 6.1 replace tendecies for ozone above ZPMAXO3CAR with Cariolle tendency.
! The stratosphere is defined at zonal mean ozone levels exceeding 150 ppb
! based on a climatology. This boundary can approximately be described
! by the function P = 230-148*( cos(lat) )^4 (hPa)
! stratospheric Cariolle chemistry at (P-20) hPa is applied.

 DO JK=1,KLEV
   DO JL=KIDIA,KFDIA
     ZPMAXO3CAR=25000_JPRB - 14800_JPRB * (COS(PGELAT(JL)))**4_JPIM
     ZPMINO3CAR=ZPMAXO3CAR-4000_JPRB
     IF (PRSF1(JL,JK)<= ZPMAXO3CAR)  THEN
         ! At least partialy stratospheric tendencies
      IF (PRSF1(JL,JK)> ZPMINO3CAR)  THEN
         ! Transition region ZPMAX > P > ZPMIN
         ZPO3CAR_RATIO=(PRSF1(JL,JK)-ZPMINO3CAR)/(ZPMAXO3CAR-ZPMINO3CAR)
         PTENC1(JL,JK,IO3) =  ZPO3CAR_RATIO* PTENC1(JL,JK,IO3) +(1_JPRB-ZPO3CAR_RATIO)* ZTENO3COR(JL,JK) 
      ELSE
        ! completely stratospheric region: P < ZPMIN
        PTENC1(JL,JK,IO3) =  ZTENO3COR(JL,JK) 
      ENDIF

    ENDIF
   ENDDO
 ENDDO

!
! 6.2 replace CH4 at surface with value from boundary condition. 
!     Note: this should be made month-dependent.
CALL TM5_BOUNDARY_CH4(KIDIA,KFDIA,KLON,PGELAT,PCEN(:,KLEV,ICH4),ZTENBC)

DO JL=KIDIA,KFDIA
  PTENC1(JL,KLEV,ICH4) =  ZTENBC(JL)  / PTSTEP
ENDDO

IMONTH=NMM(NINDAT)

!* estimate level at which pressure is 10 hPa. Only search at the 'upper' one-third part of the domain
JLEV = 1
DO JK=1,KLEV/3_JPIM
  IF (PRSF1(KIDIA,JK) <= 1000_JPRB) JLEV =  JK
ENDDO

!6.3 replace tm5-HNO3 concentrations at 10 hPa with value from boundary condition. 
CALL TM5_BOUNDARY_HNO3(KIDIA,KFDIA,KLON,IMONTH,PGELAT,PCEN(:,JLEV,IHNO3),PCEN(:,JLEV,IO3),ZTENBC)

!* No constraints above 10 hpa
DO JL=KIDIA,KFDIA
  PTENC1(JL,JLEV,IHNO3) =  ZTENBC(JL)  / PTSTEP

! store this special tendency into the empty 'NO3' tendency for reaction with OH...
  PBUDR(JL,JLEV,INO3)=PTENC1(JL,JLEV,IHNO3)
ENDDO

!6.4 set NO2 and NO tendencies to ensure zero NOx in Stratopshere
IF (LCHEM_0NOX) THEN
 DO JK=1,KLEV
   DO JL=KIDIA,KFDIA
     ZPMAXO3CAR=25000_JPRB - 14800_JPRB * (COS(PGELAT(JL)))**4_JPIM
     ZPMINO3CAR=ZPMAXO3CAR-4000_JPRB
     ZT0NO= -1.0_JPRB *  ( PCEN(JL,JK,INO) / PTSTEP )
     ZT0NO2= -1.0_JPRB *  ( PCEN(JL,JK,INO2) / PTSTEP )

     IF (PRSF1(JL,JK)<= ZPMAXO3CAR)  THEN
         ! At least partialy stratospheric tendencies
      IF (PRSF1(JL,JK)> ZPMINO3CAR)  THEN
         ! Transition region ZPMAX > P > ZPMIN
         ZPO3CAR_RATIO=(PRSF1(JL,JK)-ZPMINO3CAR)/(ZPMAXO3CAR-ZPMINO3CAR)
         PTENC1(JL,JK,INO) =  ZPO3CAR_RATIO* PTENC1(JL,JK,INO) +(1_JPRB-ZPO3CAR_RATIO)* ZT0NO  
         PTENC1(JL,JK,INO2) =  ZPO3CAR_RATIO* PTENC1(JL,JK,INO2) +(1_JPRB-ZPO3CAR_RATIO)* ZT0NO2  
      ELSE
        ! completely stratospheric region: P < ZPMIN
        PTENC1(JL,JK,INO) =  ZT0NO  
        PTENC1(JL,JK,INO2) =  ZT0NO2  
      ENDIF

    ENDIF
    
!    IF (PRSF1(JL,JK) <= ZPMAXO3CAR) THEN 
!      IF ( ZTENO3COR(JL,JK)*3600.0_JPRB > PCEN(JL,JK,IO3) * 0.01_JPRB )  & 
!   &  WRITE(NULOUT,*) ' O3Chem high tend ', JL, JK,  ZTENO3COR(JL,JK)*3600.0_JPRB, PCEN(JL,JK,IO3)  
!    ENDIF
   ENDDO
 ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('CHEM_TM5',1,ZHOOK_HANDLE )
END SUBROUTINE CHEM_TM5 





