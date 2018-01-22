 SUBROUTINE CHEM_BASCOE &
 &    (YDML_GCONF,YDCHEM,KSTEP, KIDIA  , KFDIA , KLON, KLEV ,  &
 &     PTSTEP ,PDELP, PRS1, PRSF1, PGEOH, PQP, PTP, &
 &     PCSZA, PGELAT, PGELAM, &
 &     PGEMU,   PCEN , PTENC1, POUT) 

!**   DESCRIPTION 
!     ----------
!
!   routine for C-IFS-BASCOE stratospheric chemistry 
!
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_BASCOE* IS CALLED FROM *CHEM_MAIN*.

! INPUTS:
! -------
! KSTEP : Time step 
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! PTSTEP:  Time step in seconds 
! PDELP(KLON,KLEV)            : PRESSURE DELTA in PRESSURE UNITES      (Pa)
! PRS1(KLON,0:KLEV)           : HALF-LEVEL PRESSURE           (Pa)
! PRSF1(KLON,KLEV)            : FULL-LEVEL PRESSURE           (Pa)
! PQP     (KLON,KLEV)         :  SPECIFIC HUMIDITY            (kg/kg)
! PTP     (KLON,KLEV)         :  TEMPERATURE                  (K)
! PCSZA(KLON)                 : COS of Solar Zenit Angle
! PGELAM(KLON)                : LONGITUDE (RADIANS)
! PGELAT(KLON)                : LATITUDE (RADIANS) 
! PGEMU(KLON)                 : SINE OF LATITUDE
! PCEN(KLON,KLEV,NCHEM)       : CONCENTRATION OF TRACERS           (kg/kg)
!
! OUTPUTS:
! -------
! PTENC1  (KLON,KLEV,NCHEM)     : TENDENCY OF CONCENTRATION OF TRACERS BECAUSE OF CHEMISTRY (kg/kg s-1), no update
! POUT (KLON,KLEV,5)            : additional output, e.g. UBC contribution , Photolysis rates O3 , NO2, tau for output 
!
! LOCAL:
! -------
!
! ZCVM0(KLON,NCHEM)       : initial volume ratios OF TRACERS           (molec/cm3)
! ZCVM (KLON,NCHEM+3)     : final   volume ratios OF TRACERS           (molec/cm3)
! ZCC (KPROMA,KFLEV)      : OVERHEAD CLOUD COVER 
! ZTAUC (KPROMA,KFLEV)    : CLOUD OPTICAL THICKNESS 
! ZTCTAUC (KPROMA)        : Total optical depth
! ZPCO3 (KPROMA,KFLEV)    : O3 column        
!
!
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*
!        VINCENT HUIJNEN    *KNMI*
!        Quentin Errera     *BIRA*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2014-02-01
!        TM5 -code structure                               : 2009-10-25
!        BASCOE-implementation of BASCOE scheme            : 2014-03-03



USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
! NCHEM : number of chemical species
! YCHEM : Data structure with Chemistry meta data 
USE YOMLUN   , ONLY : NULERR
USE YOMCHEM  , ONLY : TCHEM
USE YOMCST   , ONLY : RMD, RG , RPI , RNAVO
USE YOMRIP0  , ONLY : NINDAT 
USE BASCOE_MODULE, ONLY : IO3, ICH4, IH2O, ISTRATAER, NDISS,NHET, NBINS, NAER, &
  &  IN2O5, IHCL, IHOCL, ICLONO2,IHOBR, IHBR,IBRONO2, IHNO3, &
  & NBC, BASCOE_BC,BASCOE_BCVAL, J_CH4, J_N2O, J_O3_O1D
USE BASCOE_KPP_PARAMETERS, ONLY : NREACT,NVAR,NFIX,NHEXIT
USE BASCOE_KPP_GLOBAL    , ONLY : RTOL,ATOL,ROUNDOFF_STORE
USE CIFS_KPP_INTPARAM  , ONLY : HMIN,HSTART,RTOLS_G,IAUTONOM,IROSMETH, VMR_BAD_LARGE


IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TCHEM)       ,INTENT(INOUT):: YDCHEM
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
INTEGER(KIND=JPIM),INTENT(IN) :: KSTEP, KIDIA , KFDIA , KLON , KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB),INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PGEOH(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PQP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT)   :: PTENC1(KLON,KLEV,YDML_GCONF%YGFL%NCHEM)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,YDML_GCONF%YGFL%NCHEM) 
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON)                  
REAL(KIND=JPRB),INTENT(IN)    :: PGELAT(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PGELAM(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PGEMU(KLON)
REAL(KIND=JPRB),INTENT(OUT)   :: POUT(KLON,KLEV,5)  


!*       0.5   LOCAL VARIABLES
!              ---------------

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * Lat /Lon time
REAL(KIND=JPRB) , DIMENSION(KLON)   :: ZLAT
REAL(KIND=JPRB) , DIMENSION(KLON)   :: ZLON
INTEGER(KIND=JPIM)                  :: IMONTH, IDAY, IYEAR, IJUL,IJUL0,IJULMAX  
REAL(KIND=JPRB)                     :: ZUT

! * counters
INTEGER(KIND=JPIM) :: JK, JL, JT, JLEV
!INTEGER(KIND=JPIM) :: IDRYDEP

! * chemical data 
REAL(KIND=JPRB) , DIMENSION(KLON,YDML_GCONF%YGFL%NCHEM+3)   :: ZCVM
REAL(KIND=JPRB) , DIMENSION(KLON,YDML_GCONF%YGFL%NCHEM)     :: ZCVM0 
REAL(KIND=JPRB)                             :: ZAIRDM,ZDENS

! * Photolysis data: cloud/ozone info, actinic fluxes, photolysis rates
REAL(KIND=JPRB) , DIMENSION(KLON,KLEV)   :: ZPCO3
REAL(KIND=JPRB)                          :: ZCOLO3(KLON,0:KLEV)
REAL(KIND=JPRB)                          :: ZCOLO3_DU(KLON,KLEV)

! * reaction rates
!REAL(KIND=JPRB) , DIMENSION(KLON,NREAC)  :: ZRR

REAL(KIND=JPRB)                           :: ZRGI, ZDELP 

! BASCOE Conversions  : 1.255e+21 *.767e-17   from kg/m2 --> mol/cm2 --> DU
!REAL(KIND=JPRB), PARAMETER   :: ZTODU = 47296. ! O3 from kg/m2 --> DU
REAL(KIND=JPRB)                           :: ZCST  ! molec/cm2 -> DU
REAL(KIND=JPRB)                           :: ZVMRO3,ZSZA, ZHGT, ZH2O_ECMWF
REAL(KIND=JPRB), DIMENSION(NDISS)         :: ZAJVAL
REAL(KIND=JPRB), DIMENSION(NHET)          :: ZRHET
REAL(KIND=JPRB),PARAMETER                 :: ZSMALL_VMR=1.0E-30                        


!KPP related
INTEGER(KIND=JPIM),DIMENSION(20)         :: ICNTRL, ISTATUS
REAL(KIND=JPRB),   DIMENSION(20)         :: ZCNTRL, ZCNTRL_P, ZSTATE
REAL(KIND=JPRB),   DIMENSION(NREACT)     :: ZRCONST
REAL(KIND=JPRB),   DIMENSION(NVAR)       :: ZVAR
REAL(KIND=JPRB),   DIMENSION(NFIX)       :: ZFIX
INTEGER(KIND=JPIM)                       :: IERR

! Strat. PSC / aerosol related 
LOGICAL,            DIMENSION(KLON)        :: LL_PSC_POSSIBLE
INTEGER(KIND=JPIM), DIMENSION(KLON)        :: JBOT_PSC,JTOP_PSC
REAL(KIND=JPRB),    DIMENSION(KLON,KLEV,NBINS)   :: ZSA_SIZEDIST
REAL(KIND=JPRB),    DIMENSION(KLON,KLEV,NAER)    :: ZAER
REAL(KIND=JPRB),    DIMENSION(KLON,KLEV)  :: ZAER_INFO
INTEGER(KIND=JPIM), DIMENSION(KLON)       :: JTROPOP
INTEGER(KIND=JPIM), DIMENSION(9)          :: JHET_TRACER
INTEGER(KIND=JPIM), DIMENSION(2)          :: JPSC_TRACER

! Surface boundary conditions (BASCOE)
REAL(KIND=JPRB) , DIMENSION(KLON)         :: ZTENBC
INTEGER(KIND=JPIM)                        :: JBC
REAL(KIND=JPRB)                           :: ZBCVAL

! Variables used to compute altitude
REAL(KIND=JPRB)       :: ZPSURF_STD,ZSURF_H, ZTHKNESS,ZHGT_BASCOE(KLON,KLEV)


! ------------------------------------------------------------------
#include "fcttim.func.h"
!-------------------------------------------------------------------
#include "bascoe_GS_LIQ.intfb.h"
! #include "bascoe_zenith_fct.intfb.h"
#include "bascoe_hetconst.intfb.h"
#include "bascoe_j_interp.intfb.h"
#include "bascoe_psc_param.intfb.h"
#include "bascoe_psc_possible.intfb.h"
#include "bascoe_tropopause.intfb.h"
!#include "bascoe_wetdep.intfb.h"
! KPP code
#include "bascoe_kpp_Rates.intfb.h"
#include "bascoe_v0_kpp_initialize.intfb.h"
#include "bascoe_kpp_Integrator.intfb.h"
#include "bascoe_v0_kpp_update_cifs_conc.intfb.h"
#include "cifs_kpp_wlamch.intfb.h"
! CH4 boundary condition...
! #include "tm5_boundary_ch4.intfb.h"
!-----------------------------------------------------------------------
! chemistry scheme name - this will later also come from external input
IF (LHOOK) CALL DR_HOOK('CHEM_BASCOE',0,ZHOOK_HANDLE )
!-----------------------------------------------------------------------
! chemistry scheme name - this will later also come from external input
ASSOCIATE(LCHEM_JOUT=>YDCHEM%LCHEM_JOUT, NCHEM=>YDML_GCONF%YGFL%NCHEM, YCHEM=>YDML_GCONF%YGFL%YCHEM, &
 & YDRIP=>YDML_GCONF%YRRIP )
!-----------------------------------------------------------------------


! Preparation for kpp - solver

! Set kpp parameters to default, taken from cifs_kpp_IntParam module 
! See comments in Integrator module for
! a list of the defaults.

!VH RTOLS = RTOLS_G

RTOL(1:NVAR) = 2. * RTOLS_G

ATOL(1:NVAR) = 10.  !  was 1.e-16*cfactor before v3s04 or v3d06

ICNTRL(:) = 0_JPIM
ICNTRL(1) = IAUTONOM
! Change some parameters from the default to new values
! Select Integrator
!    ICNTRL(3)  -> selection of a particular method.
!   For Rosenbrock, options are:
!       = 0 :  default method is Rodas3
!       = 1 :  method is  Ros2
!       = 2 :  method is  Ros3 
!       = 3 :  method is  Ros4 
!       = 4 :  method is  Rodas3
!       = 5 :  method is  Rodas4

! ----------------------------------------------------------------------
!  Set Integrator input parameters. Values set in chem_IntParam.f90
! ----------------------------------------------------------------------
ICNTRL(3) = IROSMETH
!VH ICNTRL(4) = 200 ! set max. no of steps ?
ICNTRL(7) = 1 ! Currently no adjoint

ZCNTRL(:) = 0._JPRB
ZCNTRL(1) = HMIN
ZCNTRL(2) = PTSTEP
ZCNTRL(3) = HSTART

! Preferred time step - should be made flexible (see HSAVE_KPP)
!ZSTATE(Nhexit) = 0._JPRB

! Lat / Lon
DO JL=KIDIA,KFDIA
  ZLAT(JL)=(180.0_JPRB/RPI)*PGELAT(JL)
  ZLON(JL)=(180.0_JPRB/RPI)*PGELAM(JL)
ENDDO

! Initialize appropriate tracers for strat. heterogeneous and psc chemistry
JHET_TRACER(1)= IH2O
JHET_TRACER(2)= IN2O5
JHET_TRACER(3)= IHCL
JHET_TRACER(4)= IHOCL
JHET_TRACER(5)= ICLONO2
JHET_TRACER(6)= IHOBR
JHET_TRACER(7)= IHBR
JHET_TRACER(8)= IBRONO2
JHET_TRACER(9)= IHNO3

JPSC_TRACER(1)= IH2O
JPSC_TRACER(2)= IHNO3

! Time stuff: Start time...
IYEAR=NCCAA(NINDAT)
IMONTH=NMM(NINDAT)
IDAY=NDD(NINDAT)
! Start Jul day + number of days since start of model 
IJUL=RJUDAT(IYEAR,IMONTH,IDAY) + YDRIP%NSTADD
IJUL0=RJUDAT(IYEAR,1,1)
! Number of days in this year:
IJULMAX=RJUDAT(IYEAR,12,31) - IJUL0

! Day of the year:
IJUL=IJUL-IJUL0
IF (IJUL > IJULMAX) THEN 
! In case of end of year, subtract
  IJUL = IJUL-IJULMAX
ENDIF

! RHGMT: GMT time of model - between 0 and 86400.
! ZUT: Time of day in hours.
ZUT = YDRIP%RHGMT /3600.


! Compute here 'roundoff' number - there is a paralellization
! issue when calling WLMACH as part of kpp-code.
IF ( KSTEP == 0_JPIM ) THEN
    CALL CIFS_KPP_WLAMCH(ROUNDOFF_STORE , 'E')
ENDIF

!  1.1  Compute full level O3 TC

ZRGI=1.0_JPRB/RG

DO JL=KIDIA,KFDIA
  ZCOLO3(JL,0)=0.0_JPRB
ENDDO

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA
    ZDELP=PDELP(JL,JLEV)
    ZCOLO3(JL,JLEV)=ZCOLO3(JL,JLEV-1)+MAX(0.0_JPRB,PCEN(JL,JLEV,IO3))*ZDELP*ZRGI
    ZPCO3(JL,JLEV)=ZCOLO3(JL,JLEV)
  ENDDO
ENDDO

! BASCOE variant to compute overhead column [DU]
!-----------------------------------------------------------------------
! Calculate overhead ozone columns *at* levels:  Zcst * SUM( vmr * delta_p )
! where delta_p is between levels and vmr are at mid-levels
!-----------------------------------------------------------------------
ZCST  = (1.0E-4/RG)*( RNAVO / (1.0E-3* RMD) ) * 1.0E3 / 2.687E19  ! molec/cm2 -> DU
DO JL=KIDIA,KFDIA
  ! convert to mixing ratio
  ZVMRO3=MAX(PCEN(JL,1,IO3) / YCHEM(IO3)%RMOLMASS *RMD ,0._JPRB) 
  ! convert to DU
  ZCOLO3_DU(JL,1)  = ZCST * ZVMRO3 * ( PRSF1(JL,1) - 0._JPRB )
ENDDO

DO JLEV=2,KLEV
  DO JL=KIDIA,KFDIA
    ! convert to mixing ratio
    ZVMRO3=MAX(0.5_JPRB*(PCEN(JL,JLEV,IO3)+PCEN(JL,JLEV-1,IO3)) / YCHEM(IO3)%RMOLMASS *RMD ,0._JPRB) 
    ! convert to DU
    ZCOLO3_DU(JL,JLEV)=ZCOLO3_DU(JL,JLEV-1)+ZCST * ZVMRO3* ( PRSF1(JL,JLEV) - PRSF1(JL,JLEV-1))
  ENDDO
ENDDO


! BASCOE way to compute model altitude, first surface model level:
ZPSURF_STD=101325._JPRB ! std p at surf (Pa)
DO JL=KIDIA,KFDIA

  IF( PRS1(JL,KLEV) < ZPSURF_STD ) THEN
    ZSURF_H = 7._JPRB*LOG( ZPSURF_STD / PRS1(JL,KLEV) )
  ELSE
    ZSURF_H=0.0_JPRB
  ENDIF
  ZTHKNESS = PTP(JL,KLEV)*287./9.806*LOG(PRS1(JL,KLEV)/PRSF1(JL,KLEV))
  ZHGT_BASCOE(JL,KLEV) = ZSURF_H + 1.E-3*ZTHKNESS
ENDDO

DO JLEV=KLEV-1,1,-1
  DO JL=KIDIA,KFDIA
     ZTHKNESS=0.5*(PTP(JL,JLEV+1)+PTP(JL,JLEV))*287./9.806*&
     &                 LOG(PRSF1(JL,JLEV+1)/PRSF1(JL,JLEV))
     ZHGT_BASCOE(JL,JLEV)=ZHGT_BASCOE(JL,JLEV+1)+1E-3*ZTHKNESS
  ENDDO
ENDDO

!--------
! Find tropopause level
CALL BASCOE_TROPOPAUSE(KIDIA,KFDIA,KLON,KLEV,PTP,PRSF1,PGEOH,ZLAT,JTROPOP)

! ------ GET SAD climatology - 

IF (KSTEP /= 0_JPIM ) THEN
  ! ZAER_INFO will be used in BASCOE_GS_LIQ
  ZAER_INFO=PCEN(:,:,ISTRATAER)
ELSE
  ! ZAER_INFO will be updated in BASCOE_GS_LIQ
  ZAER_INFO=0._JPRB
ENDIF

CALL BASCOE_GS_LIQ(KSTEP,KIDIA, KFDIA, KLON, KLEV,  JTROPOP, PRSF1, ZLAT, PTP, ZAER, ZSA_SIZEDIST, ZAER_INFO)

IF (KSTEP == 0_JPIM) THEN
  ! Create 'tendency' to arrive at aerosol field
  PTENC1(:,:,ISTRATAER)=(ZAER_INFO(:,:) - PCEN(:,:,ISTRATAER))/ PTSTEP
ENDIF


! --------------------
!  Find range where PSC can be present
! --------------------

CALL BASCOE_PSC_POSSIBLE(KIDIA, KFDIA, KLON, KLEV,IJUL,PTP,PRSF1,ZLAT,&
                        & JTROPOP,LL_PSC_POSSIBLE,JTOP_PSC,JBOT_PSC) 



!2.0 loop over levels for solving chemistry
DO JK=1,KLEV
 
!2.1 Loop over lon/lat
  DO JL=KIDIA,KFDIA
     
    !VH Computation from PCSZA does not provide 
    !VH solar zenith angles beyond 90 deg!!!
    !VH 2014-06-11 - this is solved now 
    ZSZA = ACOS(PCSZA(JL))*180_JPRB/RPI

    !VH propose to take over BASCOE version (double check that it works for all (FC-)times !
    ! CALL BASCOE_ZENITH_FCT(ZLAT(JL),ZLON(JL),IJUL,IJULMAX,ZUT,ZSZA)

    IF( ZSZA >= 96._JPRB ) THEN
      ZAJVAL(:) = 0._JPRB
    ELSE
      !VH ZHGT = PGEOH(JL,JK-1)  * ZRGI *1e-3 ! height in km
      ! ZHGT = 0.5*(PGEOH(JL,JK-1) + PGEOH(JL,JK))  * ZRGI *1e-3 ! height in km
      ! 
      ZHGT = ZHGT_BASCOE(JL,JK)

      ! Set maximimum height to ~110 km altitude 
      ZHGT = MIN(ZHGT,109.9_JPRB)
      ! ZCOLO3_DU: o3 overhead column in DU, converted from kg/m2
      ! compute photolysis rates (ZAJVAL) 
      CALL BASCOE_J_INTERP( ZSZA, ZHGT  , ZCOLO3_DU(JL,JK), ZAJVAL )
    ENDIF
       
!*  Air density (molec/cm3) 
    ZDENS = 7.24291E16_JPRB*PRSF1(JL,JK)/PTP(JL,JK) 
!*  Air density mutiplied with RMD (dry air molar mass) for efficiency  
    ZAIRDM = ZDENS * RMD


!*  convert tracer concentrations from kg/kg to molec/cm3
    DO JT=1,NCHEM
!*     assure positivity for initial concentrations
      ZCVM0(JL,JT) = MAX(PCEN(JL,JK,JT) / YCHEM(JT)%RMOLMASS *ZAIRDM ,ZSMALL_VMR) 
!*     initialize final (ZCVM) and intermediate (ZCVM1) concentrations
!*     not strictly needed for kpp, but necessary to initialize tropospheric conc.
!*     in case trop. chemistry is switched off
       ZCVM(JL,JT)  = ZCVM0(JL,JT)   
    ENDDO

!*   Overwrite ECMWF H2O in troposphere as well as tropopause region
    IF (JK > JTROPOP(JL)-4) THEN
!* Overwrite only in tropopause region, where Strat chemistry is solved:
!      IF (JK < JTROPOP(JL) + 4) THEN 
      ZCVM0(JL,IH2O)=PQP(JL,JK)/ YCHEM(IH2O)%RMOLMASS * ZAIRDM
!      ENDIF
      ZCVM(JL,IH2O)=ZCVM0(JL,IH2O)
    ENDIF
  

   ! Try Only solve stratospheric chemistry from tropopause onwards?!

   !VH IF (JK < JTROPOP(JL)+4) THEN

   ! Try solve from 400hPa onwards:
   IF ( PRSF1(JL,JK) < 40000_JPRB ) THEN

!* Fixed concentrations
   ZFIX(1) = 0.209*ZDENS    ! O2 number density
   ZFIX(2) = 0.781*ZDENS    ! N2 number density


! ----------------------------------------------------------------------
!  Compute heterogeneous reaction rates (ZRHET)
! ----------------------------------------------------------------------

   CALL BASCOE_HETCONST(YDML_GCONF%YGFL,JHET_TRACER,PTP(JL,JK),PRSF1(JL,JK),ZDENS,LL_PSC_POSSIBLE(JL),JTOP_PSC(JL),JBOT_PSC(JL),JK,ZCVM0(JL,:),ZSA_SIZEDIST(JL,JK,:),ZAER(JL,JK,:),PTSTEP,ZRHET)

    ! Output Heterogeneous reaction rates (or something else which one finds interesting)
    IF (LCHEM_JOUT) THEN
      ! POUT(JL,JK,1) =  ZAJVAL(J_N2O)
      ! POUT(JL,JK,1) =  ZRHET(1)
      POUT(JL,JK,2) =  ZAJVAL(J_O3_O1D)
      POUT(JL,JK,3) =  ZRHET(3)
      POUT(JL,JK,4) =  ZRHET(8)
      POUT(JL,JK,5) =  ZRHET(9)
    ENDIF
   
   ! switch off: 
   ! ZRHET(:) = 0._JPRB
     

    !VH - Check concentrations
!     DO JT=1,NCHEM
!      IF (TRIM(YCHEM(JT)%CNAME) /= "STRATAER" .AND. TRIM(YCHEM(JT)%CNAME) /= "H2O") THEN 
!       IF ( PCEN(JL,JK,JT) > 0.1E0_JPRB ) THEN 
!          PRINT*, ' Conc very large', PCEN(JL,JK,JT) , JT,JL,JK
!          DO JT2=1,NCHEM
!             PRINT*, ' all conc:', PCEN(JL,JK,JT2), JT2
!          ENDDO
!       ENDIF
!      ENDIF
!     ENDDO

    ! Initialize concentrations to KPP (fill VAR) 
   CALL BASCOE_V0_KPP_INITIALIZE(YDML_GCONF%YGFL,ZCVM0(JL,1:NCHEM),ZVAR(1:NVAR))

    ! Initialize all kpp reaction rates... (fill ZRCONST) 
   CALL BASCOE_KPP_RATES(ZAJVAL,ZRHET, PTP(JL,JK), ZDENS, ZRCONST, ZVAR(1:NVAR))  

    ! starting value for integration time step
    ZCNTRL_P=ZCNTRL
    !VH Maybe to be switched on...    ZCNTRL_P(3) = ZHSAVE_KPP(JL,JLEV)

    !VH - Overwrite initial timestep  - not needed here
    !ZCNTRL_P(3) = MIN(PTSTEP, ZHSTART)


! ----------------------------------------------------------------------
!  Now call the chem box solver
! ----------------------------------------------------------------------
    ! Call kpp integrator... (provide 'ZVAR' and 'ZRCONST' !)
    CALL BASCOE_KPP_INTEGRATOR(0._JPRB, PTSTEP, ICNTRL,ZCNTRL_P, ISTATUS,ZSTATE,IERR,ZVAR,ZFIX,ZRCONST, ZDENS)
!- Filter error due to bad concentrations
      IF (IERR>0) THEN

        !No errors: update concentrations...
        CALL BASCOE_V0_KPP_UPDATE_CIFS_CONC(YDML_GCONF%YGFL,ZVAR(1:NVAR),ZCVM(JL,1:NCHEM))

      ELSEIF( IERR==-9) THEN
         WRITE(NULERR,'(a)') '     ZVAR below are out of range:'
         DO JT= 1, NVAR
               IF( ZVAR(JT)/ZDENS > VMR_BAD_LARGE) THEN
                 WRITE(NULERR,'(a,2(i5),a,es12.5)') '  vmr-idx ',JT,JK, ' ; reached value: ', ZVAR(JT)/ZDENS
               ENDIF
            ENDDO
         WRITE(NULERR,*) '  -> chem integrator skipped'
      ENDIF

 
  ENDIF ! Within stratosphere

!VH make sure that within troposphere and around tropopause
!VH we get the tendencies to arrive at ECMWF-H2O
!VH so impose initial and final concentration fields.
!    IF (JK > JTROPOP(JL)-8) THEN
!Test for lower altitude wrt H2O fix
    IF (JK > JTROPOP(JL)-4) THEN
      ZCVM0(JL,IH2O)=PCEN(JL,JK,IH2O) / YCHEM(IH2O)%RMOLMASS *ZAIRDM

!* Nudge towards ECMWF-H2O, but don't enforce it...
      ZH2O_ECMWF=PQP(JL,JK)/ YCHEM(IH2O)%RMOLMASS * ZAIRDM
      IF (JK < JTROPOP(JL)+4) THEN
        ! 3 hour decay time near tropopause
        ZCVM(JL,IH2O) = ZCVM0(JL,IH2O)+(1._JPRB-EXP(-PTSTEP/(10800._JPRB)))*(ZH2O_ECMWF-ZCVM0(JL,IH2O))
      ELSE
        ! 1 day decay time in toposphere
        ZCVM(JL,IH2O) = ZCVM0(JL,IH2O)+(1._JPRB-EXP(-PTSTEP/(86400._JPRB)))*(ZH2O_ECMWF-ZCVM0(JL,IH2O))
      ENDIF
!      IF (JK < JTROPOP(JL)+4 ) THEN 
!        ZCVM(JL,IH2O)=PQP(JL,JK)/ YCHEM(IH2O)%RMOLMASS * ZAIRDM
!*Overwrite only in tropopause region, where Strat chemistry is solved:
!        ZCVM(JL,IH2O)=PQP(JL,JK)/ YCHEM(IH2O)%RMOLMASS * ZAIRDM
!      ELSE
!* Elsewhere (in troposphere) let H2O decay with 2-day decay rate...
!        ZCVM(JL,IH2O)=ZCVM0(JL,IH2O)*EXP( -5.787E-6_JPRB*PTSTEP )
!      ENDIF
    ENDIF




  ENDDO ! loop over JL

!4.0 Compute sedimentation in stratosphere... (Here? Or before chemistry?)
  CALL BASCOE_PSC_PARAM(YDML_GCONF%YGFL,KIDIA,KFDIA,KLON,JPSC_TRACER,PTSTEP,JTROPOP,JK,PTP(:,JK),PRSF1(:,JK),ZCVM(:,1:NCHEM))

!4.5 Apply extremely simple wet dep, in case one wants to run C-IFS (BASCOE)
!    as similar as possible as BASCOE
!  CALL BASCOE_WETDEP( KIDIA, KFDIA, KLON,PTSTEP, PRSF1(:,JK), ZCVM(:,1:NCHEM))



!5.0 convert concentration tendencies to mass mixing ratio
   DO JL=KIDIA,KFDIA
!*  Air density (molec/cm3) 
     ZDENS = 7.24291E16_JPRB*PRSF1(JL,JK)/PTP(JL,JK) 
!*  Air density mutiplied with RMD (dry air molar mass) for efficiency  
     ZAIRDM = ZDENS * RMD
     DO JT=1,NCHEM 
       IF (TRIM(YCHEM(JT)%CNAME) /= "STRATAER") THEN 
         PTENC1(JL,JK,JT) =   (ZCVM(JL,JT)-ZCVM0(JL,JT)) * YCHEM(JT)%RMOLMASS /(ZAIRDM*PTSTEP)
       ELSE
       !VH   PTENC1(JL,JK,JT) = 0.0_JPRB        
       ENDIF  
     ENDDO
   ENDDO

    !VH - Check updated
!   DO JL=KIDIA,KFDIA
!!*  Air density (molec/cm3) 
!     ZDENS = 7.24291e16_JPRB*PRSF1(JL,JK)/PTP(JL,JK) 
!!*  Air density mutiplied with RMD (dry air molar mass) for efficiency  
!     ZAIRDM = ZDENS * RMD
!     DO JT=1,NCHEM
!       IF (TRIM(YCHEM(JT)%CNAME) /= "STRATAER" .AND. TRIM(YCHEM(JT)%CNAME) /= "H2O") THEN 
!       IF ( ZCVM(JL,JT)*YCHEM(JT)%RMOLMASS / ZAIRDM > 0.1E0_JPRB ) THEN 
!          PRINT*, ' Updated conc very large', ZCVM(JL,JT)*YCHEM(JT)%RMOLMASS / ZAIRDM , JT,JL,JK
!          DO JT2=1,NCHEM
!             PRINT*, ' all conc2:', ZCVM(JL,JT2)*YCHEM(JT2)%RMOLMASS / ZAIRDM , JT2
!          ENDDO
!       ENDIF
!       ENDIF
!     ENDDO
!   ENDDO


ENDDO ! loop over levels

! 
! Very simple boundary conditions at surface for a list of BASCOE species - 
! Check this when introducing emissions!
 DO JK=1,NBC
  JBC    = BASCOE_BC(JK)
  ! convert to mass ratio [kg/kg]
  ZBCVAL = BASCOE_BCVAL(JK)* YCHEM(JBC)%RMOLMASS / RMD 
  DO JL=KIDIA,KFDIA
    ZTENBC(JL) = ZBCVAL - PCEN(JL,KLEV,JBC)
    PTENC1(JL,KLEV,JBC) =  ZTENBC(JL)  / PTSTEP
    ! store this special LBC budget contribution in POUT(:,x,x) 
    POUT(JL,JK+1,1)=PTSTEP *PTENC1(JL,KLEV,JBC)*PDELP(JL,KLEV) / RG 
  ENDDO
ENDDO

! Boundary condition for CH4:
! CALL TM5_BOUNDARY_CH4(KIDIA,KFDIA,KLON,IMONTH,IYEAR,ICH4,PGELAT,PCEN(:,KLEV,ICH4),ZTENBC)
! DO JL=KIDIA,KFDIA
!   ! Simple, direct tendency
!   PTENC1(JL,KLEV,ICH4) =  ZTENBC(JL)  / PTSTEP
!   ! store this special LBC CH4 budget contribution  POUT(:,1,1) 
!   POUT(JL,1,1)=PTSTEP *PTENC1(JL,KLEV,ICH4)*PDELP(JL,KLEV) / RG 
! ENDDO



END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_BASCOE',1,ZHOOK_HANDLE )
END SUBROUTINE CHEM_BASCOE





