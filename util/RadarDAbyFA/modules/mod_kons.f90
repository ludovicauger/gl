      MODULE mod_kons
!
      use glkind, only  : jpim, jprb
      use mod_nml, only : sitref, sitrefe, sipref, sitstep, vcweight

      implicit none

      save

INTEGER, PARAMETER :: jprm = KIND(1.0)

real(kind=jprb), parameter :: missing=-999.0_jprb
 
!*    Common of physical constants
!     You will find the meanings in the annex 1 of the documentation

! A1.0 Fundamental constants
! * RPI          : number Pi
! * RCLUM        : light velocity
! * RHPLA        : Planck constant
! * RKBOL        : Bolzmann constant
! * RNAVO        : Avogadro number
REAL(KIND=JPRB) :: RPI, zr2d, zd2r
REAL(KIND=JPRB) :: RCLUM
REAL(KIND=JPRB) :: RHPLA
REAL(KIND=JPRB) :: RKBOL
REAL(KIND=JPRB) :: RNAVO

! A1.1 Astronomical constants
! * RDAY         : duration of the solar day
! * REA          : astronomical unit (mean distance Earth-sun)
! * REPSM        : polar axis tilting angle
! * RSIYEA       : duration of the sideral year
! * RSIDAY       : duration of the sideral day
! * ROMEGA       : angular velocity of the Earth rotation
REAL(KIND=JPRB) :: RDAY
REAL(KIND=JPRB) :: REA
REAL(KIND=JPRB) :: REPSM
REAL(KIND=JPRB) :: RSIYEA
REAL(KIND=JPRB) :: RSIDAY
REAL(KIND=JPRB) :: ROMEGA

! A1.2 Geoide
! * RA           : Earth radius
! * RG           : gravity constant
! * R1SA         : 1/RA
! * REFF         : 4./3.*RA effective earth radius for radiowave propagation
REAL(KIND=JPRB) :: RA
REAL(KIND=JPRB) :: RG
REAL(KIND=JPRB) :: R1SA
REAL(KIND=JPRB) :: REFF

! A1.3 Radiation
! * RSIGMA       : Stefan-Bolzman constant
! * RI0          : solar constant
REAL(KIND=JPRB) :: RSIGMA
REAL(KIND=JPRB) :: RI0

! A1.4 Thermodynamic gas phase
! * R            : perfect gas constant
! * RMD          : dry air molar mass
! * RMV          : vapour water molar mass
! * RMO3         : ozone molar mass
! * RD           : R_dry (dry air constant)
! * RV           : R_vap (vapour water constant)
! * RCPD         : Cp_dry (dry air calorific capacity at constant pressure)
! * RCPV         : Cp_vap (vapour calorific capacity at constant pressure)
! * RCVD         : Cv_dry (dry air calorific capacity at constant volume)
! * RCVV         : Cv_vap (vapour calorific capacity at constant volume)
! * RKAPPA       : Kappa = R_dry/Cp_dry
! * RETV         : R_vap/R_dry - 1
! * RMCO2        : CO2 (carbon dioxyde) molar mass
! * RMCH4        : CH4 (methane) molar mass
! * RMN2O        : N2O molar mass
! * RMSF6        : SF6 molar mass
! * RMRA         : ??? molar mass
! * RMCO         : CO (carbon monoxyde) molar mass
! * RMHCHO       : HCHO molar mass
! * RMNO2        : NO2 (nitrogen dioxyde) molar mass
! * RMSO2        : SO2 (sulfur dioxyde) molar mass
! * RMSO4        : SO4 (sulphate) molar mass
REAL(KIND=JPRB) :: R
REAL(KIND=JPRB) :: RMD
REAL(KIND=JPRB) :: RMV
REAL(KIND=JPRB) :: RMO3
REAL(KIND=JPRB) :: RD
REAL(KIND=JPRB) :: RV
REAL(KIND=JPRB) :: RCPD
REAL(KIND=JPRB) :: RCPV
REAL(KIND=JPRB) :: RCVD
REAL(KIND=JPRB) :: RCVV
REAL(KIND=JPRB) :: RKAPPA
REAL(KIND=JPRB) :: RETV
REAL(KIND=JPRB) :: RMCO2
REAL(KIND=JPRB) :: RMCH4
REAL(KIND=JPRB) :: RMN2O
REAL(KIND=JPRB) :: RMSF6
REAL(KIND=JPRB) :: RMRA
REAL(KIND=JPRB) :: RMCO
REAL(KIND=JPRB) :: RMHCHO
REAL(KIND=JPRB) :: RMNO2
REAL(KIND=JPRB) :: RMSO2
REAL(KIND=JPRB) :: RMSO4

! A1.5,6 Thermodynamic liquid,solid phases
! * RCW          : Cw (calorific capacity of liquid water)
! * RCS          : Cs (calorific capacity of solid water)
REAL(KIND=JPRB) :: RCW
REAL(KIND=JPRB) :: RCS

! A1.7 Thermodynamic transition of phase
! * RATM         : pre_n = "normal" pressure
! * RTT          : Tt = temperature of water fusion at "pre_n"
! * RLVTT        : RLvTt = vaporisation latent heat at T=Tt
! * RLSTT        : RLsTt = sublimation latent heat at T=Tt
! * RLVZER       : RLv0 = vaporisation latent heat at T=0K
! * RLSZER       : RLs0 = sublimation latent heat at T=0K
! * RLMLT        : RLMlt = melting latent heat at T=Tt
! * RDT          : Tt - Tx(ew-ei)
REAL(KIND=JPRB) :: RATM
REAL(KIND=JPRB) :: RTT
REAL(KIND=JPRB) :: RLVTT
REAL(KIND=JPRB) :: RLSTT
REAL(KIND=JPRB) :: RLVZER
REAL(KIND=JPRB) :: RLSZER
REAL(KIND=JPRB) :: RLMLT
REAL(KIND=JPRB) :: RDT

! A1.8 Curve of saturation
! * RESTT        : es(Tt) = saturation vapour tension at T=Tt
! * RGAMW        : Rgamw = (Cw-Cp_vap)/R_vap
! * RBETW        : Rbetw = RLvTt/R_vap + Rgamw*Tt
! * RALPW        : Ralpw = log(es(Tt)) + Rbetw/Tt + Rgamw*log(Tt)
! * RGAMS        : Rgams = (Cs-Cp_vap)/R_vap
! * RBETS        : Rbets = RLsTt/R_vap + Rgams*Tt
! * RALPS        : Ralps = log(es(Tt)) + Rbets/Tt + Rgams*log(Tt)
! * RALPD        : Ralpd = Ralps - Ralpw
! * RBETD        : Rbetd = Rbets - Rbetw
! * RGAMD        : Rgamd = Rgams - Rgamw
REAL(KIND=JPRB) :: RESTT
REAL(KIND=JPRB) :: RGAMW
REAL(KIND=JPRB) :: RBETW
REAL(KIND=JPRB) :: RALPW
REAL(KIND=JPRB) :: RGAMS
REAL(KIND=JPRB) :: RBETS
REAL(KIND=JPRB) :: RALPS
REAL(KIND=JPRB) :: RALPD
REAL(KIND=JPRB) :: RBETD
REAL(KIND=JPRB) :: RGAMD

!     ------------------------------------------------------------------
!*     *YOETHF* DERIVED CONSTANTS SPECIFIC TO ECMWF THERMODYNAMICS
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: R2ES
REAL(KIND=JPRB) :: R3LES
REAL(KIND=JPRB) :: R3IES
REAL(KIND=JPRB) :: R4LES
REAL(KIND=JPRB) :: R4IES
REAL(KIND=JPRB) :: R5LES
REAL(KIND=JPRB) :: R5IES
REAL(KIND=JPRB) :: RVTMP2
REAL(KIND=JPRB) :: RHOH2O
REAL(KIND=JPRB) :: R5ALVCP
REAL(KIND=JPRB) :: R5ALSCP
REAL(KIND=JPRB) :: RALVDCP
REAL(KIND=JPRB) :: RALSDCP
REAL(KIND=JPRB) :: RALFDCP
REAL(KIND=JPRB) :: RTWAT
REAL(KIND=JPRB) :: RTBER
REAL(KIND=JPRB) :: RTBERCU
REAL(KIND=JPRB) :: RTICE
REAL(KIND=JPRB) :: RTICECU
REAL(KIND=JPRB) :: RTWAT_RTICE_R
REAL(KIND=JPRB) :: RTWAT_RTICECU_R
REAL(KIND=JPRB) :: RKOOP1
REAL(KIND=JPRB) :: RKOOP2

!     J.-J. MORCRETTE                   91/07/14  ADAPTED TO I.F.S.

!      NAME     TYPE      PURPOSE
!      ----     ----      -------

!     *R__ES*   REAL      *CONSTANTS USED FOR COMPUTATION OF SATURATION
!                         MIXING RATIO OVER LIQUID WATER(*R_LES*) OR
!                         ICE(*R_IES*).
!     *RVTMP2*  REAL      *RVTMP2=RCPV/RCPD-1.
!     *RHOH2O*  REAL      *DENSITY OF LIQUID WATER.   (RATM/100.)
!     *R5ALVCP* REAL      *R5LES*RLVTT/RCPD
!     *R5ALSCP* REAL      *R5IES*RLSTT/RCPD
!     *RALVDCP* REAL      *RLVTT/RCPD
!     *RALSDCP* REAL      *RLSTT/RCPD
!     *RALFDCP* REAL      *RLMLT/RCPD
!     *RTWAT*   REAL      *RTWAT=RTT
!     *RTBER*   REAL      *RTBER=RTT-0.05
!     *RTBERCU  REAL      *RTBERCU=RTT-5.0
!     *RTICE*   REAL      *RTICE=RTT-0.1
!     *RTICECU* REAL      *RTICECU=RTT-23.0
!     *RKOOP?   REAL      *CONSTANTS TO DESCRIBE KOOP FORM FOR NUCLEATION
!     *RTWAT_RTICE_R*   REAL      *RTWAT_RTICE_R=1./(RTWAT-RTICE)
!     *RTWAT_RTICECU_R* REAL      *RTWAT_RTICECU_R=1./(RTWAT-RTICECU)

! GEOPOTENTIAL CALCULATIONS

REAL(KIND=JPRB) :: RHYDR0
REAL(KIND=JPRB) :: TOPPRES
INTEGER(KIND=JPIM) :: NDLNPR
LOGICAL :: LAPRXPK, LQLACTIVE, ICELACTIVE, RAINLACTIVE, SNOWLACTIVE, GRAUPELLACTIVE

! DYNAMICS (GF) 
real(kind=JPRB) :: GDRY
real(kind=JPRB) :: KAPPAV

real(kind=JPRB) :: ssitr, ssitre
real(kind=JPRB) :: ssipr
real(kind=JPRB) :: ttstep
real(kind=JPRB) :: weight

real(kind=JPRB) :: hscale, hscale2
real(kind=JPRB) :: n2
real(kind=JPRB) :: c2
real(kind=JPRB) :: na2

      CONTAINS

      subroutine DefineKons(iout)

      implicit none

      integer(kind=jpim), optional, intent(in) :: iout 
      real(kind=jprb), parameter :: RCORIOI=1.0_jprb, RPLRADI=1.0_jprb
      logical, parameter         :: LAQUA=.FALSE.
      logical :: LPRINT=.FALSE.

if ( present(iout) ) LPRINT=.TRUE.

!      -----------------------------------------------------------------

!*       1.    DEFINE FUNDAMENTAL CONSTANTS.
!              -----------------------------

RPI=2.0_JPRB*ASIN(1.0_JPRB)
zr2d=180.0_JPRB/RPI
zd2r=1.0_JPRB/zr2d 
RCLUM=299792458._JPRB
RHPLA=6.6260755E-34_JPRB
RKBOL=1.380658E-23_JPRB
RNAVO=6.0221367E+23_JPRB

!     ------------------------------------------------------------------

!*       2.    DEFINE ASTRONOMICAL CONSTANTS.
!              ------------------------------

RDAY=86400._JPRB*RCORIOI
REA=149597870000._JPRB
IF( LAQUA ) THEN
  ! aqua-planet special, obliquity == 0.0
  REPSM=0.0_JPRB
ELSE
  REPSM=0.409093_JPRB
ENDIF

RSIYEA=365.25_JPRB*RDAY*2.0_JPRB*RPI/6.283076_JPRB
RSIDAY=RDAY/(1.0_JPRB+RDAY/RSIYEA)
ROMEGA=2.0_JPRB*RPI/RSIDAY

!     ------------------------------------------------------------------

!*       3.    DEFINE GEOIDE.
!              --------------

RA=6371229._JPRB*RPLRADI
IF( LAQUA ) THEN
  RG=9.79764_JPRB
! intercomparison RA=6371000.
ELSE
  RG=9.80665_JPRB
ENDIF
R1SA=REAL(1.0_JPRB/REAL(RA,KIND(1.0_JPRB)),KIND(R1SA))
REFF=4.0_jprb*RA/3.0_jprb

!     ------------------------------------------------------------------

!*       4.    DEFINE RADIATION CONSTANTS.
!              ---------------------------

RSIGMA=2.0_JPRB * RPI**5 * RKBOL**4 /(15._JPRB* RCLUM**2 * RHPLA**3)
IF( LAQUA ) THEN
  RI0=1365._JPRB
ELSE
!  RI0=1370._JPRB ! pre-CY35R3 value
  RI0=1366._JPRB
ENDIF

!     ------------------------------------------------------------------

!*       5.    DEFINE THERMODYNAMIC CONSTANTS, GAS PHASE.
!              ------------------------------------------

R=RNAVO*RKBOL
RMD=28.9644_JPRB
RMV=18.0153_JPRB
RMO3=47.9942_JPRB
RD=1000._JPRB*R/RMD
RV=1000._JPRB*R/RMV
RCPD=3.5_JPRB*RD
RCVD=RCPD-RD
RCPV=4._JPRB *RV
RCVV=RCPV-RV
RKAPPA=RD/RCPD
RETV=RV/RD-1.0_JPRB

RMCO2=44.0095_JPRB
RMCH4=16.04_JPRB
RMN2O=44.013_JPRB
RMSF6=146.05_JPRB
RMRA=222._JPRB
RMCO=28.01_JPRB
RMHCHO=30.03_JPRB
RMNO2=46.01_JPRB
RMSO2=64.056_JPRB
RMSO4=96.052_JPRB
!     ------------------------------------------------------------------

!*       6.    DEFINE THERMODYNAMIC CONSTANTS, LIQUID PHASE.
!              ---------------------------------------------

RCW=4218._JPRB

!     ------------------------------------------------------------------

!*       7.    DEFINE THERMODYNAMIC CONSTANTS, SOLID PHASE.
!              --------------------------------------------

RCS=2106._JPRB

!     ------------------------------------------------------------------

!*       8.    DEFINE THERMODYNAMIC CONSTANTS, TRANSITION OF PHASE.
!              ----------------------------------------------------

RTT=273.16_JPRB
RDT=11.82_JPRB
RLVTT=2.5008E+6_JPRB
RLSTT=2.8345E+6_JPRB
RLVZER=RLVTT+RTT*(RCW-RCPV)
RLSZER=RLSTT+RTT*(RCS-RCPV)
RLMLT=RLSTT-RLVTT
RATM=100000._JPRB

!     ------------------------------------------------------------------

!*       9.    SATURATED VAPOUR PRESSURE.
!              --------------------------

RESTT=611.14_JPRB
RGAMW=(RCW-RCPV)/RV
RBETW=RLVTT/RV+RGAMW*RTT
RALPW=LOG(RESTT)+RBETW/RTT+RGAMW*LOG(RTT)
RGAMS=(RCS-RCPV)/RV
RBETS=RLSTT/RV+RGAMS*RTT
RALPS=LOG(RESTT)+RBETS/RTT+RGAMS*LOG(RTT)
RGAMD=RGAMS-RGAMW
RBETD=RBETS-RBETW
RALPD=RALPS-RALPW

!     ------------------------------------------------------------------
!*
!
!
GDRY=RCPD/RCVD
KAPPAV=RKAPPA * GDRY

ssitr=sitref
ssitre=sitrefe

ssipr=sipref
ttstep=sitstep
weight=vcweight

hscale=RD * ssitr / RG
n2=RG / hscale
c2=RD * ssitr * GDRY 
hscale2=RD * ssitre / RG
na2=RG /hscale2 

!*      10.    PRINTS

IF (LPRINT) THEN
  WRITE(iout,'(''0*** Constants of the ICM   ***'')')
  WRITE(iout,'('' *** Fundamental constants ***'')')
  WRITE(iout,'(''           PI = '',E13.7,'' -'')')RPI
  WRITE(iout,'(''            c = '',E13.7,''m s-1'')')RCLUM
  WRITE(iout,'(''            h = '',E13.7,''J s'')')RHPLA
  WRITE(iout,'(''            K = '',E13.7,''J K-1'')')RKBOL
  WRITE(iout,'(''            N = '',E13.7,''mol-1'')')RNAVO
  WRITE(iout,'('' *** Astronomical constants ***'')')
  WRITE(iout,'(''          day = '',E13.7,'' s'')')RDAY
  WRITE(iout,'('' half g. axis = '',E13.7,'' m'')')REA
  WRITE(iout,'('' mean anomaly = '',E13.7,'' -'')')REPSM
  WRITE(iout,'('' sideral year = '',E13.7,'' s'')')RSIYEA
  WRITE(iout,'(''  sideral day = '',E13.7,'' s'')')RSIDAY
  WRITE(iout,'(''        omega = '',E13.7,'' s-1'')')ROMEGA
!  WRITE(iout,'('' The initial date of the run is :'')')
!  WRITE(iout,'(1X,I8,1X,I5,5X,I4,1X,I2,1X,I2)')IDAT,ISSS,IA,IM,ID
!  WRITE(iout,'('' The Julian date is : '',F11.2)') ZJU
!  WRITE(iout,'('' Time of the model  : '',F15.2,'' s'')')ZTI
!  WRITE(iout,'('' Distance Earth-Sun : '',E13.7,'' m'')')ZRS
!  WRITE(iout,'('' Relative Dist. E-S : '',E13.7,'' m'')')ZRSREL
!  WRITE(iout,'('' Declination        : '',F12.5)') ZDE
!  WRITE(iout,'('' Eq. of time        : '',F12.5,'' s'')')ZET
  WRITE(iout,'('' ***         Geoide         ***'')')
  WRITE(iout,'(''      Gravity = '',E13.7,'' m s-2'')')RG
  WRITE(iout,'('' Earth radius = '',E13.7,'' m'')')RA
  WRITE(iout,'('' Inverse E.R. = '',E13.7,'' m'')')R1SA
  WRITE(iout,'('' Effective E.R. for radiowave propag. = '',E13.7,'' m'')')REFF
  WRITE(iout,'('' ***        Radiation       ***'')')
  WRITE(iout,'('' Stefan-Bol.  = '',E13.7,'' W m-2 K-4'')')  RSIGMA
  WRITE(iout,'('' Solar const. = '',E13.7,'' W m-2'')')RI0
  WRITE(iout,'('' *** Thermodynamic, gas     ***'')')
  WRITE(iout,'('' Perfect gas  = '',e13.7)') R
  WRITE(iout,'('' Dry air mass = '',e13.7)') RMD
  WRITE(iout,'('' Vapour  mass = '',e13.7)') RMV
  WRITE(iout,'('' Ozone   mass = '',e13.7)') RMO3
  WRITE(iout,'('' Dry air cst. = '',e13.7)') RD
  WRITE(iout,'('' Vapour  cst. = '',e13.7)') RV
  WRITE(iout,'(''         Cpd  = '',e13.7)') RCPD
  WRITE(iout,'(''         Cvd  = '',e13.7)') RCVD
  WRITE(iout,'(''         Cpv  = '',e13.7)') RCPV
  WRITE(iout,'(''         Cvv  = '',e13.7)') RCVV
  WRITE(iout,'(''      Rd/Cpd  = '',e13.7)') RKAPPA
  WRITE(iout,'(''     Rv/Rd-1  = '',e13.7)') RETV
  WRITE(iout,'('' *** Thermodynamic, liquid  ***'')')
  WRITE(iout,'(''         Cw   = '',E13.7)') RCW
  WRITE(iout,'('' *** thermodynamic, solid   ***'')')
  WRITE(iout,'(''         Cs   = '',E13.7)') RCS
  WRITE(iout,'('' *** Thermodynamic, trans.  ***'')')
  WRITE(iout,'('' Fusion point  = '',E13.7)') RTT
  WRITE(iout,'('' RTT-Tx(ew-ei) = '',E13.7)') RDT
  WRITE(iout,'(''        RLvTt  = '',E13.7)') RLVTT
  WRITE(iout,'(''        RLsTt  = '',E13.7)') RLSTT
  WRITE(iout,'(''        RLv0   = '',E13.7)') RLVZER
  WRITE(iout,'(''        RLs0   = '',E13.7)') RLSZER
  WRITE(iout,'(''        RLMlt  = '',E13.7)') RLMLT
  WRITE(iout,'('' Normal press. = '',E13.7)') RATM
!  WRITE(iout,'('' Latent heat :  '')')
!  WRITE(iout,'(10(1X,E10.4))') (10._JPRB*J,J=-4,4)
!  WRITE(iout,'(10(1X,E10.4))') (RLV(RTT+10._JPRB*J),J=-4,4)
!  WRITE(iout,'(10(1X,E10.4))') (RLS(RTT+10._JPRB*J),J=-4,4)
  WRITE(iout,'('' *** Thermodynamic, satur.  ***'')')
  WRITE(iout,'('' Fusion point = '',E13.7)') RTT
  WRITE(iout,'(''      es(Tt)  = '',e13.7)') RESTT
!  WRITE(iout,'('' es(T) :  '')')
!  WRITE(iout,'(10(1X,E10.4))') (10._JPRB*J,J=-4,4)
!  WRITE(iout,'(10(1X,E10.4))') (ESW(RTT+10._JPRB*J),J=-4,4)
!  WRITE(iout,'(10(1X,E10.4))') (ESS(RTT+10._JPRB*J),J=-4,4)
!  WRITE(iout,'(10(1X,E10.4))') (ES (RTT+10._JPRB*J),J=-4,4)
  WRITE(iout,'('' *** GF, Dynamics     ***'')')
  WRITE(iout,'(''      GDRY    = '',E13.7)') GDRY 
  WRITE(iout,'(''      KAPPAV  = '',E13.7)') KAPPAV 
  WRITE(iout,'(''      SSITR   = '',E13.7)') ssitr 
  WRITE(iout,'(''      SSITRe  = '',E13.7)') ssitre
  WRITE(iout,'(''      SSIPR   = '',E13.7)') ssipr 
  WRITE(iout,'(''      TTSTEP  = '',E13.7)') ttstep 
  WRITE(iout,'(''      HSCALE  = '',E13.7)') hscale 
  WRITE(iout,'(''      HSCALE2 = '',E13.7)') hscale2
  WRITE(iout,'(''      N2      = '',E13.7)') n2 
  WRITE(iout,'(''      Na2     = '',E13.7)') na2 
  WRITE(iout,'(''w scalefactor = '',E13.7)') RD*SSITR/RG/TTSTEP
  WRITE(iout,'(''w scalefac(ac)= '',E13.7)') RD*ssitre/RG/TTSTEP
  WRITE(iout,'(''  VCweight    = '',E13.7)') weight
ENDIF

!     ------------------------------------------------------------------


!**** *SUPHEC - INITIALISES PHYSICAL CONSTANTS OF UNCERTAIN VALUE.
!               WITHIN THE E.C.M.W.F. PHYSICS PACKAGE

!     PURPOSE.
!     --------

!          THIS ROUTINE SETS THE VALUES FOR THE PHYSICAL CONSTANTS USED
!     IN THE PARAMETERIZATION ROUTINES WHENEVER THESE VALUES ARE NOT
!     KNOWN WELL ENOUGH TO FORBID ANY TUNING OR WHENEVER THEY ARE
!     SUBJECT TO AN ARBITRARY CHOICE OF THE MODELLER. THESE CONSTANTS
!     ARE DISTRIBUTED IN COMMON DECKS *YOEXXXX* WHERE XXXX CORRESPONDS
!     TO THE INDIVIDUAL PHYSICAL PARAMETRIZATION

!**   INTERFACE.
!     ----------

!          *SUPHEC* IS CALLED FROM *SUPHY*

!     METHOD.
!     -------

!          NONE.

!     EXTERNALS.
!     ----------

!          *SUECRAD*, *SUCUMF*, *SUCUMF2*,*SUVDFS*, *SUSURF*
!          *SUECRAD15*, *SUCLOP15*
!          *SUGWD*, *SUGWWMS*, *SUCLD*, *SUCOND*, *SUPHLI*, *SUMETHOX*
!          *SU_AERW*

!     REFERENCE.
!     ----------

!          SEE PHYSICAL ROUTINES FOR AN EXACT DEFINITION OF THE
!     CONSTANTS.

!     AUTHOR.
!     -------
!          J.-J. MORCRETTE  E.C.M.W.F.    91/06/15  ADAPTATION TO I.F.S.

!     MODIFICATIONS
!     -------------
!          MAY 1997 : M. Deque  - Frozen FMR
!          APRIL 1998: C. JAKOB - ADD METHANE OXIDATION
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Viterbo     24-May-2004 surf library
!        P.Viterbo     03-Dec-2004 Include user-defined RTHRFRTI
!        M.Ko"hler     03-Dec-2004 cp,moist=cp,dry
!        P.Viterbo     10-Jun-2005 Externalise surf
!        R. El Khatib & J-F Estrade  20-Jan-2005 Default PRSUN for FMR15
!        D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!        P. Lopez      21-Aug-2006 Added call to SUCUMF2 
!                                 (new linearized convec)
!        JJMorcrette   20060525    MODIS albedo
!        G. Balsamo    20070115    New Hydrology 
!                                 (Van Genuchten + Orog. runoff)
!        G. Balsamo    20080407    Lake model (FLAKE)
!        P. Bechtold   04-Oct-2008 Added call to SUGWWMS
!        G. Balsamo    20081013    Switch for snow liquid water
!        R. El Khatib  05-Aug-2009 protect call to su_aerw
!     ------------------------------------------------------------------


!*         0.2    DEFINING DERIVED CONSTANTS FROM UNIVERSAL CONSTANTS
!                 ---------------------------------------------------

!RVTMP2=RCPV/RCPD-1.0_JPRB   !use cp,moist
RVTMP2=0.0_JPRB              !neglect cp,moist
RHOH2O=RATM/100._JPRB
R2ES=611.21_JPRB*RD/RV
R3LES=17.502_JPRB
R3IES=22.587_JPRB
R4LES=32.19_JPRB
R4IES=-0.7_JPRB
R5LES=R3LES*(RTT-R4LES)
R5IES=R3IES*(RTT-R4IES)
R5ALVCP=R5LES*RLVTT/RCPD
R5ALSCP=R5IES*RLSTT/RCPD
RALVDCP=RLVTT/RCPD
RALSDCP=RLSTT/RCPD
RALFDCP=RLMLT/RCPD
RTWAT=RTT
RTBER=RTT-5._JPRB
RTBERCU=RTT-5.0_JPRB
RTICE=RTT-23._JPRB
RTICECU=RTT-23._JPRB
RTWAT_RTICE_R=1.0_JPRB/(RTWAT-RTICE)
RTWAT_RTICECU_R=1.0_JPRB/(RTWAT-RTICECU)
RKOOP1=2.583_JPRB
RKOOP2=0.48116E-2_JPRB

! GEOPOTENTIAL CALCULATION RELATED VARs
! hydro calculations

NDLNPR=0

RHYDR0=1.0_JPRB
TOPPRES=0.1_JPRB

!
LAPRXPK=.FALSE.
LQLACTIVE=.FALSE.
ICELACTIVE=.FALSE.
RAINLACTIVE=.FALSE.
SNOWLACTIVE=.FALSE.
GRAUPELLACTIVE=.FALSE.

IF ( LPRINT ) THEN
  WRITE(iout,*) 'NDLNPR ',NDLNPR
  WRITE(iout,*) 'RHYDR0 ',RHYDR0
  WRITE(iout,*) 'TOPPRES ',TOPPRES
  WRITE(iout,*) 'LAPRXPK ',LAPRXPK
  WRITE(iout,*) 'LQLACTIVE ICELACTIVE RAINLACTIVE SNOWLACTIVE GRAUPELLACTIVE ',LQLACTIVE,ICELACTIVE,RAINLACTIVE,SNOWLACTIVE,GRAUPELLACTIVE
ENDIF

      end subroutine DefineKons 
 
      END MODULE mod_kons
