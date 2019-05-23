SUBROUTINE HLRADIA ( khor    , klev    , kstart  , kstop   , &
     &               kaer    , phybf   , phybh   , psa     ,           &
     &               pscos   , pemsurf , palbedd , palbedp ,           &
     &               pfrland , ptsk    , pt      , pq      , pclq    , &
     &               pcice   , pf      , ph      , pdpf    , ptotcov , &
     &               rh      , paer    , iatop   , iabot   ,           &
     &               icldbot , zaer2   , iatop2  , iabot2  ,           &
     &               icldtop , zaer3   , iatop3  , iabot3  ,           &
     &               zaero2d , ldstat  ,                               &
     &               PREFL, PREFI, PREFG, PREFS, PREFR,                &
!    -- INPUT/OUTPUT --
     &               pstrad  , pstdrad , pstclo  , pstdclo ,           &
! in HARMONIE, output only, not input/output:
     &               pslwdn  ,                                         & 
! output available only in HIRLAM:
     &               psser   ,                                         &
!    -- OUTPUT --
     &               psswdf  , psswdn  , pslwnet , psswnet ,           &
     &               psswcle , pslwcle ,                               &
     &               ptswdn  , ptlwnet , ptswnet ,                     &
     &               plwnet  , pswnet  , pdtdt )

!     Purpose:
!     --------
!     *HLRADIA* : HIRLAM's radiation scheme with one SW and
!                 one LW spectral band.
!                 1)   compute temperature tendencies "pdtdt(jl,jk)"
!                      due to radiative processes (in K/s).
!                 2)   compute radiative fluxes at
!                      model half levels ( W/m2 ) including sfc and TOA
!     Interface:
!     ----------
!     variable         type         content
!     ========         ====         =======
!     khor             input        Number of horizontal grid points pro-
!                                   cessed at a time.
!     klev             input        Number of vertical levels
!     kstart           input        Starting index for horizontal loops
!     kstop            input        Ending index for horizontal loops
!     kaer             input        Number of aerosol types, harcoded kaer=6
!     ldstat           input        Logical switch for statistics.
!     phybf            input        Hybrid levels (full)
!     phybh            input        Hybrid levels (half)
!     pfrland          input        Fraction of land in grid square
!     palbedd          input        Grid-square diffuse albedo without solar
!                                   height correction 
!     palbedp          input        Direct SW albedo
!     pemsurf          input        Grid-square surface emissivity
!     ptsk             input        Grid-square averaged sfc temp (K)
!     pt               input        Layer temperature (K)
!     pq               input        Layer specific humidity (kg/kg)
!     pclq             input        Layer specific cloud water (liquid).(kg/kg)
!     pcice            input        Layer specific cloud ice.(kg/kg)
!     pf               input        Pressure (Pa) at model full levels.
!     ph               input        Pressure (pa) at model half levels.
!     pdpf             input        Pressure difference between model
!                                   half levels.
!     ptotcov          input        Fractional cloud cover for each
!                                   model layer
!     psa              input        Solar radiative flux on top of the atmosphere
!                                   as a funtion of day of the year (Wm-2)
!     pscos            input        Cosine of solar zenith angle.
!     rh               input        Relative humidity at model levels.
!     paer  HIRLAM     input        Aerosol load [kg/m^2] as a function 
!                                   of model level and the 10 GADS aerosol types
!           HARMONIE   input        Aerosol optical depth [dim.less] at model 
!                                   level for the 6 IFS aerosol types
!     IABOT        INPUT       Bottom level of aerosol layer.
!     IATOP        INPUT       Top level of aerosol layer.
!     IABOT2       INPUT       Bottom level of aerosol layer below cloud,
!     IATOP2       INPUT       Top level of aerosol layer below cloud,
!     IABOT3       INPUT       Bottom level of aerosol layer above cloud,
!     IATOP3       INPUT       Top level of aerosol layer above cloud,
!     ZAER2        INPUT       Aerosol OD below lowest cloud level
!     ZAER3        INPUT       Aerosol OD above highest cloud level 
!     ZAERO2D      INPUT       Aerosol 2d one-level field (summed over types)
!     ICLDBOT      INPUT       Lowest cloud bottom level,
!     ICLDTOP      INPUT       Highest cloud top level
!     ----------------------------------------------------------------
!     pdtdt            output       Temperature tendency (K/s) as a
!                                   result of radiative processes.
!     pstrad           output       Sum of radiative temperature ten-
!                                   dencies for each layer.
!                                   ( for statistics )
!     pstdrad          output       Sum of squares of radiative tempe-
!                                   rature tendencies for each level.
!                                   ( for statistics )
!     pstclo           output       Sum of cloud covers for every layer.
!                                   ( for statistics )
!     pstdclo          output       Sum of squares of cloud covers
!                                   for each model layer.
!                                   ( for statistics )
!     psswnet          output       Net surface shortwave radiation
!     pslwnet          output       Net surface longwave radiation
!     psswcle          output       Clear sky surface shortwave radiation down
!     pslwcle          output       Clear sky surface longwave radiation down
!     psswdn           output       Downwelling sfc shortwave radiation
!     psswdf           output       Downwelling sfc shortwave diffuse radiation
!     pslwdn           in-/output   Downwelling sfc longwave radiation
!     ptswnet          output       Net t.o.a shortwave radiation
!     ptlwnet          output       Net t.o.a longwave radiation
!     ptswdn           output       Downwelling t.o.a shortwave radiation
!     plwnet           output       Net radiation flux density at
!                                   model half levels. (W/m2)
!     pswnet           output       Net radiation flux density at
!                                   model half levels. (W/m2)
!     psser            output       Weighted vertically averaged 
!                      HIRLAM       equivalent cloud drop radii
!     ----------------------------------------------------------------
!     nradip           local in HL  ice effective radius 1=Ou&Liu, 3=Sun&Rikus
!     zslwup           work array   Grid average upward
!                                   longwave  radiation from the ground
!     ztmpcov          work array   Temporary cloud cover.
!     zscos03          work array   pscos**0.3
!     zscosre          work array   TRUE cosine of solar zenith angle
!                                   (allowed to be smaller than 'cosmin')
!     zfstopc          work array   Shortwave downward flux at the top
!                                   of the uppermost cloud layer.
!     ztrans           work array   Transmission (dimensionless)
!                                   for solar radiation.
!     zcloabs          work array   Cloud absorption (dimensionless)
!                                   for solar radiation.
!     zcovmax          work array   Maximum fractional cloud cover
!                                   in a vertical column.
!                                   half levels.
!     zbb              work array   Black body radiation at model half
!                                   levels
!     zqpath           work array   Scaled water vapour path from top
!                                   of the atmosphere to the top of
!                                   layer "jk"
!     zqbpath          work array   Scaled water vapour from bottom of
!                                   the atmosphere to the top of layer
!                                   "jk"
!     zemiqu           work array   Clear air emissivity from top of
!                                   the atmosphere to the top of layer
!                                   "jk"
!     zemiqb           work array   Clear air emissivity corresponding
!                                   to water path "zqbpath"
!     zemtotu          work array   Cloud emissivity over several model
!                                   layers above layer "jk"
!     zemtotb          work array   Cloud emissivity over several model
!                                   layers below layer "jk"
!     zcwin            work array   Vertical integral of cloud water
!                                   ( g/m2 ) in every layer.
!     zdfrac          work array    Dimensionless "fractional emissi-
!                                   vity" for every model layer.
!     zefcov           work array   Effective cloud cover for every
!                                   layer.
!     zefcovu          work array   Effective total cloud cover above
!                                   layer "jk"
!     zsumemi          work array   Vertical 'integral' of grid box
!                                   cloud water amount.
!     zsumcwi          work array   Cloud water (g/m2) in layer scaled
!                                   by factor "ptotcov(jl,jk)/zcovmax(jl)"
!                                   to be valid for cloud cover "zcovmax"
!     icldmax          work array   Layer number with maximum effective
!                                   cloud cover "zefcov(jl,icldmax(jl))"
!                                   below layer number "jk".
!     icldmaxu         work array   Layer number with maximum effective
!                                   cloud cover "zefcovu(jl,icldmaxu(jl))"
!                                   above layer number "jk"
!     zalwa         work array   LW aerosol absorptance.
!     zalwa2        work array   LW aerosol absorptance below cld-base   
!     zalwa3        work array   LW aerosol absorptance above cld-top 
!     zalwt         work array   LW aerosol transmittance.
!     zalwt2        work array   LW aerosol transmittance below cld-base
!     zalwt3        work array   LW aerosol transmittance above cld-top 
!     zaswt         work array   SW total aerosol transmittance.
!     zaswt2        work array   SW total aerosol transmittance below cloud
!     zaswt3        work array   SW total aerosol transmittance above cloud
!     zaswtd        work array   SW diffuse aerosol transmittance 
!     zaswtd2       work array   SW diffuse aerosol transmittance below cld
!     zaswtd3       work array   SW diffuse aerosol transmittance above cld
!     zfstopa       work array   Shortwave downward flux at the top
!                                of the uppermost cloud layer.
!     zaswtaua      work array   SW absorption optical thickness by layer
!     zaswtaua2     work array   same below cloud base
!     zaswtaua3     work array   same above cloud base 
!-----------------------------------------------------------------------

!     zemc1,zfice,zresw,zreice,zreliq,zreq,icldbot
!                          work arrays  for effective radius calculation
!     zqepath work array   Scaled path length for H2O e-type continuum
!                          absorption from TOA to the top of layer "jk"
!     zqcpath work array   Scaled path length for CO2 absorption
!                          from TOA to the top of layer "jk"
!     zecont  work array   Emissivity for H2O e-type continuum
!     zeco2   work array   Emissivity for carbon dioxide
!     zlwdnclo work array  LW flux below cloud
!     zfabso3(1:klev) work Prescribe the vertical distribution 
!                          of ozone shortwave absorption
!     zcadd(1:klev)  work  Tuning factor for longwave cooling,
!                          assuming also aerosol LW impact.

!     Externals:
!     ----------

!     The contents of module "YHLRAD" with constants and arrays
!     used specifically in the radiation scheme.

!     Method:
!     -------

!     Reference:
!     ----------
!     Savijarvi, H. (1990): Fast radiation parameterization schemes for 
!     mesoscale and short-range forecast models, J. Appl. Meteor.,
!     29, 437-447.
!     for effective radius: Contr Atm Phys, 1999,72,205-218
!     for longwave modifications: Report 49,
!     Department of Meteorology, University of Helsinki

!     Author:
!     -------
!     Oct-1991    Hannu Savijaervi, University of Helsinki.

!     Modifications:
!     --------------
!     Nov-1992    Bent H.Sass       The Danish Meteorological Institute,
!     Jan-1993                      Modified for operational use.
!     Feb-1994    B.Sass (DMI),
!                 L.Rontu (FMI)     Revisions.
!     Dec-1998    C.Fortelius (FMI) 
!     Jan-2000    K.Wyser (MISU)
!     Oct-2000    P.Raisanen (DMUH)
!     Jun-2002    C.Jones (SMHI)
!     03-Jun-2005 S.Niemela         Version for ARPEGE/IFS/ALADIN

!     03-Jun-2005 S.Niemela       a) zscos(khor) added and used instead of pscos.
!                                    pscos remains as input parameter.
!                                 b) zzq(khor,klev) added and used instead of q.

!     28-Sep-2005 S.Niemela       a) Renaming of subrouties and modules.
!                                 b) csusa(klev),zfabso3(klev),zcadd(klev)
!                                    removed from argument list. 
!                                    These are calculated now inside
!                                    HLRADIA (previously done in SUHLRAD/INIRAD).
!                                 c) Cleaning of argument list. 
!                                    Following removed:
!                                    zslwup, ztmpcov, zscos03, zscosre, 
!                                    zwsalb, zfstopc, zcloabs, ztrans, zcovmax, 
!                                    ima, imau, zsumemi, zsumcwi, zbb, zqpath, 
!                                    zqbpath, zemiqu, zemiqb, zemtotu, zemtotb,
!                                    zcwin, zefcov, zefcovu, icovu, zdfrac, 
!                                    zemc1, zfice, zresw, zreice, zreq, zreliq, 
!                                    ibot, zdtlw, zdtsw, zqepath, zqcpath, zecont,
!                                    zeco2 and zlwdnclo. 
!                                 d) zbeta, tlow and npower were not used 
!                                    ---> removed.

!     03-Oct-2005 S.Niemela          Calculation of pscos externalized. In HIRLAM,
!                                    done in SOLAR. In Aladin, taken from YOMPHY3.
!                                    Consequently, some of the variables not needed
!                                    anymore. Following parameters removed:
!                                    hourc,minc,secc,coslat,sinlat,along,
!                                    cosd,sind.

!     04-Oct-2005 S.Niemela          Cloud liquid (pclq) and ice (pcice) as 
!                                    separate input parameters (instead of
!                                    cloud condensate).
!                                    --->
!                                 a) Module YHLCOND not needed.
!                                 b) locw not needed.
!                                 c) csusa,jintt,tmelt not needed.                
!                                    ---> Moved to HLCLDIAG
!                                 d) for cloud water part "zw1" --> "zcw1" 

!     2010-10-20 K. P. Nielsen    Aerosol direct and semi-direct effects 
!                                 added to the radiation scheme. In March 
!                                 2013 adjusted for the 6 IFS aerosol types.
!                                    --->
!                              a) Savijarvi (1990) aerosol constants in
!                                 suhlrad.F90 must be set to 1. in order 
!                                 to run with this option.
!                              b) New input/local array: 
!                                 paer(klev,khor,kaer), 
!                                 where kaer=10 is the number of GADS 
!                                 aerosol types in HIRLAM and
!                                 kaer=6 is the number of AROME/IFS  
!                                 6 aerosol types. 6 and 10 HARDCODED
!                              c) Relative humidity (rh) added as input 
!                                 array.
!                              d) The radiative transfer properties of 
!                                 the aerosols are externalized in sub-
!                                 routine aero_RT.F90 in HIRLAM, 
!                                 aero_rt6 in HARMONIE
!                              e) Local arrays: 
!                                 iabot(khor), iabot2(khor), iabot3(khor), 
!                                 iatop(khor), iatop2(khor), iatop3(khor), 
!                                 zaer2(klev,khor,kaer),zaer3(klev,khor,kaer),
!                                 zfstopa(khor), 
!                                 zaswtaua(khor,klev),zaswtaua2(khor,klev), 
!                                 zaswtaua3(khor,klev), 
!                                 zaswt(khor),zaswt2(khor),zastw3(khor), 
!                                 zaswtd(khor),zaswtd2(khor),zaswtd3(khor), 
!                                 zsumtaua(khor),zaerosum(khor) and zbbprod(khor)
!                                 added.
!     04-Apr-2010 K. P. Nielsen   Added "psser" the weighted vertically 
!     HIRLAM only!                averaged equivalent cloud drop radii 
!                                 as an output array. 
!                                 See Wyser et al. (1999) Eq. (4.3).
!     2013-03-28 L.Rontu  Aerosol-hlradia cleaned to be callable from HIRLAM 7.4,
!                         HARMONIE-AROME 37h1.2, Enviro-HIRLAM 1D and 3D,
!                         with minimum differences in interface and inside
!     2014-10-30 K. P. Nielsen: Aerosol shortwave reflectances 
!                               zaswr, zaswr2, zaswr3, added. 
!     End modifications:
!     -----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM , JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLSFORC, ONLY : LMUSCLFA, NMUSCLFA

USE YHLCONST  ,ONLY : RAIR, CPAIR, GRAVIT, STEBOL
USE YHLRAD    ,ONLY : NTABM, CQPMIN, CPAT, CKILGR,     &
 &             CSUR1, CSUR3, COSMIN, CPATSH,           &
 &             CAADRY, CAAHUM, CBBDRY, CSAC,           &
 &             CFRAC1, CFRAC2, CAAK, CASK, CPF, CPC,   &
 &             CPSREF, CDPSUR, CREFRAD, SHTAB, CQCO2,  &
 &             CEML1, CEML2, CEML3, CEML4, CPATE,      &
 &             CEME1A, CEME2A, CEME1B, CEME2B, CEME3B, &
 &             CEME4B, CEME5B, CPATC, CEMC1A, CEMC2A,  &
 &             CEMC3A, CEMC1B, CEMC2B, CEMC3B, CEMC4B, &
 &             CA1, CA2, CA3, CA4, CA5, CB1, CB2, CB3, &
 &             CB4, CB5, CEMADD, CMMY, REMN, CRELAND,  &
 &             CRESEA, B10A, B10B, B11, B12, B13A,     &
 &             B13B, B14, A1, A2, A3
USE YOERAD  ,ONLY : YRERAD

IMPLICIT NONE

!INTEGER(KIND=JPIM) :: nradip=3      !local in HIRLAM, from YOERAD in HARMONIE 
!REAL(KIND=JPRB)    :: RRe2De=0.6495 !local in HIRLAM, from YOERAD in HARMONIE 
 
! IN/OUT VARIABLES 

INTEGER(KIND=JPIM), INTENT(IN)    :: khor
INTEGER(KIND=JPIM), INTENT(IN)    :: klev
INTEGER(KIND=JPIM), INTENT(IN)    :: kstart
INTEGER(KIND=JPIM), INTENT(IN)    :: kstop
INTEGER(KIND=JPIM), INTENT(IN)    :: kaer

REAL(KIND=JPRB),    INTENT(IN)    :: phybf(klev)
REAL(KIND=JPRB),    INTENT(IN)    :: phybh(klev+1)
REAL(KIND=JPRB),    INTENT(IN)    :: psa
REAL(KIND=JPRB),    INTENT(IN)    :: pscos(khor)
REAL(KIND=JPRB),    INTENT(IN)    :: palbedd(khor)
REAL(KIND=JPRB),    INTENT(IN)    :: pemsurf(khor)
REAL(KIND=JPRB),    INTENT(IN)    :: pfrland(khor)
REAL(KIND=JPRB),    INTENT(IN)    :: ptsk(khor)
REAL(KIND=JPRB),    INTENT(IN)    :: pt(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: pq(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: pclq(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: pcice(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: pf(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: ph(khor,klev+1)
REAL(KIND=JPRB),    INTENT(IN)    :: pdpf(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: ptotcov(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: palbedp(khor)
REAL(KIND=JPRB),    INTENT(IN)    :: paer(khor,klev,kaer)
REAL(KIND=JPRB),    INTENT(IN)    :: rh(khor,klev)
REAL(KIND=JPRB),    INTENT(IN)    :: zaer2(khor,klev,kaer)      
REAL(KIND=JPRB),    INTENT(IN)    :: zaer3(khor,klev,kaer)      
REAL(KIND=JPRB),    INTENT(IN)    :: zaero2d(khor,klev)    
INTEGER(KIND=JPIM), INTENT(IN)    :: icldbot(khor)   
INTEGER(KIND=JPIM), INTENT(IN)    :: icldtop(khor)     
INTEGER(KIND=JPIM), INTENT(IN)    :: iabot(khor)       
INTEGER(KIND=JPIM), INTENT(IN)    :: iabot2(khor)      
INTEGER(KIND=JPIM), INTENT(IN)    :: iabot3(khor)       
INTEGER(KIND=JPIM), INTENT(IN)    :: iatop(khor)       
INTEGER(KIND=JPIM), INTENT(IN)    :: iatop2(khor)      
INTEGER(KIND=JPIM), INTENT(IN)    :: iatop3(khor)         
LOGICAL,            INTENT(IN)    :: ldstat
REAL(KIND=JPRB)    ,INTENT(IN)    :: PREFL(KHOR,KLEV)
REAL(KIND=JPRB)    ,INTENT(IN)    :: PREFI(KHOR,KLEV)
REAL(KIND=JPRB)    ,INTENT(IN)    :: PREFG(KHOR,KLEV)
REAL(KIND=JPRB)    ,INTENT(IN)    :: PREFS(KHOR,KLEV)
REAL(KIND=JPRB)    ,INTENT(IN)    :: PREFR(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(INOUT) :: pstrad(klev)
REAL(KIND=JPRB),    INTENT(INOUT) :: pstdrad(klev)
REAL(KIND=JPRB),    INTENT(INOUT) :: pstclo(klev)
REAL(KIND=JPRB),    INTENT(INOUT) :: pstdclo(klev)
REAL(KIND=JPRB),    INTENT(INOUT) :: pslwdn(khor)
REAL(KIND=JPRB),    INTENT(INOUT) :: psswdn(khor)
REAL(KIND=JPRB),    INTENT(INOUT) :: psswdf(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: psser(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: pslwnet(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: psswnet(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: pslwcle(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: psswcle(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: ptswdn(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: ptlwnet(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: ptswnet(khor)
REAL(KIND=JPRB),    INTENT(OUT)   :: plwnet(khor,klev+1)
REAL(KIND=JPRB),    INTENT(OUT)   :: pswnet(khor,klev+1)
REAL(KIND=JPRB),    INTENT(OUT)   :: pdtdt(khor,klev)

! WORK ARRAYS.

INTEGER(KIND=JPIM) :: icldmax(khor)
INTEGER(KIND=JPIM) :: icldmaxu(khor)
INTEGER(KIND=JPIM) :: icovu(khor,klev+1)

REAL(KIND=JPRB)    :: zreice(khor,klev)
REAL(KIND=JPRB)    :: zreliq(khor,klev)
REAL(KIND=JPRB)    :: zslwup(khor)
REAL(KIND=JPRB)    :: ztmpcov(khor)
REAL(KIND=JPRB)    :: zscos03(khor)
REAL(KIND=JPRB)    :: zscosre(khor)
REAL(KIND=JPRB)    :: zcloabs(khor)
REAL(KIND=JPRB)    :: zfstopc(khor)
REAL(KIND=JPRB)    :: ztrans(khor)
REAL(KIND=JPRB)    :: zcovmax(khor)
REAL(KIND=JPRB)    :: zsumemi(khor)
REAL(KIND=JPRB)    :: zsumcwi(khor)
REAL(KIND=JPRB)    :: zbb(khor,klev+1)
REAL(KIND=JPRB)    :: zqpath(khor,klev+1)
REAL(KIND=JPRB)    :: zqbpath(khor,klev+1)
REAL(KIND=JPRB)    :: zemiqu(khor,klev+1)
REAL(KIND=JPRB)    :: zemiqb(khor,klev+1)
REAL(KIND=JPRB)    :: zemtotu(khor,klev)
REAL(KIND=JPRB)    :: zemtotb(khor,klev)
REAL(KIND=JPRB)    :: zcwin(khor,klev)
REAL(KIND=JPRB)    :: zefcov(khor,klev)
REAL(KIND=JPRB)    :: zefcovu(khor,klev+1)
REAL(KIND=JPRB)    :: zdfrac(khor,klev)
REAL(KIND=JPRB)    :: zemc1(khor,klev)
REAL(KIND=JPRB)    :: zfice(khor,klev)
REAL(KIND=JPRB)    :: zresw(khor,klev)
REAL(KIND=JPRB)    :: zreq(khor,klev)
REAL(KIND=JPRB)    :: zqepath(khor,klev+1)
REAL(KIND=JPRB)    :: zqcpath(khor,klev+1)
REAL(KIND=JPRB)    :: zecont(khor)
REAL(KIND=JPRB)    :: zeco2(khor)
REAL(KIND=JPRB)    :: zlwdnclo(khor)
REAL(KIND=JPRB)    :: zdtsw(khor,klev+1)
REAL(KIND=JPRB)    :: zdtlw(khor,klev+1)
REAL(KIND=JPRB)    :: zfstopa(khor)
REAL(KIND=JPRB)    :: zalwa(khor)
REAL(KIND=JPRB)    :: zalwa2(khor)
REAL(KIND=JPRB)    :: zalwa3(khor)
REAL(KIND=JPRB)    :: zalwt(khor)
REAL(KIND=JPRB)    :: zalwt2(khor)
REAL(KIND=JPRB)    :: zalwt3(khor)
REAL(KIND=JPRB)    :: zaswtaua(khor,klev)
REAL(KIND=JPRB)    :: zaswtaua2(khor,klev)
REAL(KIND=JPRB)    :: zaswtaua3(khor,klev)
REAL(KIND=JPRB)    :: zaswr(khor)
REAL(KIND=JPRB)    :: zaswr2(khor)
REAL(KIND=JPRB)    :: zaswr3(khor)
REAL(KIND=JPRB)    :: zaswt(khor)
REAL(KIND=JPRB)    :: zaswt2(khor)
REAL(KIND=JPRB)    :: zaswt3(khor)
REAL(KIND=JPRB)    :: zaswtd(khor)
REAL(KIND=JPRB)    :: zaswtd2(khor)
REAL(KIND=JPRB)    :: zaswtd3(khor)
REAL(KIND=JPRB)    :: zsumtaua(khor)
REAL(KIND=JPRB)    :: zangrad(khor)
REAL(KIND=JPRB)    :: zaerosum(khor)
REAL(KIND=JPRB)    :: zbbprod(khor)
REAL(KIND=JPRB)    :: zbbeff(khor),zbbeff2(khor) 
REAL(KIND=JPRB)    :: zmultiple(khor),zmultiple2(khor)
REAL(KIND=JPRB)    :: ZAEROTAU(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROG(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROSSA(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROTAU2(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROG2(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROSSA2(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROTAU3(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROG3(KHOR,2)
REAL(KIND=JPRB)    :: ZAEROSSA3(KHOR,2)

REAL(KIND=JPRB)    :: z11(khor),z12(khor),z13(khor),               &
     &                z14(khor),z15(khor),z16(khor),               &
     &                z21(khor),z22(khor),z23(khor),               &
     &                z24(khor),z25(khor),z26(khor),               &
     &                z31(khor),z32(khor),z33(khor),               &
     &                z34(khor),z35(khor),z36(khor)

REAL(KIND=JPRB)    :: zfluxsur(khor),zdtae(khor,klev) 

! OTHER VARIABLES

INTEGER(KIND=JPIM) :: klevp1,klevm1,jl,jk,ja,jkp1,jkm1,itab,itabr

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

REAL(KIND=JPRB)    :: zgrrcp,zrgrav,zcdpr,zemc,zeps,zeps2,         &
     &                zcos,zpath,zdtcle,ztrc,zuzc,zemi,            &
     &                zusq,zrads,ztrad,ztdrad,ztclo,ztdclo,        &
     &                zdtdt,zcl,zt,zabc,zzefcov,zw1,zw2,zw3,       &
     &                zw4,zw5,zw6,zw7,zfls,zq,zabs2,               &
     &                zq1,zq2,zq3,zq4,zf1,zf2,zf3,zf4,             &
     &                zdif1,zdif3,zdif4,zzdtcle,zclearsfc,zrad,         &
     &                ztran,zcw1,zdf,zsecur,zalb,zabso3,zabswv,    &
     &                zswinh     

REAL(KIND=JPRB)    :: zscos(khor)
REAL(KIND=JPRB)    :: zfabso3(klev)
REAL(KIND=JPRB)    :: zcadd(klev),zcadd0,zcsur1  !for modifying LW aerosol effect

REAL(KIND=JPRB)    :: zrpath,zrbpath,zw8,zw9,zetmax,               &
     &                zeline,zeh2o,za,zb,zx,zx0,zcx,zt3,zu,zue,    &
     &                zuc,zalbr,zapr,zfl,zarfl,                    &
     &                zden1,zden2,zscale
REAL(KIND=JPRB)    :: zcsur1_mod,zcsur1_coeff,zcsur1_wv(khor),     &
     &                zzq(khor,klev)
REAL(KIND=JPRB)    :: zcsur1_prow,zcsur1_prof
REAL(KIND=JPRB)    :: zemice,zemwat,zfrmod,ztc,                    &
     &                zwei, zweisum, zreqsum, zrewsum,             &
     &                zcabs1,zcabs2

REAL(KIND=JPRB)    :: zcsur4,zwin(khor),zwgas
REAL(KIND=JPRB)    :: zni,zcw2,zci2,zc,zcigm3,zk
REAL(KIND=JPRB)    :: zsuntemp,ziwc, zsun_a,zsun_b,zsunfact

!    Variables for direct and diffuse radiation in clouds 

REAL(KIND=JPRB)    :: zxtinc,zflxcld,zflxcdi,zflxcdf,ztausca,      &
     &                zflxadi,zflxadf,zswcle(khor),zswclo(khor)
REAL(KIND=JPRB)    :: zabsoz(khor),zabsqv(khor),zraylost(khor),    &
     &                zraygain(khor),cleswglob(khor),clswblack(khor), &
     &                zusqjl(khor),zsswdi(khor), &
     &                zusqpow, zbluesky, zzrscaled
REAL(KIND=JPRB)    :: zout1(khor), zout2(khor)
!output for clear sky sw tuning
!    ===============================================================

#include "aero_rt6.intfb.h"
#include "ecr1d.intfb.h"
#include "wrscmr.intfb.h"

IF (LHOOK) CALL DR_HOOK('HLRADIA',0,ZHOOK_HANDLE)

ASSOCIATE( &
NRADIP          => YRERAD%NRADIP,&
NRADLP          => YRERAD%NRADLP,&
RRE2DE          => YRERAD%RRE2DE,&
NAER            => YRERAD%NAER,&
NAERHS          => YRERAD%NAERHS,&
NOZOCL          => YRERAD%NOZOCL)

  ZCADD0=1.5E-6_JPRB
  ZCSUR1=CSUR1
  IF (NAER==0) THEN
     CAAK=1.0_JPRB
     CASK=1.0_JPRB
     ZCADD0=ZCADD0/2._JPRB
     ZCSUR1=ZCSUR1/2._JPRB
  ENDIF
  IF (NAER.EQ.1.AND.NAERHS.NE.1) THEN
     ZCADD0=ZCADD0/2._JPRB
     ZCSUR1=ZCSUR1/2._JPRB
  ENDIF
!     ------------------------------
!     definition of local constants.
!     most of these should be moved to yhlrad 
!     filled by suhlrad and controlled by namhlrad
!     --------------------------------------------
      
      zeps=0.001_JPRB
      zeps2=0.00000001_JPRB
      zsecur=1.0E-12_jprb 
      zgrrcp=gravit/cpair
      zrgrav=1._JPRB/gravit
      zcdpr=cask/cpsref
      zapr=0.8_JPRB
      zetmax=3.47E-5_JPRB
      zcabs1 = 0._JPRB
      zxtinc=225._JPRB
      zcsur1_prow=100._JPRB
      zcsur1_prof=(zcsur1_prow+1._JPRB)/zcsur1_prow
      zcsur1_coeff=6.92e-4_JPRB
      zcsur1_mod=0._JPRB

! clear sky absorption and scattering coefficients:
      IF (NOZOCL.LE.2) THEN
         zabso3=0.024_JPRB
      ELSE 
         zabso3=0.0_JPRB
      ENDIF

!      zusqpow=0.25_JPRB
!      zabswv=0.11_JPRB
!      zbluesky=0.07_JPRB
!      zusqpow=0.24_JPRB
!      zabswv=0.135_JPRB
!      zbluesky=0.56_JPRB
      zusqpow=0.25_JPRB
      zabswv=0.125_JPRB
      zbluesky=0.056_JPRB
! inhomogeneity factor for cloud sw absorption 
! (0.8 old reference, 1.0 suggested)
      zswinh=1.0_JPRB

      klevp1=klev+1_JPIM
      klevm1=klev-1_JPIM

      DO jk=1,klev
         jkp1=jk+1
 
!       ------------------------------------------------------------------
!       Tuning factor for longwave cooling (now vertically non-constant)
!       ------------------------------------------------------------------

        zcadd(jk)=zcadd0*(3._JPRB*phybf(jk)-1._JPRB)

!       ----------------------------------------------------------------
!       Prescribe the vertical distribution of ozone shortwave absorption
!       ----------------------------------------------------------------

        zfabso3(jk) = 0._JPRB
        IF (nozocl.le.3) THEN
           zx = LOG(1._JPRB+1000._JPRB*phybh(jkp1))
           zcabs2 = 1._JPRB-EXP ( zx*(-6.52978e-3_JPRB       &
     &           + zx*(-0.178512_JPRB                     &
     &           + zx*(7.13869e-2_JPRB                    &
     &           + zx*(-1.45003e-2_JPRB+zx*7.36790e-4_JPRB)))))
           zfabso3(jk) = zcabs2-zcabs1
           zcabs1 = zcabs2
        ENDIF

      ENDDO


!     Initialize horizontal arrays
!     ----------------------------
      DO jl=kstart,kstop
        zcovmax(jl)=0._JPRB
        zangrad(jl)=1._jprb/sqrt( 3._jprb )
      ENDDO

!     Local solar zenith angle:
!     -------------------------
      DO jl=kstart,kstop
        zcos=pscos(jl)
        zscosre(jl) = zcos
        zcos=MAX( zcos, cosmin )
        zscos(jl)=zcos
        zscos03(jl)=zcos**0.3_JPRB
      ENDDO

!     ------------------------------------------------------
!     Determine maximum cloud cover "zcovmax" in the vertical
!     column.
!     ------------------------------------------------------
!      DO jl=kstart,kstop
!         DO jk=1,klev
!            IF( ptotcov(jl,jk) > zcovmax(jl) ) THEN
!              zcovmax(jl)=ptotcov(jl,jk)
!            ENDIF
!         ENDDO
!      ENDDO

!     ------------------------------------------------------
!     Prepare aerosol optical properties for LW and SW
!     Three calls are made to compute relevant optical 
!     properties for cloud free part of grid 
!     (involving 'paer'), and aerosol layer below 
!     clouds (involve 'zaer2') and aerosol layer above
!     clouds (involve 'zaer3' )
!     ------------------------------------------------------------------
!
      if (kaer.eq.6) then
         call aero_rt6 ( khor, klev, kstart, kstop, kaer,             &
     &                   zscos, paer, rh,                             &
!    -- OUTPUT --
     &                   zalwa, zalwt,zaswt, zaswtaua, zaswtd, zaswr, &
     &                   zaerotau, zaerossa, zaerog)

      IF (LMUSCLFA) THEN
 ! scaling of diagnostic output         
 !        DO JL=1,KHOR
 !           ZSCALE=(1._JPRB-ZAEROSSA(JL,1)*ZAEROG(JL,1)*ZAEROG(JL,1))
 !           ZAEROTAU(JL,1)=ZAEROTAU(JL,1)*ZSCALE
 !           ZAEROSSA(JL,1)=ZAEROSSA(JL,1) &
 !           &        *(1._JPRB-ZAEROG(JL,1)*ZAEROG(JL,1))/ZSCALE
 !       ENDDO
        CALL WRSCMR(NMUSCLFA,'ZASWTAUA',ZASWTAUA(:,:),KHOR,KLEV)
        CALL WRSCMR(NMUSCLFA,'SAEROTAU',ZAEROTAU(:,1),KHOR,1)
        CALL WRSCMR(NMUSCLFA,'SAEROSSA',ZAEROSSA(:,1),KHOR,1)
        CALL WRSCMR(NMUSCLFA,'SAEROG',ZAEROG(:,1),KHOR,1)
        CALL WRSCMR(NMUSCLFA,'LAEROTAU',ZAEROTAU(:,2),KHOR,1)
        CALL WRSCMR(NMUSCLFA,'LAEROSSA',ZAEROSSA(:,2),KHOR,1)
        CALL WRSCMR(NMUSCLFA,'LAEROG',ZAEROG(:,2),KHOR,1)
      ENDIF

      else
        write(6,*) "ABORT hlradia: define kaer=6"
        stop
      endif

!     Compute aerosol properties below and above clouds, respectively 

      if (kaer.eq.6) then

      call aero_rt6( khor, klev, kstart, kstop, kaer, zangrad,           &
     &               zaer2, rh,                                          &
     &               zalwa2, zalwt2, zaswt2, zaswtaua2, zaswtd2, zaswr2, &
     &               zaerotau2, zaerossa2, zaerog2)

!     -----------------------------------------------------------------
      call aero_rt6( khor, klev, kstart, kstop, kaer, zscos,            &
     &              zaer3, rh,                                          &
     &              zalwa3, zalwt3, zaswt3, zaswtaua3, zaswtd3, zaswr3, &
     &              zaerotau3, zaerossa3, zaerog3 )
!
      else
        write(6,*) "ABORT hlradia: define naero = 6"
        stop
      endif
!
!     ==================
!     Longwave radiation
!     ==================

!     -----------------------------------------------------------------
!     "zslwup(jl)" is the area averaged infrared
!     radiative flux from surface. Blackbody radiation at model
!     half levels is "zbb(jl,jk)". At top jk=1, at bottom jk=klevp1.
!     -----------------------------------------------------------------

      DO jl=kstart,kstop

        zt=ptsk(jl)*ptsk(jl)*ptsk(jl)*ptsk(jl)
        zslwup(jl)=stebol*pemsurf(jl)*zt
        zbb(jl,1)=stebol*pt(jl,1)*pt(jl,1)*pt(jl,1)*pt(jl,1)
        zt= (2._JPRB*pt(jl,klev) + ptsk(jl))/3._JPRB
        zbb(jl,klevp1)=stebol*zt*zt*zt*zt

      ENDDO

!     -----------------------------------------------------------------
!     Security check for negative humidity.
!     -----------------------------------------------------------------

      DO jk=1,klev
        DO jl=kstart,kstop
          zzq(jl,jk)=MAX(pq(jl,jk),0._JPRB)
        ENDDO
      ENDDO

!     -----------------------------------------------------------------
!     Atmospheric blackbody radiation "zbb(jl,jk)" at model half levels.
!     -----------------------------------------------------------------

      DO jk=2,klev
        jkm1=jk-1
          DO jl=kstart,kstop
            zt=pt(jl,jkm1) +(pt(jl,jk)-pt(jl,jkm1))* &
     &                     pdpf(jl,jkm1)/(pdpf(jl,jk)+pdpf(jl,jkm1)+zeps)
            zbb(jl,jk)=stebol*zt*zt*zt*zt
          ENDDO
      ENDDO

!     ------------------------------------------------------------------
!     The modification of LW clear-sky emissivities starts here
!     ------------------------------------------------------------------

      DO jl=kstart,kstop
        zqpath(jl,1) = 0._JPRB
        zqepath(jl,1) = 0._JPRB
        zqcpath(jl,1) = 0._JPRB
        zqbpath(jl,klevp1)=0._JPRB
        zemiqu(jl,1) = 0._JPRB
        zemiqb(jl,klevp1) =0._JPRB
      ENDDO

      DO jk =2,klevp1
        jkm1=jk-1
        DO jl=kstart,kstop

! Compute effective absorber amounts from the TOA downwards
! zqpath(jl,jk), zqepath(jl,jk), and zqcpath(jl.jk) are the path lengths
! for H2O line absorption, H2O e-type continuum absorption and CO2
! absorption from the top of the atmosphere to the top of layer 'jk'.

          zcx = pf(jl,jkm1)*pdpf(jl,jkm1)*cpat
          zt3 = pt(jl,jkm1)*pt(jl,jkm1)*pt(jl,jkm1)
          zpath = zzq(jl,jkm1)*zcx

          zqepath(jl,jk)= zqepath(jl,jkm1)+ zpath                        &
     &      *1.6078_JPRB*zzq(jl,jkm1)/(1._JPRB+0.6078_JPRB*zzq(jl,jkm1)) &
     &      *6.0202E+14_JPRB/(zt3*zt3+zeps)
          zqcpath(jl,jk)= zqcpath(jl,jkm1)+ cqco2* zcx *zt3/1.3824e+7_JPRB

! Computation of individual layer emissivity for the the calculation
! of 'zdfrac(jl,jkm1)'.

          zx = SQRT(SQRT(SQRT(zpath)))
          zemc=(zx*zx*zx*zx*(ceml1+zx*(ceml2+zx*(ceml3+zx*ceml4))) &
     &          +cemadd) / (pdpf(jl,jkm1)+zeps)

          zdfrac(jl,jkm1) = cfrac1 / (cfrac1 +cfrac2*zemc)
          zpath = max( zpath, cqpmin )
          zqpath(jl,jk) = zqpath(jl,jkm1) + zpath

        ENDDO

!     -----------------------------------------------------------------
!     Computation of upward clear air emissivities (zemiqu)
!     from level JK to TOA
!     -----------------------------------------------------------------

! H2O e-type continuum

        DO jl=kstart,kstop
          zue= zqepath(jl,jk)
          IF (zue < cpate) THEN
            zecont(jl) = zue*(ceme1a+zue*ceme2a)
          ELSE
            zx = SQRT(zue)
            zecont(jl) = ceme1b+zx*(ceme2b+zx*(ceme3b+zx*(ceme4b+zx*ceme5b)))
          ENDIF
        ENDDO
! CO2
        DO jl=kstart,kstop
          zuc= zqcpath(jl,jk)
          IF (zuc < cpatc) THEN
            zx = SQRT(zuc)
            zeco2(jl) = zx*(cemc1a+zx*(cemc2a+zx*cemc3a))
          ELSE
            zx = LOG(zuc)
            zeco2(jl) = cemc1b+zx*(cemc2b+zx*(cemc3b+zx*cemc4b))
          ENDIF
        ENDDO

        DO JL=KSTART,KSTOP
! H2O lines and p-type continuum
          zu = zqpath(jl,jk)
          zx0 = SQRT(SQRT(zu))
          zx = SQRT(zx0)
          zeline=zx0*zx0*(ceml1+zx*(ceml2+zx*(ceml3+zx*ceml4)))
! a and zb are the "overlap factors" between water vapor line and continuum
! absorption, and between water vapor and CO2 absorption, respectively
          za=1._JPRB+zx0*(ca1+zx0*(ca2+zx0*(ca3+zx0*(ca4+zx0*ca5))))
          zb=1._JPRB+zx0*(cb1+zx0*(cb2+zx0*(cb3+zx0*(cb4+zx0*cb5))))
! Total emissivity for water vapor
          zeh2o= zeline +za*(1._JPRB-zeline)*zecont(jl)
! Total clear air emissivity
          zemiqu(jl,jk) = zeh2o+zb*(1._JPRB-zeh2o)*zeco2(jl)
          zwin(jl)=zb*(1._JPRB-zeh2o)
        ENDDO

      ENDDO  ! jk

      DO jl=kstart,kstop
         zwgas=zwin(jl)*1.75_JPRB
         zwgas=max(1._JPRB,min(1.6_JPRB,zwgas))
         zcsur4=zcsur1*zwgas
         zcsur1_wv(jl)= zcsur4+zcsur1_mod
      ENDDO


!     -----------------------------------------------------------------
!     Computation of "downward" clear air emissivities (zemiqb) between
!     level JK  and the surface
!     -----------------------------------------------------------------

      DO jk=1,klev
! H2O e-type continuum
        DO jl=kstart,kstop
          zue= zqepath(jl,klevp1)-zqepath(jl,jk)
          IF (zue < cpate) THEN
            zecont(jl) = zue*(ceme1a+zue*ceme2a)
          ELSE
            zx = SQRT(zue)
            zecont(jl) = ceme1b+zx*(ceme2b+zx*(ceme3b+zx*(ceme4b+zx*ceme5b)))
          ENDIF
        ENDDO
! CO2
        DO jl=kstart,kstop
          zuc= zqcpath(jl,klevp1)-zqcpath(jl,jk)
          IF (zuc < cpatc) THEN
            zx = SQRT(zuc)
            zeco2(jl) = zx*(cemc1a+zx*(cemc2a+zx*cemc3a))
          ELSE
            zx = LOG(zuc)
            zeco2(jl) = cemc1b+zx*(cemc2b+zx*(cemc3b+zx*cemc4b))
          ENDIF
        ENDDO

! H2O lines and p-type continuum

        DO jl = kstart,kstop
          zu = zqpath(jl,klevp1)-zqpath(jl,jk)
! zqbpath (the water vapor path length from the sfc upwards) is still
! needed for shortwave calculations
          zqbpath(jl,jk) = zu
          zx0= SQRT(SQRT(zu))
          zx = SQRT(zx0)
          zeline=zx0*zx0*(ceml1+zx*(ceml2+zx*(ceml3+zx*ceml4)))
! a and zb are the "overlap factors" between water vapor line and continuum
! absorption, and between water vapor and CO2 absorption, respectively
          za=1._JPRB+zx0*(ca1+zx0*(ca2+zx0*(ca3+zx0*(ca4+zx0*ca5))))
          zb=1._JPRB+zx0*(cb1+zx0*(cb2+zx0*(cb3+zx0*(cb4+zx0*cb5))))
! Total emissivity for water vapor
          zeh2o= zeline +za*(1._JPRB-zeline)*zecont(jl)
! Total clear air emissivity
          zemiqb(jl,jk) = zeh2o+zb*(1._JPRB-zeh2o)*zeco2(jl)
        ENDDO
      ENDDO   !jk

!     ------------------------------------------------------------------
!     Estimate the cloud water content "zcwin(jl,jk)" of each layer
!     ( g/m**2 ), the integral inside clouds, not grid box value. .
!     Compute emissivity "zemc" of clouds and a reduced effective
!     fractional cloud cover "zefcov(jl,jk)"
!     ------------------------------------------------------------------

!  Initialize for layer 1, assuming there are no clouds

      DO jl=kstart,kstop
         zresw(jl,1)=0._JPRB
         zcwin(jl,1)=0._JPRB
         zefcov(jl,1)=0._JPRB
      ENDDO

      DO jk=1,klev
        DO jl=kstart,kstop
          IF (ptotcov(jl,jk) > zeps) THEN
            zcw1=(pclq(jl,jk)+pcice(jl,jk))/(ptotcov(jl,jk)+zeps)
          ELSE
            zcw1=0._JPRB
          ENDIF
          zcwin(jl,jk)=zrgrav*ckilgr*pdpf(jl,jk)*zcw1

!         Calculate the effective radius for water and ice
!         relax the droplet number towards the background value at
!         sigma=0.7, the background value is identical with the sea value
!         --------------------------------------------------------------------

          if (NRADLP < 9) then
             zfrmod=pfrland(jl)*MAX(0._JPRB,(phybf(jk)-.7_JPRB)/.3_JPRB)
             zreliq(jl,jk)=MAX(remn, cmmy*(creland*zfrmod+cresea*(1._JPRB-zfrmod)) &
     &                  *(zcw1*pf(jl,jk)/(rair*pt(jl,jk)))**.33333333_JPRB)
          elseif (NRADLP==10) then !Karl-Ivar
! Use Microphysics effective radii
             zreliq(jl,jk)=PREFL(jl,jk)*1.E6_JPRB
! end of using microphysics effective radii
          else
             zreliq(jl,jk)=10.0_JPRB !fixed radius also for LW when NRADLP=9
          endif

!         Fraction of ice.
          zfice(jl,jk)  = MIN(pcice(jl,jk)/(pclq(jl,jk)+pcice(jl,jk)+zeps2), &
     &                    1._JPRB)
          ztc=MIN(-20._JPRB,pt(jl,jk)-273._JPRB)

        IF (NRADIP == 1) THEN

!         zreice is a function of T, after Ou & Liou,1993
          zreice(jl,jk)=MAX(4._JPRB,.5_JPRB*(((.0012_JPRB*ztc+.197_JPRB)*ztc  &
     &               +12.42_JPRB)*ztc+326.3_JPRB))

        ELSEIF (NRADIP == 3) THEN

! zre for ice as a function of IWC and T, after Sun & Rikus (1999); 
! Sun (2001). 
!
           zsuntemp=ztc + 190._JPRB
           ziwc=pcice(jl,jk)*pf(jl,jk)/(rair*pt(jl,jk))/(ptotcov(jl,jk)+zeps)
           zsun_a=45.8966_JPRB*ziwc**0.2214_JPRB
           zsun_b=0.7957_JPRB*ziwc**0.2535_JPRB
           zsunfact=1.2351_JPRB + 0.0105_JPRB*ztc
           zreice(jl,jk)=RRe2De*zsunfact*(zsun_a + zsun_b*zsuntemp) &
           & + 15._jprb

       ELSEIF (NRADIP == 0) THEN 
           zreice(jl,jk)=50.0_JPRB  

       ELSEIF (NRADIP==10) THEN !Karl-Ivar
          zreice(jl,jk)=PREFI(jl,jk)*1.0E6_JPRB
          
       ELSE
           write(6,*) 'define NRADIP=0,1 or 3 for ice effective radius'
           stop

       ENDIF

!      Emissivity is a function of effective radius, different for
!      water and ice.

        zemwat=.0255_JPRB +.0570_JPRB*EXP(-.0890_JPRB*zreliq(jl,jk))
        zemice=.0202_JPRB +.2059_JPRB*EXP(-.0676_JPRB*zreice(jl,jk))
        zemc1(jl,jk)=(1._JPRB-zfice(jl,jk))*zemwat+zfice(jl,jk)*zemice
        zw1=zemc1(jl,jk)*zcwin(jl,jk)

          IF (zw1 < 0.5_JPRB) THEN
             zemc=zw1
! 1.-MAX(1.-zw1,0.)
          ELSEIF (zw1 < 5._JPRB) THEN
             zemc=1._JPRB-EXP(-zw1)
          ELSE
             zemc=1._JPRB
          ENDIF

          zefcov(jl,jk)=zemc*ptotcov(jl,jk)
        ENDDO
      ENDDO  !jk

!     ---------------------------------------------------------------
!     Determine maximum effective cloud cover "zefcovu(jl,jk)"
!     valid for layers above "jk" , and the associated layer
!     number "icovu(jl,jk)".
!     ---------------------------------------------------------------

      DO jl=kstart,kstop
        icldmaxu(jl)=1_JPIM
        zsumemi(jl)=0._JPRB
        ztmpcov(jl)=0._JPRB
      ENDDO

      DO jk=1,klev
        DO jl=kstart,kstop
          zsumemi(jl)=zsumemi(jl) + ptotcov(jl,jk)*zcwin(jl,jk)

          zw1=zemc1(jl,jk)*zsumemi(jl)
          IF (zw1 < 0.5_JPRB) THEN
             zemtotu(jl,jk)=zw1
!1.-MAX(1.-zw1,0.)
          ELSEIF (zw1 < 5._JPRB) THEN
             zemtotu(jl,jk)=1._JPRB-EXP(-zw1)
          ELSE
             zemtotu(jl,jk)=1._JPRB
          ENDIF

          zefcovu(jl,jk)=zefcov(jl,1)
          icovu(jl,jk)=icldmaxu(jl)

        ENDDO
      ENDDO  !jk

      DO jk=2,klev
        jkm1=jk-1
          DO jl=kstart,kstop
            zefcovu(jl,jk)=ztmpcov(jl)
            icovu(jl,jk)=icldmaxu(jl)
            zemi=MAX( ptotcov(jl,jkm1)*zemtotu(jl,jkm1),  &
     &                zefcov(jl,jkm1) )
            IF( zemi >= ztmpcov(jl) ) THEN
               zefcovu(jl,jk)=zemi
               icovu(jl,jk)=jkm1
               ztmpcov(jl)=zemi
               icldmaxu(jl)=jkm1
            ENDIF
          ENDDO
      ENDDO ! jk

      DO jl=kstart,kstop
        zefcovu(jl,klevp1)=ztmpcov(jl)
        icovu(jl,klevp1)=icldmaxu(jl)
        zemi=MAX( ptotcov(jl,klev)*zemtotu(jl,klev),  &
     &            zefcov(jl,klev) )
        IF( zemi >= ztmpcov(jl) ) THEN
          zefcovu(jl,klevp1)=zemi
          icovu(jl,klevp1)=klev
        ENDIF
      ENDDO

!     --------------------------------------------------------------
!     Estimate a total cloud emissivity "zemtotb" from the bottom of
!     the atmosphere to the top of layer "jk"
!     ---------------------------------------------------------------

      DO jl=kstart,kstop
        zsumemi(jl)=0._JPRB
        icldmax(jl)=klev
        ztmpcov(jl)=0._JPRB
      ENDDO

      DO jk=klev,1,-1
        DO jl=kstart,kstop
          zsumemi(jl)=zsumemi(jl) + ptotcov(jl,jk)*zcwin(jl,jk)
          zw1=zemc1(jl,jk)*zsumemi(jl)
          IF (zw1 < 0.5_JPRB) THEN
             zemtotb(jl,jk)=zw1
!1.-MAX(1.-zw1,0.)
          ELSEIF (zw1 < 5._JPRB) THEN
             zemtotb(jl,jk)=1._JPRB-EXP(-zw1)
          ELSE
             zemtotb(jl,jk)=1._JPRB
          ENDIF
        ENDDO
      ENDDO ! jk

!     ------------------------------------------------------------------
!     Initialize longwave fluxes
!     --------------------------

      DO jl=kstart,kstop
         pslwdn(jl)=0._JPRB
         pslwnet(jl)=0._JPRB
         ptlwnet(jl)=0._JPRB
         zlwdnclo(jl)=0._JPRB 
      ENDDO

      DO jk=1,klev+1
      DO jl=kstart,kstop
         zdtlw(jl,jk)=0._JPRB
         plwnet(jl,jk)=0._JPRB
      ENDDO
      ENDDO

!     ----------------------------------------------------------------
!     Determination of sfc downwelling longwave radiation "pslwdn(jl)"
!     at the surface. At first a cloud free contribution is calculated
!     in a loop over all model layers.
!     To be consistent with the computation of "heating from ground"
!     in the lowest layer, compute the contribution of the lowest
!     layer to the downward flux at the surface separately
!     ----------------------------------------------------------------

      DO jl=kstart,kstop
         pslwdn(jl) = zbb(jl,klevp1)*(zemiqb(jl,klev)-zemiqb(jl,klevp1))
         zlwdnclo(jl) = pslwdn(jl)
      ENDDO

      DO jk=klev-1,1,-1
         jkp1=jk+1

         DO jl=kstart,kstop
            pslwdn(jl)=pslwdn(jl) + 0.5_JPRB*( zbb(jl,jk)+zbb(jl,jkp1) )  &
     &               *(zemiqb(jl,jk) - zemiqb(jl,jkp1) )
!clear sky diagnostic at the surface level (note that zcsur1_wv may include LW aerol effects)
            pslwcle(jl)=pslwdn(jl)+zcsur1_wv(jl) 

!     Calculate clear sky emission below cloud base

           IF(jk >= (icovu(jl,klevp1)))THEN
            zlwdnclo(jl)=zlwdnclo(jl) + 0.5_JPRB*( zbb(jl,jk)+zbb(jl,jkp1) )  &
     &                                * ( zemiqb(jl,jk) - zemiqb(jl,jkp1) )
           ENDIF

         ENDDO
      ENDDO   !jk

      DO JL=KSTART,KSTOP

         pslwdn(jl)=(1._JPRB-zefcovu(jl,klevp1))*pslwcle(jl) + &
     &              zefcovu(jl,klevp1)*( zlwdnclo(jl) + &
     &                                   zcsur1_wv(jl)* &
     &                             (zcsur1_prof-(zcsur1_prof/ &
     &                    (1._JPRB+(ph(jl,klev+1)-pf(jl,icldbot(jl)) / &
     &                             ph(jl,klev+1))*zcsur1_prow))) ) 

!alternative without prow-prof:
!         pslwdn(jl)=(1._JPRB-zefcovu(jl,klevp1))*         &
!     &              (pslwdn(jl) + zcsur1_wv(jl)) +        &
!     &              zefcovu(jl,klevp1)*( zlwdnclo(jl)      &
!     &                                + zcsur1_wv(jl))    
!
!
        zrad=zbb(jl,klevp1)
        zemi=MIN( zlwdnclo(jl)/zrad, 1._JPRB )
        pslwdn(jl)=pslwdn(jl)+csur3*(1._JPRB-zemi)*zefcovu(jl,klevp1) &
     &             *zbb(jl,icovu(jl,klevp1)+1)

!         Upward surface radiation 'zfluxsur' as a source for
!         heating the atmosphere.

        zfluxsur(jl)=zslwup(jl) + (1._jprb -pemsurf(jl))*pslwdn(jl)

!naerhs=0: aerosol IOP by KPNielsen (KPN) for LW/SW
!          (only for testing, not recommended!)
!naerhs=1: Hannu Savijarvi (HS) aerosol coefficients for LW/SW
!          (default for hlradia)
!naerhs=2: aerosol SW IOP by KPN, LW coeff by HS

!====== Aerosol LW effects start =======

     do jk=1,klev
        zdtae(jl,jk)=0._jprb
     enddo  
 
     IF (NAER.EQ.1.AND.NAERHS.EQ.0) THEN

!     -----------------------------------------------------------------
!     Make appropriate constraints on aerosol 
!     LW absorption and transmission calculated by aero_rt
!     -----------------------------------------------------------------
      
        zalwa(jl) =min( zalwa(jl),  1.0_jprb -zemiqb(jl,iatop(jl)) )
        zalwt(jl) =max( zalwt(jl),  1.0_jprb -zalwa(jl) -0.10_jprb )
        zalwa2(jl)=min( zalwa2(jl), 1.0_jprb -zemiqb(jl,iatop2(jl)) )
        zalwt2(jl)=max( zalwt2(jl), 1.0_jprb -zalwa2(jl) -0.10_jprb )
        zalwa3(jl)=min( zalwa3(jl), 1.0_jprb -max((1.0_jprb-zeps),zemiqu(jl,iabot3(jl)+1)) )
        zalwt3(jl)=max( zalwt3(jl), 1.0_jprb -zalwa3(jl) -0.10_jprb )

        zbbeff (jl)=0.0_jprb
        zbbeff2 (jl)=0.0_jprb

        zaerosum(jl)=0.0_jprb
        zbbprod (jl)=0.0_jprb
        DO jk=iatop(jl),iabot(jl)
            zaerosum(jl) = zaerosum(jl) + zaero2d(jl,jk)
            zbbprod(jl) = zbbprod(jl)  + zbb(jl,jk)*zaero2d(jl,jk)
        ENDDO
        if (zaerosum(jl).gt.zeps) zbbeff(jl) = zbbprod(jl) / zaerosum(jl) 

        zaerosum(jl)=0.0_jprb
        zbbprod (jl)=0.0_jprb
        DO jk=iatop2(jl),iabot2(jl)
          zaerosum(jl) = zaerosum(jl) + zaero2d(jl,jk)
          zbbprod(jl)  = zbbprod(jl) + zbb(jl,jk)*zaero2d(jl,jk)
        ENDDO
        if (zaerosum(jl).gt.zeps) zbbeff2(jl) = zbbprod(jl) / zaerosum(jl) 

!       Downward longwave radiation with inclusion of aerosol effects  
!       -----------------------------------------------------------------

        zmultiple(jl)=1._jprb/  &
     &  ( 1._jprb -(1._jprb -zalwt(jl) -zalwa(jl)) &
     &  *(1._jprb -pemsurf(jl))) 
        zmultiple2(jl)=1._jprb/ &
     &  ( 1._jprb -(1._jprb -zalwt2(jl) +zalwa2(jl)) &
     & *( 1._jprb -pemsurf(jl)))

!       below clouds
!       -----------------------------------------------------------------
        pslwdn(jl) = pslwdn(jl)                                  &
     &             + (1._jprb -(1._jprb - pemsurf(jl))*zmultiple2(jl) )    &
     &             * zefcovu(jl,klevp1)                          &
     &             * zalwa2(jl)*zbbeff2(jl)  

!       clear sky 
!       -----------------------------------------------------------------
        pslwdn(jl)= pslwdn(jl)                                       &
     &            + (1._jprb -(1._jprb - pemsurf(jl))*zmultiple(jl)) &   
     &            * (1._jprb -zefcovu(jl,klevp1))                    &
     &            * zalwa(jl)*zbbeff(jl)
     
        zslwup(jl)= zslwup(jl) * (  zefcovu(jl,klevp1)* &
     &  (1._jprb -( 1._jprb -zalwt2(jl) -zalwa2(jl))*zmultiple2(jl) ) + &
     &  (1._jprb - zefcovu(jl,klevp1))* &
     &  (1._jprb -( 1._jprb - zalwt(jl) -zalwa(jl))*zmultiple(jl) ) )

!       clear sky diagnostic lwdn with aerosol effect:
        pslwcle(jl)=pslwcle(jl)+zalwa(jl)*zbbeff(jl)

      ENDIF ! aerosol requested
      ENDDO ! jl 


!      ---------------------------------------------------------------
!     Compute aerosol heating rates in all model layers and pslwnet
!     ---------------------------------------------------------------

      IF (NAER.EQ.1.AND.NAERHS.EQ.0) THEN
        do jl=kstart,kstop

!         aerosol heating for clear air part of the atmosphere

          z11(jl)=zfluxsur(jl)*zalwt(jl)
          z12(jl)=0.5_jprb*( zbb(jl,iabot(jl)) +  &
     &            zbb(jl,iatop(jl)))*zalwa(jl)
          z13(jl)=zemiqu(jl,iatop(jl))*zbb(jl,iatop(jl))
          z14(jl)= zemiqu(jl,iatop(jl))*zbb(jl,iatop(jl))*zalwt(jl)*  &
     &         (1._jprb -(1._jprb -pemsurf(jl))*zmultiple(jl) ) 
          z15(jl)= zalwa(jl)*0.5_jprb*( zbb(jl,iabot(jl)) +  &
     &             zbb(jl,iatop(jl))) &
     &             *( 1._jprb -zmultiple(jl)*(1._jprb -pemsurf(jl) ) ) 
          z16(jl)= zfluxsur(jl)*(1._jprb -zmultiple(jl)*  &
     &    (1._jprb - zalwa(jl) -zalwt(jl)))

!         aerosol heating below clouds   

          z21(jl)=zfluxsur(jl)*zalwt2(jl)
          z22(jl)=0.5_jprb*( zbb(jl,iabot2(jl)) +zbb(jl,iatop2(jl)))*zalwa2(jl) 
          z23(jl)=zbb(jl,icldbot(jl))
          z24(jl)=z23(jl)*zalwt2(jl)*  &
     &    (1._jprb -(1._jprb -pemsurf(jl))*zmultiple2(jl) ) 
          z25(jl)=z22(jl)*(1._jprb -(1._jprb -pemsurf(jl))*zmultiple2(jl) )
          z26(jl)=zfluxsur(jl)*(1._jprb -zmultiple2(jl)*  &
     &    (1._jprb - zalwa2(jl) -zalwt2(jl)))
          
!         aerosol heating above clouds

          z31(jl)=zbb( jl,icldtop(jl) )*zalwt3(jl)
          z32(jl)=0.5_jprb*( zbb(jl,iabot3(jl)) +zbb(jl,iatop3(jl)))*zalwa3(jl)
          z33(jl)=zemiqu(jl,iatop3(jl))*zbb(jl,iatop3(jl))
          z34(jl)=z33(jl)*zalwt3(jl)
          z35(jl)=z33(jl)
          z36(jl)=zbb( jl,icldtop(jl) )*( zalwa3(jl) +zalwt3(jl) )

        ENDDO ! jl 

        do jk=1,klev
          do jl=kstart,kstop

          if( (jk >=iatop(jl)).and.(jk <= iabot(jl)) ) then
            zdtae(jl,jk)= zdtae(jl,jk) +(1._jprb -zefcovu(jl,klevp1))*  &
     &      (z13(jl) -z11(jl) -z12(jl) -z14(jl) -z15(jl) +z16(jl))/     &
     &      ( ph(jl,iabot(jl)+1) -ph(jl,iatop(jl)) ) 
          endif 
     
          if( jk > icldbot(jl) ) then
            zdtae(jl,jk)= zdtae(jl,jk) + zefcovu(jl,klevp1)*           &
     &      (z23(jl) -z21(jl) -z22(jl) -z24(jl) -z25(jl) +z26(jl))/    &
     &      ( ph(jl,iabot2(jl)+1) -ph(jl,icldbot(jl)+1) ) 
          endif 

          if( jk < icldtop(jl) ) then
            zdtae(jl,jk)= zdtae(jl,jk) + zefcovu(jl,klevp1)*           &
     &      (z33(jl) -z31(jl) -z32(jl) -z34(jl) -z35(jl) + z36(jl))/    &
     &      ( ph(jl,icldtop(jl)) -pf(jl,iatop3(jl)) )
          endif 

          zdtae(jl,jk)=zdtae(jl,jk)*zgrrcp

         ENDDO  ! JK
      ENDDO ! JL 

   ENDIF
!  end of aerosol LW by KPN when NAERHS=0 (only for testing!)
!     ---------------------------------------------------------------
!     Compute infrared heating effect of all layers except the upper-
!     most and the lowest one. The heating rate consists of the fol-
!     lowing terms "zq1,zq2,zq3,zq4" described below.
!     ---------------------------------------------------------------

      DO jk=klevm1,2,-1
         jkm1=jk-1
         jkp1=jk+1
         DO jl=kstart,kstop
            zzefcov=ztmpcov(jl)
            zemi=MAX( ptotcov(jl,jkp1)*zemtotb(jl,jkp1),  &
     &           zefcov(jl,jkp1) )
            IF( zemi >= ztmpcov(jl) ) THEN
              icldmax(jl)=jkp1
              zzefcov=zemi
              ztmpcov(jl)=zemi
            ENDIF

!           ------------------------------------------------------------
!           "zq1" is the flux difference across the clear fraction of
!           the layer with no overlying clouds.
!           ------------------------------------------------------------
            zw1=1._JPRB-MAX( zefcov(jl,jk),zefcovu(jl,jk) )
            zt=0.5_JPRB*(zbb(jl,jk) +zbb(jl,jkp1))
            zfls=(zslwup(jl)-zt)*(zemiqb(jl,jk)-zemiqb(jl,jkp1))

            zq=zt*(zemiqu(jl,jk)-zemiqu(jl,jkp1))  &
     &        -zcadd(jk)*pdpf(jl,jk)/zgrrcp
            zq1=zw1*( zq +zfls )
!           ------------------------------------------------------------
!           "zq2" is the flux difference across the clear fraction of
!           the layer with overlying clouds.
!           ------------------------------------------------------------
            zw2=MAX( zefcovu(jl,jk) -zefcov(jl,jk),0._JPRB )
            zw3=MIN( MAX( zzefcov-zefcov(jl,jk), 0._JPRB), zw2 )
            zf2=MIN( (ph(jl,jk) -ph(jl,icovu(jl,jk)+1))/cpc, 1._JPRB )
            zq2=zw2*zq*zf2 + (zw2-zw3)*zfls
!           ------------------------------------------------------------
!           "zq3" is the flux difference across the cloudy fraction of
!           the layer with no overlying clouds.
!           ------------------------------------------------------------
            zw4=MAX( zefcov(jl,jk)-zefcovu(jl,jk), 0._JPRB )
            zw5=MIN( zefcov(jl,jkp1),zefcov(jl,jk) )
            zw6=MAX( zw5-zefcovu(jl,jk), 0._JPRB )
            zw7=MIN( zzefcov,zefcov(jl,jk) )
            zw8=MAX( zw7-zefcovu(jl,jk),0._JPRB )

            zf3=MIN( cpf/((ph(jl,icldmax(jl))-ph(jl,jkp1))+zeps),1._JPRB )
            zdif3=zbb(jl,icldmax(jl)) -zbb(jl,jkp1)
            zf4=MIN( cpf/(ph(jl,klevp1)-ph(jl,jkp1)+zeps),1._JPRB )
            zdif4=zslwup(jl) -zbb(jl,jkp1)

            zq3=zw4*( -zbb(jl,jk) +0.5_JPRB*(zbb(jl,jk) +zbb(jl,jkm1))  &
     &          *zemiqu(jl,jk) +zcsur1_wv(jl)*phybh(jk))
            zq3=zq3 + (zw8-zw6)*zdif3*(zf3+zdfrac(jl,jkp1)*(1.-zf3))
            zq3=zq3 + (zw4-zw8)*zdif4*(zf4+zdfrac(jl,jkp1)*(1.-zf4))
!           ------------------------------------------------------------
!           "zq4" is the flux difference across the cloudy fraction of
!           the layer with overlying clouds.
!           ------------------------------------------------------------
            zw6=MIN( zefcovu(jl,jk), zefcov(jl,jk) )
            zw7=MIN(MIN( zzefcov,zefcov(jl,jk) ),zefcovu(jl,jk) )
            zw8=MAX( zw6 -zefcov(jl,jkm1) ,0._JPRB )
            zw9=MAX( zw7 -zefcov(jl,jkp1), 0._JPRB )
            zf1=MIN( cpf/(ph(jl,jk)-ph(jl,icovu(jl,jk)+1)+zeps),1._JPRB )
            zdif1=zbb(jl,icovu(jl,jk)+1) -zbb(jl,jk)

            zq4=zw8*zdif1*( zf1 +zdfrac(jl,jkm1)*(1._JPRB-zf1) )
            zq4=zq4 + zw9*zdif3*( zf3 +zdfrac(jl,jkp1)*(1._JPRB-zf3) )
            zq4=zq4 + (zw6-zw7)*zdif4*( zf4+zdfrac(jl,jkp1)*(1._JPRB-zf4) )

!           -----------------------------------------------------------
!           Infrared heating rate "zdtlw(jl,jk) in layer "jk" due to
!           all terms zq1, zq2, zq3 and zq4
!           Second, add heating term 'zdtae' from aerosols 
!           -----------------------------------------------------------
            zdtlw(jl,jk)=zgrrcp*( zq1 +zq2 + zq3 + zq4 )/pdpf(jl,jk)
           
            zdtlw(jl,jk)=zdtlw(jl,jk) +zdtae(jl,jk) 

        ENDDO
      ENDDO

!     ---------------------------------------------------------------
!     Temperature tendencies of uppermost layer and of lowest model
!     layer.
!     ---------------------------------------------------------------

      DO jl=kstart,kstop
        zdtlw(jl,1)=0.5_JPRB*(zbb(jl,1)+zbb(jl,2))* &
     &              (zemiqu(jl,1)-zemiqu(jl,2))  &
     &              *zgrrcp/(pdpf(jl,1)+zeps)
!       -------------------------------------------------------------
        zw1=1._JPRB-MAX( zefcov(jl,klev),zefcovu(jl,klev) )
        zt=zbb(jl,klevp1)
        zfls=(zslwup(jl)-zt)*(zemiqb(jl,klev)-zemiqb(jl,klevp1))

        zq=zt*(zemiqu(jl,klev)-zemiqu(jl,klevp1))  &
     &        -zcadd(klev)*pdpf(jl,klev)/zgrrcp
        zq1=zw1*( zq +zfls )
!       -------------------------------------------------------------
        zw2=MAX( zefcovu(jl,klev) -zefcov(jl,klev), 0._JPRB )
        zf2=MIN( (ph(jl,klev) -ph(jl,icovu(jl,klev)+1))/cpc, 1._JPRB )
        zq2=zw2*( zq*zf2 + zfls )
!       -------------------------------------------------------------
        zw4=MAX( zefcov(jl,klev) -zefcovu(jl,klev), 0._JPRB )

!       The empirical correction for e-type continuum is no longer needed!

        zq3=zw4*( -zbb(jl,klev) +0.5_JPRB*( zbb(jl,klev) +zbb(jl,klevm1))  &
     &       *zemiqu(jl,klev) + zcsur1_wv(jl)*phybh(klev) - zbb(jl,klevp1) &
     &       +zslwup(jl))

!       -------------------------------------------------------------
        zw6=MIN( zefcovu(jl,klev), zefcov(jl,klev) )
        zw9=MAX( zw6 -zefcov(jl,klevm1), 0._JPRB )
        zf1=MIN( cpf/(ph(jl,klev)-ph(jl,icovu(jl,klev)+1)+zeps),1._JPRB )
        zdif1=zbb(jl,icovu(jl,klev)+1) -zbb(jl,klev)

        zq4=zw9*zdif1*(zf1 +zdfrac(jl,klevm1)*(1._JPRB-zf1))
        zq4= zq4 + zw6*( zslwup(jl) -zbb(jl,klevp1) )

!       -------------------------------------------------------------

        zdtlw(jl,klev)=zgrrcp*( zq1 + zq2 + zq3 + zq4 )/pdpf(jl,klev)

!       Add heating rate 'zdtae' from aerosols 
        zdtlw(jl,klev)=zdtlw(jl,klev) +zdtae(jl,klev)

!       Finally, surface net LW including the possible aerosol effect
!        pslwnet(jl)=pemsurf(jl)*pslwdn(jl)-zslwup(jl)
        pslwnet(jl)=pemsurf(jl)*pslwdn(jl)-zfluxsur(jl)
!
      ENDDO

      IF (LMUSCLFA) THEN
          CALL WRSCMR(NMUSCLFA,'ZEFCOV ',ZEFCOV,KHOR,KLEV)
          CALL WRSCMR(NMUSCLFA,'ZEFCOVU',ZEFCOVU,KHOR,KLEV)
          CALL WRSCMR(NMUSCLFA,'ZSLWUP ',ZSLWUP,1,1)
          CALL WRSCMR(NMUSCLFA,'PSLWDN ',PSLWDN,1,1)
          CALL WRSCMR(NMUSCLFA,'PEMSURF',PEMSURF,1,1)
          CALL WRSCMR(NMUSCLFA,'PSLWNET',PSLWNET,1,1)
      ENDIF

!     ==============================================================

!     ===================
!     Shortwave radiation
!     ===================

      DO jl=kstart,kstop
        zfstopc(jl)=0._JPRB
        zfstopa(jl)=0._JPRB
        zsumtaua(jl)=0._JPRB
        psswnet(jl)=0._JPRB
        ptswnet(jl)=0._JPRB
        ptswdn(jl)=0._JPRB
        psser(jl)=0._JPRB 
        DO jk=1,klev+1
           pswnet(jl,jk)=0._JPRB
           zdtsw(jl,jk)=0._JPRB
        ENDDO
      ENDDO

!     Initialize horizontal arrays
!     ----------------------------
      DO jl=kstart,kstop
        zsumcwi(jl)=0._JPRB
        ztrans(jl)=1._JPRB
        zcloabs(jl)=0._JPRB
      ENDDO

!     ------------------------------------------------------
!     Recalculate effective radius for SW calculations (zresw)
!     ------------------------------------------------------
        DO jl=kstart,kstop
           zrewsum=0._JPRB
           zreqsum=0._JPRB
           zweisum=0._JPRB

           DO jk=1,klev

              jkm1=MAX(1,jk-1)

              zreq(jl,jk)=a1*zreice(jl,jk)+a2*zscos(jl)+a3
              zwei=pcice(jl,jk)*pdpf(jl,jk)
              zreqsum=zreqsum+zwei*zreq(jl,jk)
              zweisum=zweisum+zwei
              zwei=pclq(jl,jk)*pdpf(jl,jk)
              zrewsum=zrewsum+zwei*zreliq(jl,jk)
              zweisum=zweisum+zwei
              
!Minimum water path length CQPMIN=2.E-5_JPRB
              IF (zweisum > cqpmin) THEN
                 zresw(jl,jk)=(zreqsum+zrewsum)/zweisum
              ELSE
                 zresw(jl,jk)=0._JPRB
              ENDIF

              IF ((pclq(jl,jk)+pcice(jl,jk)) > 1.0E-08_JPRB) THEN
                 zresw(jl,jk)=MAX(remn,zresw(jl,jk))
              ELSE
                 zresw(jl,jk)=MAX(remn,zresw(jl,jkm1))
              ENDIF
           ENDDO

           psser(jl)=zresw(jl,klev)
        ENDDO

!overwrite if NRADIP=0 or NRADLP=9!
!!!!!!!!!!
!for hardcoding ice give in namelist nradip = 0
        IF (NRADIP == 0) THEN  
           DO jl=kstart, kstop
              DO jk=1,klev 
                 zreice(jl,jk)=50.0_JPRB  
                 zresw(jl,jk)=a1*zreice(jl,jk)+a2*zscos(jl)+a3
                 psser(jl)=zresw(jl,jk)
              ENDDO
           ENDDO
        ENDIF
!
!for hardcoding liquid give in namelist nradlp = 9
       IF (NRADLP == 9) THEN  
          DO jl=kstart, kstop
             DO jk=1,klev 
                zreliq(jl,jk)=8.8_JPRB  
                zresw(jl,jk)=zreliq(jl,jk)
                psser(jl)=zresw(jl,jk)
             ENDDO
          ENDDO
        ENDIF

!note NRADLP does not influence in hlradia when !=9, but influences in ecradia

   IF (LMUSCLFA) THEN
      CALL WRSCMR(NMUSCLFA,'PSSER ',PSSER,KHOR,1)     
      CALL WRSCMR(NMUSCLFA,'ZRESW ',ZRESW,KHOR,KLEV)     
      CALL WRSCMR(NMUSCLFA,'PTOTCOV',PTOTCOV,KHOR,KLEV)
      CALL WRSCMR(NMUSCLFA,'PCLQ',PCLQ,KHOR,KLEV)
      CALL WRSCMR(NMUSCLFA,'PCICE',PCICE,KHOR,KLEV)
      CALL WRSCMR(NMUSCLFA,'ZCWIN',ZCWIN,KHOR,KLEV)
      CALL WRSCMR(NMUSCLFA,'ZREICE-HL ',ZREICE,KHOR,KLEV)
      CALL WRSCMR(NMUSCLFA,'ZRELIQ-HL ',ZRELIQ,KHOR,KLEV)
   ENDIF

!     Compute downward solar flux "zfstopc(jl)" at the top of
!     the uppermost cloud layer and "zfstopa(jl)" at the top of the 
!     aerosol layer.
!     ------------------------------------------------------
      DO jl=kstart,kstop
        IF( icldtop(jl) < klev .and. icldbot(jl) > 1 ) THEN
 
! Define zalbr from cloud properties
! Calculation copied here from trans/abs calculations below
 
          DO jk=icldtop(jl),icldbot(jl)
             zsumcwi(jl)=zsumcwi(jl)+zcwin(jl,jk)
          ENDDO
          ztrc=(b13a*zresw(jl,icldbot(jl))+b13b)*(zscos(jl)+b14)
          ztrc=MIN(1._JPRB,ztrc/(ztrc+zsumcwi(jl)))
          zabs2=(b10a*zresw(jl,icldbot(jl))+b10b)*(zscos(jl)  &
     &         +b11)*LOG(1._JPRB+b12*zsumcwi(jl))
          zalbr=MAX(1._JPRB-ztrc-zabs2,0._JPRB)
          zsumcwi(jl)=0._JPRB
          zuzc=zqpath(jl,icldtop(jl))/zscos(jl)
          zusq=zuzc**zusqpow
          zfstopc(jl)=psa*zscos(jl)*(1._JPRB-zabso3/SQRT(zscos(jl)) &
     &               -zabswv*caak*zusq -zcdpr*pf(jl,icldtop(jl)-1)  &
     &               *( 0.28_JPRB/(1._JPRB+6.43_JPRB*zscos(jl))     &
     &               -zbluesky*zalbr ) )*zaswt3(jl)

        ELSE
          zfstopc(jl)=psa*zscosre(jl)
        ENDIF

        zuzc=zqpath(jl,iatop(jl))/zscos(jl)
        zusq=zuzc**zusqpow
        zfstopa(jl)=psa*zscos(jl)*(1._JPRB-zabso3/SQRT(zscos(jl)) &
     &             -zabswv*zusq - pf(jl,iatop(jl)-1)/cpsref        &
     &             *( 0.28_JPRB/(1._JPRB+6.43_JPRB*zscos(jl)) ) )
        zfstopa(jl)=MAX(0._JPRB,zfstopa(jl))
        zfstopc(jl)=MAX(0._JPRB,zfstopc(jl))
      ENDDO

!     Solar radiative heating by H2O-absorption (gas+cloud droplets);
!     start main loops:
!     ------------------------------------------------------
      DO jk=1,klev
         jkp1=jk+1

         DO jl=kstart,kstop
!           ----------------------------------------------------------
!           Clear sky part as in Savijaervi (J. Appl. Meteor. 1990)
!           ( correction by BHS,i.e. multiplication of "zdtcle"
!           by zscos(jl) to produce correct effect per unit area.
!           ----------------------------------------------------------
            zpath=0.5_JPRB*( zqpath(jl,jkp1) + zqpath(jl,jk) )
            zrbpath=zqpath(jl,klevp1)/zscos(jl)
            zrpath=0.5_JPRB*crefrad*( zqbpath(jl,jkp1) + zqbpath(jl,jk) ) &
     &             +zrbpath

            IF ( zpath < cpatsh ) THEN
!           --------------------------
! In dry case exponents for incoming radiation and 'shtab' for
! reflected radiation

               zw1=caadry*(zpath/zscos(jl))**(-cbbdry)
               itabr=NINT( 200._JPRB*zrpath )
               itabr=MAX0( MIN0(itabr,ntabm),1 )
               zdtcle=psa*csac*zzq(jl,jk)*pf(jl,jk)*                    &
     &              (                                                   &
     &              zw1                                                 &
     &              +caahum*palbedp(jl)*crefrad*zscos(jl)*shtab(itabr)  &
     &              )                                                   &
     &              +1.7E-06_JPRB*zscos03(jl)
            ELSE

!In humid case 'shtab' for incoming and reflected radiation

              itab=NINT( 200._JPRB*zpath/zscos(jl) )
              itab=MAX0(MIN0( itab,ntabm ),1 )
              itabr=NINT( 200._JPRB*zrpath )
              itabr=MAX0( MIN0(itabr,ntabm),1 )
              zdtcle=psa*csac*zzq(jl,jk)*pf(jl,jk)*caahum*        &
     &             (                                              &
     &              shtab(itab)                                   &
     &              +palbedp(jl)*crefrad*zscos(jl)*shtab(itabr)   &
     &             )                                              &
     &             +1.7E-06_JPRB*zscos03(jl)
            ENDIF

! Add stratospheric ozone absorption to clear-sky SW heating
            zdtcle = zdtcle+zabso3*psa*SQRT(zscos(jl))*zgrrcp  &
     &           *zfabso3(jk)/(pdpf(jl,jk)+zeps)

! Add aerosol absorption to clear-sky SW heating
            zdtcle = zdtcle + &
     &               zfstopa(jl)*EXP(-zsumtaua(jl)/zscos(jl))*zgrrcp/ &
     &               ( pdpf(jl,jk)+zeps )* &
     &               ( 1.-EXP(-zaswtaua(jl,jk)/zscos(jl)) )
            zsumtaua(jl) = zsumtaua(jl) + zaswtaua(jl,jk)

!     Cloud absorption and transmission, dependent on effective radius
!     ----------------------------------------------------------------

!----------------------------------------------------------------------
! Cloud inhomogeneity regulated by constant zswinh
! Multiplying here only affects SW transmission and absorption

            zcwin(jl,jk)=zswinh*zcwin(jl,jk)

! zcovmax above the level in question:
            IF ( ptotcov(jl,jk) > zcovmax(jl) + zeps ) THEN
                 zcovmax(jl)    = ptotcov(jl,jk)
            ENDIF

            ztran=ztrans(jl)
            zzdtcle=zdtcle*zcovmax(jl)*ztran
!----------------------------------------------------------------------

            zcloabs(jl)=(b10a*zresw(jl,jk)+b10b)*(zscos(jl)+b11) &
     &           *LOG(1._JPRB+b12*zsumcwi(jl))
            zsumcwi(jl)=zsumcwi(jl)+ptotcov(jl,jk)*zcwin(jl,jk)  &
     &           /(zcovmax(jl) +zeps)
            zabs2=(b10a*zresw(jl,jk)+b10b)*(zscos(jl)+b11)       &
     &           *LOG(1._JPRB+b12*zsumcwi(jl))
            zw1=MAX(0._JPRB,zabs2-zcloabs(jl))

            IF (zscosre(jl) <= 0) THEN
               zdtsw(jl,jk)=0._JPRB
            ELSE
               zdtsw(jl,jk)=zgrrcp / (pdpf(jl,jk)+zeps)      &
     &              * zcovmax(jl)  * zfstopc(jl)             &
! cloud absorption and aerosol absorption in clouds:
     &              * ( zw1 + ( 1._JPRB - EXP(-zaswtaua(jl,jk)/zscos(jl)) ) ) &
! transmission through cloud and clear sky:
     &              +   zzdtcle   + zdtcle*( 1._JPRB - zcovmax(jl) )
            ENDIF

            ztrc=(b13a*zresw(jl,jk)+b13b)*(zscos(jl)+b14)
            ztrans(jl)=MIN( 1._JPRB,ztrc/(ztrc+zsumcwi(jl)) )
            zabc=ztran-ztrans(jl)
            zabc=MAX( zabc, ztran*zdtcle*pdpf(jl,jk)/      &
     &           (zgrrcp*zfstopc(jl)+zeps) )
            ztrans(jl)=MIN( 1.0_JPRB, MAX( ztran-zabc, 0.0_JPRB ) )

            ztrans(jl)=MIN(ztrans(jl),ztran)
            !stored for next level in loop over jk

            IF( jk == klev ) THEN
! ----------------------------------------------------------
! Net surface shortwave radiative flux density at the ground
! The diffuse radiation in clouds should not equal the global
! for optically thin clouds. A direct radiation is computed 
! by using optical property for scattering of direct solar
! beam (applicable to visual wavelengths).
! ----------------------------------------------------------

              zalb = (1._JPRB-zcovmax(jl)) * palbedp(jl)               &
     &                      + zcovmax(jl)  * palbedd(jl)

!             zuzc=SQRT( zqpath(jl,klevp1)/zscos(jl) )
!             zusq=SQRT( zuzc )
              
!!!zaswr(jl)=0.05
              zuzc=zqpath(jl,klevp1)/zscos(jl)
              zusq=zuzc**zusqpow
              zclearsfc=psa*zscos(jl)*(1._JPRB -zabso3/SQRT(zscos(jl)) &
     &                 -zabswv*caak*zusq -zcdpr*pf(jl,klev)            &
     &                 *( 0.28_JPRB/(1._JPRB +6.43_JPRB*zscos(jl))     &
     &                 -zbluesky*palbedp(jl)))*zaswt(jl)               &
     &                 /(1._JPRB-zaswr(jl)*palbedd(jl))
! KPN: The last factor gives multiple reflections below the aerosols.

! test output of clear sky components without aerosol effect:
          zusqjl(jl) = zusq
          zabsoz(jl) = psa*zscos(jl)*zabso3/SQRT(zscos(jl)) 
          zabsqv(jl) = psa*zscos(jl)*zabswv*zusq
          zzrscaled  = psa*zscos(jl)*zcdpr*pf(jl,klev)/cask
          zraylost(jl) = zzrscaled*(0.28_JPRB/(1._JPRB+6.43_JPRB*zscos(jl)))
          zraygain(jl) = zzrscaled*zbluesky*palbedp(jl)
          clswblack(jl) = psa*zscos(jl)-zabsoz(jl)-zabsqv(jl)-zraylost(jl)
          cleswglob(jl) = clswblack(jl)+zraygain(jl)
! Diffuse clear sky radiation according to Paltridge-Platt-Savijarvi 
! multiplied with total aerosol transmission + aerosol diffuse transmission. 
! This is independent of the above formulation of the global clear sky 
! (zclearsfc) where Rayleigh scattering is subtracted from the TOA flux.
!
! Direct clear sky radiation as the difference between clear sky global and
! clear sky diffuse

               if (zscosre(jl) > cosmin) then
                  zflxadf= zfstopa(jl)*zaswtd(jl)                     &
     &                 +  70.0_JPRB*zaswt(jl)*ph(jl,klevp1)/101300. &
     &                 * ( 1.0_JPRB-exp(-2.5_JPRB*asin(zscos(jl)))) &
     &                 +  zraygain(jl)                              &
     &                 +  cleswglob(jl)*zaswr(jl)*palbedd(jl)       &
     &                 /  (1.0_JPRB-zaswr(jl)*palbedd(jl))         
                  zflxadi=zclearsfc-zflxadf
              endif
              zflxadf=max(0._jprb,min( zflxadf, zclearsfc ))
              zflxadi=max(0._jprb,min( zflxadi, zclearsfc ))

! Total through cloud

              ztrans(jl)=ztrans(jl)*zaswt(jl)/zaswt2(jl)/zaswt3(jl)
              zflxcld= zfstopc(jl)*ztrans(jl)*zaswt2(jl)/              &
     &                 (1._JPRB -palbedd(jl)*                          &
     &                 (1._JPRB-ztrans(jl)*zaswt2(jl))*zapr)
              zflxcld=max(0._jprb,min( zflxcld, zclearsfc ))
!
! Direct radiation can penetrate optically thin clouds !
              ztausca=zxtinc*zsumcwi(jl)/(ckilgr*(zscos(jl)+zeps)*     &
     &                zresw(jl,klev))
              zflxcdi=(zfstopc(jl)                                     &
     &               - zflxadf*pf(jl,icldtop(jl))/101300.0_JPRB)       &
     &               * exp(-ztausca/zscos(jl))                         &
     &               /(1._JPRB+(ztausca/213.75_JPRB)**.5_JPRB)         &
     &               * zaswt2(jl)
              zflxcdi=MAX( 0.0_JPRB, MIN( zflxcdi, zflxcld ) )
!
! Diffuse through cloud
              zflxcdf=zflxcld-zflxcdi

!     The resulting downward diffuse surface radiation (psswdf)
!     is obtained as linear combination of cloud free (first 
!     terms) and cloudy part (second terms) respectively.

              zflxadf=(1._JPRB-zcovmax(jl))* zflxadf
              zflxadi=(1._JPRB-zcovmax(jl))* zflxadi
              zflxcdf=zcovmax(jl)*zflxcdf
              zflxcdi=zcovmax(jl)*zflxcdi
              zswcle(jl)=zflxadf+zflxadi
              zswclo(jl)=zflxcdf+zflxcdi
              psswdf(jl)=zflxadf+zflxcdf
              zsswdi(jl)=zflxadi+zflxcdi
              psswdn(jl)=zsswdi(jl)+psswdf(jl) 
              psswnet(jl)=(1._JPRB-zalb)*psswdn(jl)
           ENDIF
           ! of the lowest level

        ENDDO
        ! of horizontal jl        
     ENDDO
     ! of vertical jk
     
     ! diagnostic clear sky global
     ! i.e. what would the flux be if there were no clouds:

     if (naer == 1) then
     ! with aerosol
        DO JL=KSTART,KSTOP
           psswcle(jl)=cleswglob(jl)          &
                &                   *zaswt(jl)/(1._JPRB-zaswr(jl)*palbedd(jl))
           psswcle(jl)=max(psswcle(jl),psswdn(jl))
        ENDDO
     else          
     ! without aerosol:
        DO JL=KSTART,KSTOP
           psswcle(jl)=cleswglob(jl)
           psswcle(jl)=max(psswcle(jl),psswdn(jl))
        ENDDO
     endif

     IF (LMUSCLFA) THEN
         CALL WRSCMR(NMUSCLFA,'ZABSOZ',  ZABSOZ,1,1)
         CALL WRSCMR(NMUSCLFA,'ZABSQV',  ZABSQV,1,1)
         CALL WRSCMR(NMUSCLFA,'ZRAYLOST',ZRAYLOST,1,1)
         CALL WRSCMR(NMUSCLFA,'ZRAYGAIN',ZRAYGAIN,1,1)
         CALL WRSCMR(NMUSCLFA,'CLESWG' , CLESWGLOB,1,1)
         CALL WRSCMR(NMUSCLFA,'PSSWCLE', PSSWCLE,1,1)
         CALL WRSCMR(NMUSCLFA,'PSLWCLE', PSLWCLE,1,1)
         CALL WRSCMR(NMUSCLFA,'ZFSTOPA', ZFSTOPA,1,1)
         CALL WRSCMR(NMUSCLFA,'ZSSWDI' , ZSSWDI,1,1)
         CALL WRSCMR(NMUSCLFA,'PSSWDF' , PSSWDF,1,1)
         CALL WRSCMR(NMUSCLFA,'PSSWDN' , PSSWDN,1,1)
         CALL WRSCMR(NMUSCLFA,'PSSWNET', PSSWNET,1,1)
         CALL WRSCMR(NMUSCLFA,'ZCOVMAX', ZCOVMAX,1,1)
         CALL WRSCMR(NMUSCLFA,'ZSWCLE' , ZSWCLE,1,1)
         CALL WRSCMR(NMUSCLFA,'ZSWCLO' , ZSWCLO,1,1)
         CALL WRSCMR(NMUSCLFA,'ZASWT'  , ZASWT,1,1)
         CALL WRSCMR(NMUSCLFA,'ZASWR'  , ZASWR,1,1)
         CALL WRSCMR(NMUSCLFA,'ZASWTD' , ZASWTD,1,1)
    ENDIF

!     ----------------------------------------------------------------
!     Include absorption of radiation from reflected beams
!     in cloudy part of grid box.
!     ----------------------------------------------------------------

      DO jk=1,klev
         DO jl=kstart,kstop
            zfl=zfstopc(jl)*zcovmax(jl)*ztrans(jl)*zaswt2(jl)
            zden1=palbedd(jl)*(1._JPRB-ztrans(jl))
            zden2=zden1*zapr
            IF( jk >= icldtop(jl) ) THEN
               zarfl=zgrrcp*zfl*( 1._JPRB/(1._JPRB-zden1)  &
                    &              -1._JPRB/(1._JPRB-zden2) )/           &
                    &              (ph(jl,klevp1)-ph(jl,icldtop(jl))+zeps)
            ELSE
               zarfl=0.0_JPRB
            ENDIF

! The absorption of reflected radiation should also be
! accounted for in shortwave heating.
! For computational reasons, a minimum value 'scosmin' has been
! assumed above for the cosine of solar zenith angle. However, if the
! sun is  really below the horizon, 'zarfl' should be set to zero

          IF (zscosre(jl) <= 0.) zarfl=0._JPRB
          zdtsw(jl,jk)=zdtsw(jl,jk) + zarfl

! ---------------------------------------------------
! Total radiative heating as a sum of LW and SW parts
! ---------------------------------------------------

          pdtdt(jl,jk)=zdtlw(jl,jk)+zdtsw(jl,jk)

       ENDDO
     ENDDO

      IF (LMUSCLFA) THEN
         CALL WRSCMR(NMUSCLFA,'ZDTLW ',ZDTLW,KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZDTSW ',ZDTSW,KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'PDTDT ',PDTDT,KHOR,KLEV)
      ENDIF
!     ----------------------------------------------------------
!     Predicted temperature changes in the uppermost stra-
!     tosphere ( for "phybf(j) < hybcr" ) are neglected.
!     ----------------------------------------------------------

!     ----------------------------------------------------------------
!     Determine SW and LW net radiative flux densities (W/m2)
!     between layers.
!     ----------------------------------------------------------------

      DO jl=kstart,kstop
         pswnet(jl,klevp1)=psswnet(jl)
         plwnet(jl,klevp1)=pslwnet(jl)
      ENDDO

      DO jk=klev,1,-1
         jkp1=jk+1
         DO jl=kstart,kstop
            pswnet(jl,jk)=pswnet(jl,jkp1)     &
     &      + zdtsw(jl,jk)*pdpf(jl,jk)/zgrrcp
            plwnet(jl,jk)=plwnet(jl,jkp1)     &
     &      + zdtlw(jl,jk)*pdpf(jl,jk)/zgrrcp
         ENDDO
      ENDDO

      DO jl=kstart,kstop
         ptswnet(jl)=pswnet(jl,1)
         ptswdn(jl)=MAX(0._JPRB,psa*zscosre(jl))
         ptlwnet(jl)=plwnet(jl,1)
      ENDDO
      IF (LMUSCLFA) THEN
          CALL WRSCMR(NMUSCLFA,'PTLWNET ',PTLWNET,1,1)
          CALL WRSCMR(NMUSCLFA,'PTSWNET ',PTSWNET,1,1)
          CALL WRSCMR(NMUSCLFA,'PTSWDN  ',PTSWDN,1,1)
      ENDIF
!     -----------------------------------------------------------
!     Do statistics of clouds and radiation
!     -----------------------------------------------------------

      DO jk=1,klev
        ztrad=pstrad(jk)
        ztdrad=pstdrad(jk)
        ztclo=pstclo(jk)
        ztdclo=pstdclo(jk)

        DO jl=kstart,kstop
          zcl=ptotcov(jl,jk)
          zdtdt=pdtdt(jl,jk)
          ztrad=ztrad + zdtdt
          ztdrad=ztdrad + zdtdt*zdtdt
          ztclo=ztclo + zcl
          ztdclo=ztdclo + zcl*zcl
        ENDDO

        IF (ldstat) THEN
!       ------------------------------------------------------
!       update pstrad(jk),pstdrad(jk),pstclo(jk) and pstdclo(jk)
!       ------------------------------------------------------
          pstrad(jk)=ztrad
          pstdrad(jk)=ztdrad
          pstclo(jk)=ztclo
          pstdclo(jk)=ztdclo
        ENDIF
     ENDDO
     
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HLRADIA',1,ZHOOK_HANDLE)
END SUBROUTINE HLRADIA

