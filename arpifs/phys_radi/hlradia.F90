! Library:phys $Id: hlradia.F90 9332 2011-05-04 09:32:14Z toon $

#ifdef CRAY
!FPP$ NOCONCUR R
!FPP$ NOVECTOR R
#endif
!options xopt(noeval)

SUBROUTINE HLRADIA ( KHOR    , KLEV    , KSTART  , KSTOP   , PHYBF   , &
     &               PHYBH   , PSA     , PSCOS   , PALBEDO , PEMSURF , &
     &               PFRLAND , PTSK    , PT      , PQ      , PCLQ    , &
     &               PCICE   , PF      , PH      , PDPF    , PTOTCOV , &
     &               LDSTAT  , PSALBCOR,                               &
!    -- INPUT/OUTPUT --
     &               pstrad  , pstdrad , pstclo  , pstdclo , pslwdn  , &
!    -- OUTPUT --
     &               psswdf  ,                                         & 
     &               psswdn  , pslwnet , psswnet , ptswdn  , ptlwnet , &
     &               ptswnet , plwnet  , pswnet  , pdtdt )

!     Purpose:
!     --------
!     *HLRADIA* : HIRLAM's radiation scheme.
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
!     ldstat           input        Logical switch for statistics.
!     phybf            input        Hybrid levels (full)
!     phybh            input        Hybrid levels (half)
!     pfrland          input        Fraction of land in grid square
!     palbedo          input        Grid-square albedo without solar
!                                   height correction.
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
!     psalbcor         input        Solar height correction for albedo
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
!     ----------------------------------------------------------------
!     zslwup           work array   Grid average upward
!                                   longwave  radiation from the ground
!     ztmpcov          work array   Temporary cloud cover.
!     zscos03          work array   pscos**0.3
!pr   zscosre          work array   TRUE cosine of solar zenith angle
!pr                                 (allowed to be smaller than 'cosmin')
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
!     ima              work array   Layer number with maximum effective
!                                   cloud cover "zefcov(jl,ima(jl))"
!                                   below layer number "jk".
!     imau             work array   Layer number with maximum effective
!                                   cloud cover "zefcovu(jl,imau(jl))"
!                                   above layer number "jk"
!lrkw zemc1,zfice,zre,zresw,zreice,zreq,zrewat,ibot
!lrkw                 work arrays  for effective radius calculation
!pr   zqepath work array   Scaled path length for H2O e-type continuum
!pr                        absorption from TOA to the top of layer "jk"
!pr   zqcpath work array   Scaled path length for CO2 absorption
!pr                        from TOA to the top of layer "jk"
!pr   zecont  work array   Emissivity for H2O e-type continuum
!pr   zeco2   work array   Emissivity for carbon dioxide
!gjlr zlwdncl work array   LW flux below cloud

!     zfabso3(1:klev) work Prescribe the vertical distribution 
!                          of ozone shortwave absorption
!     zcadd(1:klev)   work Tuning factor for longwave cooling.

!     Externals:
!     ----------

!     The contents of module "YHLRAD" with constants and arrays
!     used specifically in the radiation scheme.

!     Method:
!     -------

!     Reference:
!     ----------
!     Savijärvi, H. (1990): Fast radiation parameterization schemes for 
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
!                                    zemc1, zfice, zre, zresw, zreice, zreq, zrewat, 
!                                    ibot, zdtlw, zdtsw, zqepath, zqcpath, zecont,
!                                    zeco2 and zlwdncl. 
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
!     End modifications:
!     -----------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM , JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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

IMPLICIT NONE

! IN/OUT VARIABLES 

INTEGER(KIND=JPIM), INTENT(IN)    :: KHOR
INTEGER(KIND=JPIM), INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTART
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTOP

REAL(KIND=JPRB),    INTENT(IN)    :: PHYBF(KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PHYBH(KLEV+1)
REAL(KIND=JPRB),    INTENT(IN)    :: PSA
REAL(KIND=JPRB),    INTENT(IN)    :: PSCOS(KHOR)
REAL(KIND=JPRB),    INTENT(IN)    :: PALBEDO(KHOR)
REAL(KIND=JPRB),    INTENT(IN)    :: PEMSURF(KHOR)
REAL(KIND=JPRB),    INTENT(IN)    :: PFRLAND(KHOR)
REAL(KIND=JPRB),    INTENT(IN)    :: PTSK(KHOR)
REAL(KIND=JPRB),    INTENT(IN)    :: PT(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PQ(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PCLQ(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PCICE(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PF(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PH(KHOR,KLEV+1)
REAL(KIND=JPRB),    INTENT(IN)    :: PDPF(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PTOTCOV(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PSALBCOR(KHOR)

LOGICAL,            INTENT(IN)    :: LDSTAT

REAL(KIND=JPRB),    INTENT(INOUT) :: PSTRAD(KLEV)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSTDRAD(KLEV)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSTCLO(KLEV)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSTDCLO(KLEV)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSLWDN(KHOR)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSSWDN(KHOR)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSSWDF(KHOR)
REAL(KIND=JPRB),    INTENT(OUT)   :: PSLWNET(KHOR)
REAL(KIND=JPRB),    INTENT(OUT)   :: PSSWNET(KHOR)
REAL(KIND=JPRB),    INTENT(OUT)   :: PTSWDN(KHOR)
REAL(KIND=JPRB),    INTENT(OUT)   :: PTLWNET(KHOR)
REAL(KIND=JPRB),    INTENT(OUT)   :: PTSWNET(KHOR)
REAL(KIND=JPRB),    INTENT(OUT)   :: PLWNET(KHOR,KLEV+1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PSWNET(KHOR,KLEV+1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PDTDT(KHOR,KLEV)

! WORKING ARRAYS.

INTEGER(KIND=JPIM) :: IBOT(KHOR)
INTEGER(KIND=JPIM) :: IMA(KHOR)
INTEGER(KIND=JPIM) :: IMAU(KHOR)
INTEGER(KIND=JPIM) :: ICOVU(KHOR,KLEV+1)

REAL(KIND=JPRB)    :: ZSLWUP(KHOR)
REAL(KIND=JPRB)    :: ZTMPCOV(KHOR)
REAL(KIND=JPRB)    :: ZSCOS03(KHOR)
REAL(KIND=JPRB)    :: ZSCOSRE(KHOR)
REAL(KIND=JPRB)    :: ZWSALB(KHOR)
REAL(KIND=JPRB)    :: ZCLOABS(KHOR)
REAL(KIND=JPRB)    :: ZFSTOPC(KHOR)
REAL(KIND=JPRB)    :: ZTRANS(KHOR)
REAL(KIND=JPRB)    :: ZCOVMAX(KHOR)
REAL(KIND=JPRB)    :: ZSUMEMI(KHOR)
REAL(KIND=JPRB)    :: ZSUMCWI(KHOR)
REAL(KIND=JPRB)    :: ZBB(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZQPATH(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZQBPATH(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZEMIQU(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZEMIQB(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZEMTOTU(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZEMTOTB(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZCWIN(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZEFCOV(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZEFCOVU(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZDFRAC(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZEMC1(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZFICE(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZRE(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZRESW(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZREICE(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZREQ(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZREWAT(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZQEPATH(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZQCPATH(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZECONT(KHOR)
REAL(KIND=JPRB)    :: ZECO2(KHOR)
REAL(KIND=JPRB)    :: ZLWDNCL(KHOR)
REAL(KIND=JPRB)    :: ZDTSW(KHOR,KLEV+1)
REAL(KIND=JPRB)    :: ZDTLW(KHOR,KLEV+1)

! OTHER VARIABLES

INTEGER(KIND=JPIM) :: ILEVP1,ILEVM1,JL,JK,JKP1,JKM1,ITAB,ITABR

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

REAL(KIND=JPRB)    :: ZGRRCP,ZRGRAV,ZCDPR,ZEMC,ZEPS,ZEPS2,         &
     &                ZCOS,ZPATH,ZDTCLE,ZTRC,ZUZC,ZEMI,            &
     &     ZUSQ,ZRADS,ZTRAD,ZTDRAD,ZTCLO,ZTDCLO,ZDTDT,ZCL,ZT,ZABC, &
     &     ZZEFCOV,ZW1,ZW2,ZW3,ZW4,ZW5,ZW6,ZW7,ZFLS,ZQ,ZABS2,      &
     &     ZQ1,ZQ2,ZQ3,ZQ4,ZF1,ZF2,ZF3,ZF4,ZDIF1,ZDIF3,ZDIF4,      &
     &     ZZDTCLE,ZTRS,ZRAD,ZSUR,ZTRAN,ZCW1,ZDF

REAL(KIND=JPRB)    :: ZRPATH,ZRBPATH,ZW8,ZW9,ZETMAX,               &
     &                ZELINE,ZEH2O,ZA,ZB,ZX,ZX0,ZCX,ZT3,ZU,ZUE,ZUC,&
     &                ZALBR,ZTRF,ZABF,ZAPR,ZFL,ZARFL,ZDEN1,ZDEN2

REAL(KIND=JPRB)    :: ZCSUR1_MOD,ZCSUR1_COEFF,ZCSUR1_WV(KHOR),    &
     &                ZZQ(KHOR,KLEV)

REAL(KIND=JPRB)    :: ZEMICE,ZEMWAT,ZFRMOD,ZTC,                    &
     &                ZWEI, ZWEISUM, ZREQSUM, ZREWSUM

REAL(KIND=JPRB)    :: ZSCOS(KHOR)
REAL(KIND=JPRB)    :: ZFABSO3(KLEV)
REAL(KIND=JPRB)    :: ZCADD(KLEV)
REAL(KIND=JPRB)    :: ZCABS1
REAL(KIND=JPRB)    :: ZCABS2

!     =========================================================

IF (LHOOK) CALL DR_HOOK('HLRADIA',0,ZHOOK_HANDLE)

!     ------------------------------
!     definition of local constants.
!     ------------------------------

      ZEPS=0.001_JPRB
      ZEPS2=0.00000001_JPRB
      ZGRRCP=GRAVIT/CPAIR
      ZRGRAV=1._JPRB/GRAVIT
      ZCDPR=CASK/CPSREF
      ZALBR=0.70_JPRB
      ZTRF=40._JPRB
      ZABF=0.013_JPRB
      ZAPR=0.8_JPRB
      ZETMAX=3.47E-5_JPRB
      ILEVP1=KLEV+1_JPIM
      ILEVM1=KLEV-1_JPIM

      ZCABS1 = 0._JPRB

      DO JK=1,KLEV
        JKP1=JK+1

!       ------------------------------------------------------------------
!       Tuning factor for longwave cooling (now vertically non-constant)
!       ------------------------------------------------------------------

        ZCADD(JK)=1.5E-6_JPRB*(3._JPRB*PHYBF(JK)-1._JPRB)

!       ----------------------------------------------------------------
!       Prescribe the vertical distribution of ozone shortwave absorption
!       ----------------------------------------------------------------

        ZX = LOG(1._JPRB+1000._JPRB*PHYBH(JKP1))
        ZCABS2 = 1._JPRB-EXP(ZX*(-6.52978E-3_JPRB+ZX*(-0.178512_JPRB &
     &         +ZX*(7.13869E-2_JPRB + ZX*(-1.45003E-2_JPRB+ZX*7.36790E-4_JPRB)))))
        ZFABSO3(JK) = ZCABS2-ZCABS1
        ZCABS1 = ZCABS2

      ENDDO

!     ==================
!     Longwave radiation
!     ==================

!     -----------------------------------------------------------------
!     "zslwup(jl)" is the area averaged infrared
!     radiative flux from surface. Blackbody radiation at model
!     half levels is "zbb(jl,jk)". At top jk=1, at bottom jk=ilevp1.
!     -----------------------------------------------------------------

      DO JL=KSTART,KSTOP

!lrtest This is to test consistent formulation of surface emissivity
!lrtest in RADIA and surface scheme. zslwup now contains upward
!lrtest LW flux emitted by the surface plus reflected downwelling LW
!lrtest flux. Downwelling LW flux is taken from previous time step
!lrtest (zero at kstep 1, initialized in PHYS).
        ZT=PTSK(JL)*PTSK(JL)*PTSK(JL)*PTSK(JL)
        ZSLWUP(JL)=STEBOL*PEMSURF(JL)*ZT+(1._JPRB-PEMSURF(JL))*PSLWDN(JL)
!lrtest        zslwup(jl)=stebol*zt
        ZBB(JL,1)=STEBOL*PT(JL,1)*PT(JL,1)*PT(JL,1)*PT(JL,1)

! zbb(jl,ilevp1) is used as the effective emission temperature
! of the lowest layer. In order not to overestimate "heating from
! ground" it should be closer to the surface temperature than the layer
! mid-point temperature is. The semi-empirical approxmn below is based
! on an assumption of a logarithmic temperature profile in the lowest
! half-layer with a roughness length of a few cm.

        ZT= (2._JPRB*PT(JL,KLEV) + PTSK(JL))/3._JPRB
        ZBB(JL,ILEVP1)=STEBOL*ZT*ZT*ZT*ZT
      ENDDO

!     -----------------------------------------------------------------
!     Security check for negative humidity.
!     -----------------------------------------------------------------

      DO JK=1,KLEV
        DO JL=KSTART,KSTOP
          ZZQ(JL,JK)=MAX(PQ(JL,JK),0._JPRB)
        ENDDO
      ENDDO

!     -----------------------------------------------------------------
!     Atmospheric blackbody radiation "zbb(jl,jk)" at model half levels.
!     -----------------------------------------------------------------

      DO JK=2,KLEV
        JKM1=JK-1
          DO JL=KSTART,KSTOP
            ZT=PT(JL,JKM1) +(PT(JL,JK)-PT(JL,JKM1))* &
     &                     PDPF(JL,JKM1)/(PDPF(JL,JK)+PDPF(JL,JKM1)+ZEPS)
            ZBB(JL,JK)=STEBOL*ZT*ZT*ZT*ZT
          ENDDO
      ENDDO

!     ------------------------------------------------------------------
!     The modification of LW clear-sky emisvities starts here
!     ------------------------------------------------------------------

      DO JL=KSTART,KSTOP
        ZQPATH(JL,1) = 0._JPRB
        ZQEPATH(JL,1) = 0._JPRB
        ZQCPATH(JL,1) = 0._JPRB
        ZQBPATH(JL,ILEVP1)=0._JPRB
        ZEMIQU(JL,1) = 0._JPRB
        ZEMIQB(JL,ILEVP1) =0._JPRB
      ENDDO

      DO JK =2,ILEVP1
        JKM1=JK-1
        DO JL=KSTART,KSTOP

! Compute effective absorber amounts from the TOA downwards
! zqpath(jl,jk), zqepath(jl,jk), and zqcpath(jl.jk) are the path lengths
! for H2O line absorption, H2O e-type continuum absorption and CO2
! absorption from the top of the atmosphere to the top of layer 'jk'.

          ZCX = PF(JL,JKM1)*PDPF(JL,JKM1)*CPAT
          ZT3 = PT(JL,JKM1)*PT(JL,JKM1)*PT(JL,JKM1)
          ZPATH = ZZQ(JL,JKM1)*ZCX

          ZQEPATH(JL,JK)= ZQEPATH(JL,JKM1)+ ZPATH                        &
     &      *1.6078_JPRB*ZZQ(JL,JKM1)/(1._JPRB+0.6078_JPRB*ZZQ(JL,JKM1)) &
     &      *6.0202E+14_JPRB/(ZT3*ZT3+ZEPS)
          ZQCPATH(JL,JK)= ZQCPATH(JL,JKM1)+ CQCO2* ZCX *ZT3/1.3824E+7_JPRB

! Computation of individual layer emissivity for the the calculation
! of 'zdfrac(jl,jkm1)'.

          ZX = SQRT(SQRT(SQRT(ZPATH)))
          ZEMC=(ZX*ZX*ZX*ZX*(CEML1+ZX*(CEML2+ZX*(CEML3+ZX*CEML4))) &
     &          +CEMADD) / (PDPF(JL,JKM1)+ZEPS)

          ZDFRAC(JL,JKM1) = CFRAC1 / (CFRAC1 +CFRAC2*ZEMC)
          ZPATH = MAX( ZPATH, CQPMIN )
          ZQPATH(JL,JK) = ZQPATH(JL,JKM1) + ZPATH
        ENDDO

!     -----------------------------------------------------------------
!     Computation of upward clear air emissivities (zemiqu)
!     from level JK to TOA
!     -----------------------------------------------------------------

! H2O e-type continuum
        DO JL=KSTART,KSTOP
          ZUE= ZQEPATH(JL,JK)
          IF (ZUE < CPATE) THEN
            ZECONT(JL) = ZUE*(CEME1A+ZUE*CEME2A)
          ELSE
            ZX = SQRT(ZUE)
            ZECONT(JL) = CEME1B+ZX*(CEME2B+ZX*(CEME3B+ZX*(CEME4B+ZX*CEME5B)))
          ENDIF
        ENDDO
! CO2
        DO JL=KSTART,KSTOP
          ZUC= ZQCPATH(JL,JK)
          IF (ZUC < CPATC) THEN
            ZX = SQRT(ZUC)
            ZECO2(JL) = ZX*(CEMC1A+ZX*(CEMC2A+ZX*CEMC3A))
          ELSE
            ZX = LOG(ZUC)
            ZECO2(JL) = CEMC1B+ZX*(CEMC2B+ZX*(CEMC3B+ZX*CEMC4B))
          ENDIF
        ENDDO

        DO JL=KSTART,KSTOP
! H2O lines and p-type continuum
          ZU = ZQPATH(JL,JK)
          ZX0 = SQRT(SQRT(ZU))
          ZX = SQRT(ZX0)
          ZELINE=ZX0*ZX0*(CEML1+ZX*(CEML2+ZX*(CEML3+ZX*CEML4)))
! a and zb are the "overlap factors" between water vapor line and continuum
! absorption, and between water vapor and CO2 absorption, respectively
          ZA=1._JPRB+ZX0*(CA1+ZX0*(CA2+ZX0*(CA3+ZX0*(CA4+ZX0*CA5))))
          ZB=1._JPRB+ZX0*(CB1+ZX0*(CB2+ZX0*(CB3+ZX0*(CB4+ZX0*CB5))))
! Total emissivity for water vapor
          ZEH2O= ZELINE +ZA*(1._JPRB-ZELINE)*ZECONT(JL)
! Total clear air emissivity
          ZEMIQU(JL,JK) = ZEH2O+ZB*(1._JPRB-ZEH2O)*ZECO2(JL)
        ENDDO
      ENDDO

!     -----------------------------------------------------------------
!     Computation of "downward" clear air emissivities (zemiqb) between
!     level JK  and the surface
!     -----------------------------------------------------------------

      DO JK=1,KLEV
! H2O e-type continuum
        DO JL=KSTART,KSTOP
          ZUE= ZQEPATH(JL,ILEVP1)-ZQEPATH(JL,JK)
          IF (ZUE < CPATE) THEN
            ZECONT(JL) = ZUE*(CEME1A+ZUE*CEME2A)
          ELSE
            ZX = SQRT(ZUE)
            ZECONT(JL) = CEME1B+ZX*(CEME2B+ZX*(CEME3B+ZX*(CEME4B+ZX*CEME5B)))
          ENDIF
        ENDDO
! CO2
        DO JL=KSTART,KSTOP
          ZUC= ZQCPATH(JL,ILEVP1)-ZQCPATH(JL,JK)
          IF (ZUC < CPATC) THEN
            ZX = SQRT(ZUC)
            ZECO2(JL) = ZX*(CEMC1A+ZX*(CEMC2A+ZX*CEMC3A))
          ELSE
            ZX = LOG(ZUC)
            ZECO2(JL) = CEMC1B+ZX*(CEMC2B+ZX*(CEMC3B+ZX*CEMC4B))
          ENDIF
        ENDDO
! H2O lines and p-type continuum
        DO JL = KSTART,KSTOP
          ZU = ZQPATH(JL,ILEVP1)-ZQPATH(JL,JK)
! zqbpath (the water vapor path length from the sfc upwards) is still
! needed for shortwave calculations
          ZQBPATH(JL,JK) = ZU
          ZX0= SQRT(SQRT(ZU))
          ZX = SQRT(ZX0)
          ZELINE=ZX0*ZX0*(CEML1+ZX*(CEML2+ZX*(CEML3+ZX*CEML4)))
! a and zb are the "overlap factors" between water vapor line and continuum
! absorption, and between water vapor and CO2 absorption, respectively
          ZA=1._JPRB+ZX0*(CA1+ZX0*(CA2+ZX0*(CA3+ZX0*(CA4+ZX0*CA5))))
          ZB=1._JPRB+ZX0*(CB1+ZX0*(CB2+ZX0*(CB3+ZX0*(CB4+ZX0*CB5))))
! Total emissivity for water vapor
          ZEH2O= ZELINE +ZA*(1._JPRB-ZELINE)*ZECONT(JL)
! Total clear air emissivity
          ZEMIQB(JL,JK) = ZEH2O+ZB*(1._JPRB-ZEH2O)*ZECO2(JL)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!     Estimate the cloud water content "zcwin(jl,jk)" of each layer
!     ( g/m**2 ), the integral inside clouds, not grid box value. .
!     Compute emissivity "zemc" of clouds and a reduced effective
!     fractional cloud cover "zefcov(jl,jk)"
!     ------------------------------------------------------------------

!  Initialize for layer 1, assuming there are no clouds

      DO JL=KSTART,KSTOP
         ZRE(JL,1)=0._JPRB
         ZRESW(JL,1)=0._JPRB
         ZCWIN(JL,1)=0._JPRB
         ZEFCOV(JL,1)=0._JPRB
      ENDDO

      DO JK=1,KLEV
        DO JL=KSTART,KSTOP
          IF (PTOTCOV(JL,JK) > ZEPS) THEN
            ZCW1=(PCLQ(JL,JK)+PCICE(JL,JK))/(PTOTCOV(JL,JK)+ZEPS)
          ELSE
            ZCW1=0._JPRB
          ENDIF
          ZCWIN(JL,JK)=ZRGRAV*CKILGR*PDPF(JL,JK)*ZCW1

!  Calculate the effective radius for water and ice
!  relax the droplet number towards the background value at
!  sigma=0.7, the background value is identical with the sea value
!--------------------------------------------
        ZFRMOD=PFRLAND(JL)*MAX(0._JPRB,(PHYBF(JK)-.7_JPRB)/.3_JPRB)
        ZREWAT(JL,JK)=MAX(REMN, CMMY*(CRELAND*ZFRMOD+CRESEA*(1._JPRB-ZFRMOD)) &
     &                  *(ZCW1*PF(JL,JK)/(RAIR*PT(JL,JK)))**.33333333_JPRB)

! Fraction of ice.
        ZFICE(JL,JK)  = MIN(PCICE(JL,JK)/(PCLQ(JL,JK)+PCICE(JL,JK)+ZEPS2), &
     &                     1._JPRB)

! zre for ice is function of T, after Ou & Liou,1993
        ZTC=MIN(-20._JPRB,PT(JL,JK)-273._JPRB)
        ZREICE(JL,JK)=.5_JPRB*(((.0012_JPRB*ZTC+.197_JPRB)*ZTC  &
     &               +12.42_JPRB)*ZTC+326.3_JPRB)

!  Emissivity is a function of effective radius, different for
!  water and ice.

        ZEMWAT=.0255_JPRB +.0570_JPRB*EXP(-.0890_JPRB*ZREWAT(JL,JK))
        ZEMICE=.0202_JPRB+.2059_JPRB*EXP(-.0676_JPRB*ZREICE(JL,JK))
        ZEMC1(JL,JK)=(1._JPRB-ZFICE(JL,JK))*ZEMWAT+ZFICE(JL,JK)*ZEMICE
        ZW1=ZEMC1(JL,JK)*ZCWIN(JL,JK)

          IF (ZW1 < 0.5_JPRB) THEN
             ZEMC=ZW1
!1.-MAX(1.-zw1,0.)
          ELSEIF (ZW1 < 5._JPRB) THEN
             ZEMC=1._JPRB-EXP(-ZW1)
          ELSE
             ZEMC=1._JPRB
          ENDIF

          ZEFCOV(JL,JK)=ZEMC*PTOTCOV(JL,JK)
        ENDDO
      ENDDO

!     ---------------------------------------------------------------
!     Determine maximum effective cloud cover "zefcovu(jl,jk)"
!     valid for layers above "jk" , and the associated layer
!     number "icovu(jl,jk)".
!     ---------------------------------------------------------------

      DO JL=KSTART,KSTOP
        IMAU(JL)=1_JPIM
        ZSUMEMI(JL)=0._JPRB
        ZTMPCOV(JL)=0._JPRB
      ENDDO

      DO JK=1,KLEV
        DO JL=KSTART,KSTOP
          ZSUMEMI(JL)=ZSUMEMI(JL) + PTOTCOV(JL,JK)*ZCWIN(JL,JK)

          ZW1=ZEMC1(JL,JK)*ZSUMEMI(JL)
          IF (ZW1 < 0.5_JPRB) THEN
             ZEMTOTU(JL,JK)=ZW1
!1.-MAX(1.-zw1,0.)
          ELSEIF (ZW1 < 5._JPRB) THEN
             ZEMTOTU(JL,JK)=1._JPRB-EXP(-ZW1)
          ELSE
             ZEMTOTU(JL,JK)=1._JPRB
          ENDIF

          ZEFCOVU(JL,JK)=ZEFCOV(JL,1)
          ICOVU(JL,JK)=IMAU(JL)

        ENDDO
      ENDDO

      DO JK=2,KLEV
        JKM1=JK-1
          DO JL=KSTART,KSTOP
            ZEFCOVU(JL,JK)=ZTMPCOV(JL)
            ICOVU(JL,JK)=IMAU(JL)
            ZEMI=MAX( PTOTCOV(JL,JKM1)*ZEMTOTU(JL,JKM1),  &
     &                ZEFCOV(JL,JKM1) )
            IF( ZEMI >= ZTMPCOV(JL) ) THEN
               ZEFCOVU(JL,JK)=ZEMI
               ICOVU(JL,JK)=JKM1
               ZTMPCOV(JL)=ZEMI
               IMAU(JL)=JKM1
            ENDIF
          ENDDO
      ENDDO

      DO JL=KSTART,KSTOP
        ZEFCOVU(JL,ILEVP1)=ZTMPCOV(JL)
        ICOVU(JL,ILEVP1)=IMAU(JL)
        ZEMI=MAX( PTOTCOV(JL,KLEV)*ZEMTOTU(JL,KLEV),  &
     &            ZEFCOV(JL,KLEV) )
        IF( ZEMI >= ZTMPCOV(JL) ) THEN
          ZEFCOVU(JL,ILEVP1)=ZEMI
          ICOVU(JL,ILEVP1)=KLEV
        ENDIF
      ENDDO

!     --------------------------------------------------------------
!     Estimate a total cloud emissivity "zemtotb" from the bottom of
!     the atmosphere to the top of layer "jk"
!     ---------------------------------------------------------------

      DO JL=KSTART,KSTOP
        ZSUMEMI(JL)=0._JPRB
        IMA(JL)=KLEV
        ZTMPCOV(JL)=0._JPRB
      ENDDO

      DO JK=KLEV,1,-1
        DO JL=KSTART,KSTOP
          ZSUMEMI(JL)=ZSUMEMI(JL) + PTOTCOV(JL,JK)*ZCWIN(JL,JK)
          ZW1=ZEMC1(JL,JK)*ZSUMEMI(JL)
          IF (ZW1 < 0.5_JPRB) THEN
             ZEMTOTB(JL,JK)=ZW1
!1.-MAX(1.-zw1,0.)
          ELSEIF (ZW1 < 5._JPRB) THEN
             ZEMTOTB(JL,JK)=1._JPRB-EXP(-ZW1)
          ELSE
             ZEMTOTB(JL,JK)=1._JPRB
          ENDIF
        ENDDO
      ENDDO

! initialize longwave fluxes
!---------------------------
      DO JL=KSTART,KSTOP
         PSLWDN(JL)=0._JPRB
         PSLWNET(JL)=0._JPRB
         PTLWNET(JL)=0._JPRB
      ENDDO

      DO JK=1,KLEV+1
      DO JL=KSTART,KSTOP
         ZDTLW(JL,JK)=0._JPRB
         PLWNET(JL,JK)=0._JPRB
      ENDDO
      ENDDO

!gj040203 Moved calculation of clear sky surface radiation flux to here
!gj040203 as we wish to use radf (integrated water vapour emission) to
!gj040203 determine a correction that should be applied to clear sky
!gj040203 as the water vapour concentration in the atmosphere goes down
!gj040203 (emission from other gases & aerosols becomes fractionally
!gj040203 more important as water vapour concentrations decrease)
!gj040203 and to account for know deficiencies in the water vapour
!gj040203 emission at low WV concentrations...we make csur1 afunction
!gj040203 of the water vapour emission radf.
!     ---------------------------------------------------------------
!     Determination of sfc downwelling longwave radiation "pslwdn(jl)"
!     At first a cloud free contribution is calculated
!     in a loop over all model layers.The final net radiation is
!     determined by adding a cloudy contribution  with weight
!     "zefcovu(jl,ilevp1)".
!     ---------------------------------------------------------------

      DO JL=KSTART,KSTOP
        ZLWDNCL(JL)=0._JPRB
      ENDDO

!     To be consistent with the computation of "heating from ground"
!     in the lowest layer, compute the contribution of the lowest
!     layer to the downward flux at the surface separately

      DO JL=KSTART,KSTOP
        PSLWDN(JL) = ZBB(JL,ILEVP1)*(ZEMIQB(JL,KLEV)-ZEMIQB(JL,ILEVP1))
        ZLWDNCL(JL) = PSLWDN(JL)
      ENDDO

      DO JK=KLEV-1,1,-1
         JKP1=JK+1
         DO JL=KSTART,KSTOP
            PSLWDN(JL)=PSLWDN(JL) + 0.5_JPRB*( ZBB(JL,JK)+ZBB(JL,JKP1) )  &
     &               *( ZEMIQB(JL,JK) - ZEMIQB(JL,JKP1) )

!------------------------------
! calculate clear sky emission below cloud base

           IF(JK >= (ICOVU(JL,ILEVP1)))THEN
            ZLWDNCL(JL)=ZLWDNCL(JL)+0.5_JPRB*( ZBB(JL,JK)+ZBB(JL,JKP1) )  &
     &               *( ZEMIQB(JL,JK) - ZEMIQB(JL,JKP1) )
           ENDIF
!------------------------------
          ENDDO
      ENDDO

!lr test:cold temperature increase of PSLWDN not applied 30.9.2003
      ZCSUR1_COEFF=6.92E-4_JPRB
      ZCSUR1_MOD=0._JPRB
      DO JL=KSTART,KSTOP
       ZCSUR1_WV(JL)= CSUR1+ZCSUR1_MOD
      ENDDO

      DO JL=KSTART,KSTOP

! The empirical correction for e-type continuum is no longer needed!

!gjlr------------------------------
!gjlr Caluclate clear sky contribution to LW flux at surface
!gjlr it is a combination of clear sky flux form
!gjlr depth of atmosphere in clear portion of grid box plus
!gjlr clear contribution from below cloud base, multiplied
!gjlr by cloud fraction plus zcsur1_wv(jl) (missing gas)
!gjlr contribution, which is assumed to be a full depth of atmos
!gjlr contribution (for want of knowing how better to partition it)
!gjlr
        PSLWDN(JL)=( (1._JPRB-ZEFCOVU(JL,ILEVP1))*(PSLWDN(JL)+ZCSUR1_WV(JL)) ) &
     &           +( ZEFCOVU(JL,ILEVP1)*(ZLWDNCL(JL)+ZCSUR1_WV(JL)) )
!gjlr------------------------------
        ZSUR=PT(JL,KLEV) -CDPSUR*(PT(JL,KLEV) -PT(JL,ILEVM1))    &
     &                   /(PF(JL,KLEV) -PF(JL,ILEVM1)+ZEPS)
        ZRAD=STEBOL*ZSUR*ZSUR*ZSUR*ZSUR
!gjlr        zemi=MIN( pslwdn(jl)/zrad, 1. )
!gjlr------------------------------
!gjlr zemi normalised cloudy flux contribution as a function
!gjlr clear sky emissivity. this is now calculated from cloud base
!gjlr to surface in zlwdncl array
!gjlr
        ZEMI=MIN( ZLWDNCL(JL)/ZRAD, 1._JPRB )
!gjlr------------------------------
        PSLWDN(JL)=PSLWDN(JL) +CSUR3*(1._JPRB-ZEMI)*ZEFCOVU(JL,ILEVP1)  &
     &           *ZBB(JL,ICOVU(JL,ILEVP1)+1)
        PSLWNET(JL)=PSLWDN(JL)-ZSLWUP(JL)
!lrtest        pslwnet(jl)=pemsurf(jl)*(pslwdn(jl)-zslwup(jl))
!lrtest use the form with pemsurf if zslwup=sigma*Tskin**4
!lrtest the form without pemsurf is identical to this in case
!lrtest zslwup(jl)=stebol*pemsurf(jl)*zt+(1.-pemsurf(jl))*pslwdn(jl)
!lrtest both forms correspond the definitions of subroutine RAD2SURF

      ENDDO

!     Compute infrared heating effect of all layers except the upper-
!     most and the lowest one. The heating rate consists of the fol-
!     lowing terms "zq1,zq2,zq3,zq4" described below.
!     ---------------------------------------------------------------

      DO JK=ILEVM1,2,-1
        JKM1=JK-1
        JKP1=JK+1
        DO JL=KSTART,KSTOP
            ZZEFCOV=ZTMPCOV(JL)
            ZEMI=MAX( PTOTCOV(JL,JKP1)*ZEMTOTB(JL,JKP1),  &
     &           ZEFCOV(JL,JKP1) )
            IF( ZEMI >= ZTMPCOV(JL) ) THEN
              IMA(JL)=JKP1
              ZZEFCOV=ZEMI
              ZTMPCOV(JL)=ZEMI
            ENDIF

!           ------------------------------------------------------------
!           "zq1" is the flux difference across the clear fraction of
!           the layer with no overlying clouds.
!           ------------------------------------------------------------
            ZW1=1._JPRB-MAX( ZEFCOV(JL,JK),ZEFCOVU(JL,JK) )
            ZT=0.5_JPRB*(ZBB(JL,JK) +ZBB(JL,JKP1))
            ZFLS=(ZSLWUP(JL)-ZT)*(ZEMIQB(JL,JK)-ZEMIQB(JL,JKP1))

            ZQ=ZT*(ZEMIQU(JL,JK)-ZEMIQU(JL,JKP1))  &
     &        -ZCADD(JK)*PDPF(JL,JK)/ZGRRCP
            ZQ1=ZW1*( ZQ +ZFLS )
!           ------------------------------------------------------------
!           "zq2" is the flux difference across the clear fraction of
!           the layer with overlying clouds.
!           ------------------------------------------------------------
            ZW2=MAX( ZEFCOVU(JL,JK) -ZEFCOV(JL,JK),0._JPRB )
            ZW3=MIN( MAX( ZZEFCOV-ZEFCOV(JL,JK), 0._JPRB), ZW2 )
            ZF2=MIN( (PH(JL,JK) -PH(JL,ICOVU(JL,JK)+1))/CPC, 1._JPRB )
            ZQ2=ZW2*ZQ*ZF2 + (ZW2-ZW3)*ZFLS
!           ------------------------------------------------------------
!           "zq3" is the flux difference across the cloudy fraction of
!           the layer with no overlying clouds.
!           ------------------------------------------------------------
            ZW4=MAX( ZEFCOV(JL,JK)-ZEFCOVU(JL,JK), 0._JPRB )
            ZW5=MIN( ZEFCOV(JL,JKP1),ZEFCOV(JL,JK) )
            ZW6=MAX( ZW5-ZEFCOVU(JL,JK), 0._JPRB )
            ZW7=MIN( ZZEFCOV,ZEFCOV(JL,JK) )
            ZW8=MAX( ZW7-ZEFCOVU(JL,JK),0._JPRB )

            ZF3=MIN( CPF/((PH(JL,IMA(JL))-PH(JL,JKP1))+ZEPS),1._JPRB )
            ZDIF3=ZBB(JL,IMA(JL)) -ZBB(JL,JKP1)
            ZF4=MIN( CPF/(PH(JL,ILEVP1)-PH(JL,JKP1)+ZEPS),1._JPRB )
            ZDIF4=ZSLWUP(JL) -ZBB(JL,JKP1)

! The empirical correction for e-type continuum is no longer needed!
            ZQ3=ZW4*( -ZBB(JL,JK) +0.5_JPRB*(ZBB(JL,JK) +ZBB(JL,JKM1))  &
     &          *ZEMIQU(JL,JK) +ZCSUR1_WV(JL)*PHYBH(JK))
            ZQ3=ZQ3 + (ZW8-ZW6)*ZDIF3*(ZF3+ZDFRAC(JL,JKP1)*(1.-ZF3))
            ZQ3=ZQ3 + (ZW4-ZW8)*ZDIF4*(ZF4+ZDFRAC(JL,JKP1)*(1.-ZF4))
!           ------------------------------------------------------------
!           "zq4" is the flux difference across the cloudy fraction of
!           the layer with overlying clouds.
!           ------------------------------------------------------------
            ZW6=MIN( ZEFCOVU(JL,JK), ZEFCOV(JL,JK) )
            ZW7=MIN(MIN( ZZEFCOV,ZEFCOV(JL,JK) ),ZEFCOVU(JL,JK) )
            ZW8=MAX( ZW6 -ZEFCOV(JL,JKM1) ,0._JPRB )
            ZW9=MAX( ZW7 -ZEFCOV(JL,JKP1), 0._JPRB )
            ZF1=MIN( CPF/(PH(JL,JK)-PH(JL,ICOVU(JL,JK)+1)+ZEPS),1._JPRB )
            ZDIF1=ZBB(JL,ICOVU(JL,JK)+1) -ZBB(JL,JK)

            ZQ4=ZW8*ZDIF1*( ZF1 +ZDFRAC(JL,JKM1)*(1._JPRB-ZF1) )
            ZQ4=ZQ4 + ZW9*ZDIF3*( ZF3 +ZDFRAC(JL,JKP1)*(1._JPRB-ZF3) )
            ZQ4=ZQ4 + (ZW6-ZW7)*ZDIF4*( ZF4+ZDFRAC(JL,JKP1)*(1._JPRB-ZF4) )

!           -----------------------------------------------------------
!           Infrared heating rate "zdtlw(jl,jk) in layer "jk" due to
!           all terms zq1, zq2, zq3 and zq4
!           ---------------------------------------------------------

            ZDTLW(JL,JK)=ZGRRCP*( ZQ1 +ZQ2 + ZQ3 + ZQ4 )/PDPF(JL,JK)
        ENDDO
      ENDDO

!     ---------------------------------------------------------------
!     Temperature tendencies of uppermost layer and of lowest model
!     layer.
!     ---------------------------------------------------------------

      DO JL=KSTART,KSTOP

! Assume pure "cooling to space" in the uppermost layer,
! instead of setting the temperature tendency to zero
        ZDTLW(JL,1)=0.5_JPRB*(ZBB(JL,1)+ZBB(JL,2))*(ZEMIQU(JL,1)-ZEMIQU(JL,2))  &
     &                *ZGRRCP/(PDPF(JL,1)+ZEPS)
!       -------------------------------------------------------------
        ZW1=1._JPRB-MAX( ZEFCOV(JL,KLEV),ZEFCOVU(JL,KLEV) )
        ZT=ZBB(JL,ILEVP1)
        ZFLS=(ZSLWUP(JL)-ZT)*(ZEMIQB(JL,KLEV)-ZEMIQB(JL,ILEVP1))

        ZQ=ZT*(ZEMIQU(JL,KLEV)-ZEMIQU(JL,ILEVP1))  &
     &        -ZCADD(KLEV)*PDPF(JL,KLEV)/ZGRRCP
        ZQ1=ZW1*( ZQ +ZFLS )
!       -------------------------------------------------------------
        ZW2=MAX( ZEFCOVU(JL,KLEV) -ZEFCOV(JL,KLEV), 0._JPRB )
        ZF2=MIN( (PH(JL,KLEV) -PH(JL,ICOVU(JL,KLEV)+1))/CPC, 1._JPRB )
        ZQ2=ZW2*( ZQ*ZF2 + ZFLS )
!       -------------------------------------------------------------
        ZW4=MAX( ZEFCOV(JL,KLEV) -ZEFCOVU(JL,KLEV), 0._JPRB )

! The empirical correction for e-type continuum is no longer needed!
        ZQ3=ZW4*( -ZBB(JL,KLEV) +0.5_JPRB*( ZBB(JL,KLEV) +ZBB(JL,ILEVM1))  &
     &       *ZEMIQU(JL,KLEV) + ZCSUR1_WV(JL)*PHYBH(KLEV) - ZBB(JL,ILEVP1) &
     &       +ZSLWUP(JL))
!lrcj+zemiqu(jl,klev) +csur1*phybh(klev) -zbb(jl,ilevp1) +zslwup(jl))

!       -------------------------------------------------------------
        ZW6=MIN( ZEFCOVU(JL,KLEV), ZEFCOV(JL,KLEV) )
        ZW9=MAX( ZW6 -ZEFCOV(JL,ILEVM1), 0._JPRB )
        ZF1=MIN( CPF/(PH(JL,KLEV)-PH(JL,ICOVU(JL,KLEV)+1)+ZEPS),1._JPRB )
        ZDIF1=ZBB(JL,ICOVU(JL,KLEV)+1) -ZBB(JL,KLEV)

        ZQ4=ZW9*ZDIF1*(ZF1 +ZDFRAC(JL,ILEVM1)*(1._JPRB-ZF1))
        ZQ4= ZQ4 + ZW6*( ZSLWUP(JL) -ZBB(JL,ILEVP1) )

!       -------------------------------------------------------------

        ZDTLW(JL,KLEV)=ZGRRCP*( ZQ1 + ZQ2 + ZQ3 + ZQ4 )/PDPF(JL,KLEV)
      ENDDO

!     ======================================================

!     ===================
!     Shortwave radiation
!     ===================

!     Local solar zenith angle:
!     -------------------------
      DO JL=KSTART,KSTOP
        ZCOS=PSCOS(JL)
        ZSCOSRE(JL) = ZCOS
        ZCOS=MAX( ZCOS, COSMIN )
        ZSCOS(JL)=ZCOS
        ZSCOS03(JL)=ZCOS**0.3_JPRB
      ENDDO

      DO JL=KSTART,KSTOP
        ZFSTOPC(JL)=0._JPRB
        PSSWNET(JL)=0._JPRB
        PTSWNET(JL)=0._JPRB
        PTSWDN(JL)=0._JPRB
        DO JK=1,KLEV+1
           PSWNET(JL,JK)=0._JPRB
           ZDTSW(JL,JK)=0._JPRB
        ENDDO
      ENDDO

!     Initialize horizontal arrays
!     ----------------------------
      DO JL=KSTART,KSTOP
        ZCOVMAX(JL)=0._JPRB
        ZSUMCWI(JL)=0._JPRB
        ZTRANS(JL)=1._JPRB
        ZCLOABS(JL)=0._JPRB
        IMA(JL)=KLEV+1
        IBOT(JL)=KLEV
      ENDDO

! Solar angle correction to surface alb 
! ----------------------------------------------------------------------
      DO JL = KSTART,KSTOP
        ZWSALB(JL)=PALBEDO(JL)+PSALBCOR(JL) 
      ENDDO
!     ------------------------------------------------------
!     Determine maximum cloud cover "zcovmax" in the vertical
!     column.
!     ------------------------------------------------------
      DO JK=1,KLEV
        DO JL=KSTART,KSTOP
          IF( PTOTCOV(JL,JK) > ZCOVMAX(JL) ) THEN
            ZCOVMAX(JL)=PTOTCOV(JL,JK)
          ENDIF

          IF( (PTOTCOV(JL,JK) > ZEPS).AND.(IMA(JL) > KLEV) ) THEN
            IMA(JL)=JK
          ENDIF
          JKM1=MAX(1,JK-1)
          IF ( (PTOTCOV(JL,JK) < ZEPS).AND.(PTOTCOV(JL,JKM1) > ZEPS) ) THEN
             IBOT(JL)=JK-1
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------
!     Define effective radius zresw for SW calculations
!     ------------------------------------------------------
        DO JL=KSTART,KSTOP
           ZREWSUM=0._JPRB
           ZREQSUM=0._JPRB
           ZWEISUM=0._JPRB
           DO JK=1,KLEV
              JKM1=MAX(1,JK-1)
              ZREQ(JL,JK)=A1*ZREICE(JL,JK)+A2*ZSCOS(JL)+A3
              ZWEI=PCICE(JL,JK)*PDPF(JL,JK)
              ZREQSUM=ZREQSUM+ZWEI*ZREQ(JL,JK)
              ZWEISUM=ZWEISUM+ZWEI
              ZWEI=PCLQ(JL,JK)*PDPF(JL,JK)
              ZREWSUM=ZREWSUM+ZWEI*ZREWAT(JL,JK)
              ZWEISUM=ZWEISUM+ZWEI
              IF (ZWEISUM > CQPMIN) THEN
                 ZRESW(JL,JK)=(ZREQSUM+ZREWSUM)/ZWEISUM
              ELSE
                 ZRESW(JL,JK)=0._JPRB
              ENDIF
              IF ((PCLQ(JL,JK)+PCICE(JL,JK)) > 1.0E-08_JPRB) THEN
                 ZRESW(JL,JK)=MAX(REMN,ZRESW(JL,JK))
              ELSE
                 ZRESW(JL,JK)=MAX(REMN,ZRESW(JL,JKM1))
              ENDIF
           ENDDO
        ENDDO

!     Compute downward solar flux "zfstopc(jl)" at the top of
!     the uppermost cloud layer.
!     ------------------------------------------------------
      DO JL=KSTART,KSTOP
        IF( IMA(JL) <= KLEV ) THEN

!lrkw Define zalbr from cloud properties
!lrkw Calculation copied here from trans/abs calculations below

          DO JK=IMA(JL),IBOT(JL)
             ZSUMCWI(JL)=ZSUMCWI(JL)+ZCWIN(JL,JK)
          ENDDO
          ZTRC=(B13A*ZRESW(JL,IBOT(JL))+B13B)*(ZSCOS(JL)+B14)
          ZTRC=MIN(1._JPRB,ZTRC/(ZTRC+ZSUMCWI(JL)))
          ZABS2=(B10A*ZRESW(JL,IBOT(JL))+B10B)*(ZSCOS(JL)  &
     &         +B11)*LOG(1._JPRB+B12*ZSUMCWI(JL))
          ZALBR=MAX(1._JPRB-ZTRC-ZABS2,0._JPRB)
          ZSUMCWI(JL)=0._JPRB

          ZUZC=SQRT( ZQPATH(JL,IMA(JL))/ZSCOS(JL))
          ZUSQ=SQRT( ZUZC )
          ZFSTOPC(JL)=PSA*ZSCOS(JL)*(1._JPRB-0.024_JPRB/SQRT(ZSCOS(JL)) &
     &               -0.11_JPRB*CAAK*ZUSQ -ZCDPR*PF(JL,IMA(JL)-1)       &
     &               *( 0.28_JPRB/(1._JPRB+6.43_JPRB*ZSCOS(JL))         &
     &               -0.07_JPRB*ZALBR ) )
        ELSE
           ZFSTOPC(JL)=PSA*ZSCOSRE(JL)
        ENDIF
        ZFSTOPC(JL)=MAX(0._JPRB,ZFSTOPC(JL))
      ENDDO

!     Solar radiative heating by H2O-absorption (gas+cloud droplets);
!     start main loops:
!     ------------------------------------------------------
      DO JK=1,KLEV
        JKP1=JK+1
          DO JL=KSTART,KSTOP
!           ----------------------------------------------------------
!           Clear sky part as in Savijaervi (J. Appl. Meteor. 1990)
!           ( correction by BHS,i.e. multiplication of "zdtcle"
!           by zscos(jl) to produce correct effect per unit area.
!           ----------------------------------------------------------
            ZPATH=0.5_JPRB*( ZQPATH(JL,JKP1) + ZQPATH(JL,JK) )
            ZRBPATH=ZQPATH(JL,ILEVP1)/ZSCOS(JL)
            ZRPATH=0.5_JPRB*CREFRAD*( ZQBPATH(JL,JKP1) + ZQBPATH(JL,JK) ) &
     &             +ZRBPATH

            IF ( ZPATH < CPATSH ) THEN
!           --------------------------
!lr In dry case exponents for incoming radiation and 'shtab' for
!lr reflected radiation

               ZW1=CAADRY*(ZPATH/ZSCOS(JL))**(-CBBDRY)
               ITABR=NINT( 200._JPRB*ZRPATH )
               ITABR=MAX0( MIN0(ITABR,NTABM),1 )
               ZDTCLE=PSA*CSAC*ZZQ(JL,JK)*PF(JL,JK)*                    &
     &              (                                                   &
     &              ZW1                                                 &
     &              +CAAHUM*PALBEDO(JL)*CREFRAD*ZSCOS(JL)*SHTAB(ITABR)  &
     &              )                                                   &
     &              +1.7E-06_JPRB*ZSCOS03(JL)
            ELSE

!lr In humid case 'shtab' for incoming and reflected radiation

              ITAB=NINT( 200._JPRB*ZPATH/ZSCOS(JL) )
              ITAB=MAX0(MIN0( ITAB,NTABM ),1 )
              ITABR=NINT( 200._JPRB*ZRPATH )
              ITABR=MAX0( MIN0(ITABR,NTABM),1 )
              ZDTCLE=PSA*CSAC*ZZQ(JL,JK)*PF(JL,JK)*CAAHUM*        &
     &             (                                              &
     &              SHTAB(ITAB)                                   &
     &              +PALBEDO(JL)*CREFRAD*ZSCOS(JL)*SHTAB(ITABR)   &
     &             )                                              &
     &             +1.7E-06_JPRB*ZSCOS03(JL)
            ENDIF

! Add stratospheric ozone absorption to clear-sky SW heating
            ZDTCLE = ZDTCLE+0.024_JPRB*PSA*SQRT(ZSCOS(JL))*ZGRRCP  &
     &           *ZFABSO3(JK)/(PDPF(JL,JK)+ZEPS)

!           ----------------------------------------------------------
!           Determine shortwave radiative temperature tendency "zdtsw".
!           Cloud transmission and absorbtion from Slingo, Liou, et al.
!           ----------------------------------------------------------
            ZABC=ZABF*(1.4_JPRB +ZSCOS(JL))
            ZTRC=ZTRF*(0.5_JPRB +ZSCOS(JL))

!     Make transmission depend on re
!     ------------------------------
            ZTRC=(B13A*ZRESW(JL,JK)+B13B)*(ZSCOS(JL)+B14)
            IF( JK >= IMA(JL) ) THEN
              ZTRAN=ZTRANS(JL)
            ELSE
              ZTRAN=1.0_JPRB
            ENDIF

!----------------------------------------------------------------------
! An incredible experiment based on an ECMWF idea: multiply zcwin by 0.8
! to simulate the effect of cloud horizontal inhomogeneity, but do not
! touch effective radius calculated above. This probably depends on grid
! size, as does ptotcov already ... Multiplying here only affects SW
! calculations.

            ZCWIN(JL,JK)=0.8_JPRB*ZCWIN(JL,JK)
!----------------------------------------------------------------------
!lrkw: make absorption depend on re
!----------------------------------------------------------------------

            ZCLOABS(JL)=(B10A*ZRESW(JL,JK)+B10B)*(ZSCOS(JL)+B11) &
     &           *LOG(1._JPRB+B12*ZSUMCWI(JL))
            ZSUMCWI(JL)=ZSUMCWI(JL)+PTOTCOV(JL,JK)*ZCWIN(JL,JK)  &
     &           /(ZCOVMAX(JL) +ZEPS)
            ZABS2=(B10A*ZRESW(JL,JK)+B10B)*(ZSCOS(JL)+B11)       &
     &           *LOG(1._JPRB+B12*ZSUMCWI(JL))
            ZW1=MAX(0._JPRB,ZABS2-ZCLOABS(JL))

            ZZDTCLE=ZDTCLE*ZCOVMAX(JL)*ZTRAN

            IF (ZSCOSRE(JL) <= 0) THEN
               ZDTSW(JL,JK)=0._JPRB
            ELSE
               ZDTSW(JL,JK)=ZGRRCP/(PDPF(JL,JK)+ZEPS)      &
     &              *ZCOVMAX(JL)*ZFSTOPC(JL)*ZW1           &
     &              +ZZDTCLE + ZDTCLE*(1._JPRB-ZCOVMAX(JL))
            ENDIF

            ZTRANS(JL)=MIN(1._JPRB,ZTRC/(ZTRC+ZSUMCWI(JL)))
            ZABC=ZTRAN -ZTRANS(JL)
            ZABC=MAX( ZABC, ZTRAN*ZDTCLE*PDPF(JL,JK)/      &
     &           (ZGRRCP*ZFSTOPC(JL)+ZEPS) )
            ZTRANS(JL)=MIN( 1.0_JPRB, MAX( ZTRAN-ZABC, 0.0_JPRB ) )
            ZTRANS(JL)=MIN(ZTRANS(JL),ZTRAN)

!           ----------------------------------------------------------
!           Net surface shortwave radiative flux density at the ground
!           ----------------------------------------------------------
            IF( JK == KLEV ) THEN
              ZUZC=SQRT( ZQPATH(JL,ILEVP1)/ZSCOS(JL) )
              ZUSQ=SQRT( ZUZC )
              ZTRS=PSA*ZSCOS(JL)*(1._JPRB -0.024_JPRB/SQRT(ZSCOS(JL))  &
     &             -0.11_JPRB*CAAK*ZUSQ -ZCDPR*PF(JL,KLEV)            &
     &             *( 0.28_JPRB/(1._JPRB +6.43_JPRB*ZSCOS(JL))         &
     &             -0.07_JPRB*ZWSALB(JL) ) )

              ZDF=  ZFSTOPC(JL)*ZCOVMAX(JL)*ZTRANS(JL)/                &
     &              (1._JPRB -ZWSALB(JL)*(1._JPRB-ZTRANS(JL))*ZAPR)
              ZDF=MAX(0._JPRB,ZDF)
              ZRADS=ZTRS*(1._JPRB-ZCOVMAX(JL))+ZDF                     

              ZRADS=MAX(0._JPRB,ZRADS)
              PSSWDN(JL)=ZRADS
              PSSWNET(JL)=(1._JPRB-ZWSALB(JL))*PSSWDN(JL)

!ns Diffuse radiation as a sum of cloudy and clear air contributions,
!ns clear air according to Paltridge-Platt-Savijarvi

              IF (PSCOS(JL) > COSMIN) THEN
                 PSSWDF(JL) = ZDF + &
     &           100._JPRB*(1._JPRB-EXP(-2.865_JPRB*ASIN(PSCOS(JL))))
              ELSE 
                 PSSWDF(JL) = ZDF
              ENDIF
              PSSWDF(JL)=MIN(PSSWDN(JL),PSSWDF(JL))
            ENDIF
          ENDDO
      ENDDO

!     ----------------------------------------------------------------
!     Include absorption of radiation from reflected beams
!     in cloudy part of grid box.
!     ----------------------------------------------------------------

      DO JK=1,KLEV
        DO JL=KSTART,KSTOP
          ZFL=ZFSTOPC(JL)*ZCOVMAX(JL)*ZTRANS(JL)
          ZDEN1=ZWSALB(JL)*(1._JPRB-ZTRANS(JL))
          ZDEN2=ZDEN1*ZAPR
          IF( JK >= IMA(JL) ) THEN
              ZARFL=ZGRRCP*ZFL*( 1._JPRB/(1._JPRB-ZDEN1)  &
     &              -1._JPRB/(1._JPRB-ZDEN2) )/           &
     &              (PH(JL,ILEVP1)-PH(JL,IMA(JL))+ZEPS)
          ELSE
              ZARFL=0.0_JPRB
          ENDIF

! The absorption of reflected radiation should also be
! accounted for in shortwave heating.
! For computational reasons, a minimum value 'scosmin' has been
! assumed above for the cosine of solar zenith angle. However, if the
! sun is  really below the horizon, 'zarfl' should be set to zero

          IF (ZSCOSRE(JL) <= 0.) ZARFL=0._JPRB
          ZDTSW(JL,JK)=ZDTSW(JL,JK) + ZARFL

! ---------------------------------------------------
! Total radiative heating as a sum of LW and SW parts
! ---------------------------------------------------

            PDTDT(JL,JK)=ZDTLW(JL,JK)+ZDTSW(JL,JK)
        ENDDO
      ENDDO

!     ----------------------------------------------------------
!     Predicted temperature changes in the uppermost stra-
!     tosphere ( for "phybf(j) < hybcr" ) are neglected.
!     ----------------------------------------------------------

!     ----------------------------------------------------------------
!     Determine SW and LW net radiative flux densities (W/m2)
!     between layers.
!     ----------------------------------------------------------------

      DO JL=KSTART,KSTOP
         PSWNET(JL,ILEVP1)=PSSWNET(JL)
         PLWNET(JL,ILEVP1)=PSLWNET(JL)
      ENDDO

      DO JK=KLEV,1,-1
        JKP1=JK+1
          DO JL=KSTART,KSTOP
            PSWNET(JL,JK)=PSWNET(JL,JKP1)     &
     &      + ZDTSW(JL,JK)*PDPF(JL,JK)/ZGRRCP
            PLWNET(JL,JK)=PLWNET(JL,JKP1)     &
     &      + ZDTLW(JL,JK)*PDPF(JL,JK)/ZGRRCP
          ENDDO
      ENDDO

      DO JL=KSTART,KSTOP
         PTSWNET(JL)=PSWNET(JL,1)
         PTSWDN(JL)=MAX(0._JPRB,PSA*ZSCOSRE(JL))
         PTLWNET(JL)=PLWNET(JL,1)
      ENDDO

!     -----------------------------------------------------------
!     Do statistics of clouds and radiation
!     -----------------------------------------------------------

      DO JK=1,KLEV
        ZTRAD=PSTRAD(JK)
        ZTDRAD=PSTDRAD(JK)
        ZTCLO=PSTCLO(JK)
        ZTDCLO=PSTDCLO(JK)

        DO JL=KSTART,KSTOP
          ZCL=PTOTCOV(JL,JK)
          ZDTDT=PDTDT(JL,JK)
          ZTRAD=ZTRAD + ZDTDT
          ZTDRAD=ZTDRAD + ZDTDT*ZDTDT
          ZTCLO=ZTCLO + ZCL
          ZTDCLO=ZTDCLO + ZCL*ZCL
        ENDDO

        IF (LDSTAT) THEN
!       ------------------------------------------------------
!       update pstrad(jk),pstdrad(jk),pstclo(jk) and pstdclo(jk)
!       ------------------------------------------------------
          PSTRAD(JK)=ZTRAD
          PSTDRAD(JK)=ZTDRAD
          PSTCLO(JK)=ZTCLO
          PSTDCLO(JK)=ZTDCLO
        ENDIF
      ENDDO

IF (LHOOK) CALL DR_HOOK('HLRADIA',1,ZHOOK_HANDLE)
END SUBROUTINE HLRADIA
