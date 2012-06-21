!c Library:phys $RCSfile: RADIA.f,v $, $Revision: 1.15 $
!c checked in by $Author: LauraRontu $ at $Date: 2004/09/20 07:15:04 $
!c $State: Exp $, $Locker:  $
!c $Log: RADIA.f,v $
!c Revision 1.15  2004/09/20 07:15:04  LauraRontu
!c (HIRLAM version 6.3.4)
!c fice definition back to COMCONDS.inc prbice
!c
!c Revision 1.14  2004/06/28 07:33:10  ColinJones
!c (HIRLAM version 6.3.3)
!c fice now calculated as a quadratic function of temperature
!c
!c Revision 1.13  2004/03/29 08:18:48  LauraRontu
!c (HIRLAM version 6.2.4)
!c Parameter list and several modifications of physical processes
!c
!c Revision 1.12  2002/01/14 08:10:53  BNavascues
!c (HIRLAM version 5.1.3)
!c Mod to the averaged skin temperature for ISBA implementation
!c
!c Revision 1.11  2001/09/24 10:29:33  CFortelius
!c (HIRLAM version 5.0.6)
!c correction to long-wave fluxes slwnet and tlwnet, no impact on temp
!c
!c Revision 1.10  2000/11/13 08:40:00  RayMcGrath
!c Delete redundant zabs1 calculations
!c
!c Revision 1.9  2000/05/22 07:04:04  LauraRontu
!c Including the effective droplet radius and ice phase into radiation
!c
!c Revision 1.8  1999/12/06 09:14:11  GerardCats
!c remove tabs
!c
!c Revision 1.7  1999/11/15 08:24:13  XiaohuaYang
!c Remove unbelievable optimalisation
!c
!c Revision 1.6  1999/09/13 10:11:38  LauraRontu
!c initialization of fluxes (missing loops added)
!c
!c Revision 1.5  1999/08/30 12:15:31  LauraRontu
!c calculation and output of radiation fluxes at sfc and TOA from RADIA
!c
!c Revision 1.4  1998/12/03 10:45:05  rontu
!c Diagnostic variables calculation by Carl Fortelius and Laura Rontu,
!c Oct 1998.
!c
!c Revision 1.3  1998/06/25 07:55:03  GerardCats
!c Replace the logical `lsund' by `locw' for naming consistency
!c
!c Revision 1.2  1997/04/07 10:17:35  GerardCats
!c Remove Convex options: Now in makefile.CONVEX
!c
!c Revision 1.1  1996/10/16 15:08:33  GCats
!c Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
!c
#ifdef CRAY
!FPP$ NOCONCUR R
!FPP$ NOVECTOR R
#endif
!OPTIONS XOPT(NOEVAL)
SUBROUTINE HLRADIA ( nhor   , nlev   , kstart , kstop  , hybf   , &
     &               hybh   , scos   , albedo , emsurf , frland , &
     &               tsk    , t      , q      , clq    , cice   , &
     &               pf     , ph     , dpf    , totcov , lstat  , &
!    -- INPUT/OUTPUT --
     &               strad  , stdrad , stclo  , stdclo , slwdn  ,  &
!    -- OUTPUT --
     &               sswdn  , slwnet , sswnet , tswdn  , tlwnet ,  &
     &               tswnet , lwnet  , swnet  , dtdt   , salbcor)

!     Purpose:
!     --------
!     *HLRADIA* : HIRLAM's radiation scheme.
!                 1)   compute temperature tendencies "dtdt(jl,jk)"
!                      due to radiative processes (in K/s).
!                 2)   compute radiative fluxes at
!                      model half levels ( W/m2 ) including sfc and TOA


!     Interface:
!     ----------
!     variable        type         content
!     ========        ====         =======
!
!     nhor            input        Number of horizontal grid points pro-
!                                  cessed at a time.
!     nlev            input        Number of vertical levels
!     kstart          input        Starting index for horizontal loops
!     kstop           input        Ending index for horizontal loops
!     lstat           input        Logical switch for statistics.

!     hybf            input        Hybrid levels (full)
!     hybh            input        Hybrid levels (half)
!     frland          input        Fraction of land in grid square
!     albedo          input        Grid-square albedo without solar
!                                  height correction.
!     emsurf          input        Grid-square surface emissivity
!     tsk             input        Grid-square averaged sfc temp (K)
!     t               input        Layer temperature (K)
!     q               input        Layer specific humidity (kg/kg)
!     clq             input        Layer specific cloud water (liquid).(kg/kg)
!     cice            input        Layer specific cloud ice.(kg/kg)
!     pf              input        Pressure (Pa) at model full levels.
!     ph              input        Pressure (pa) at model half levels.
!     dpf             input        Pressure difference between model
!                                  half levels.
!     totcov          input        Fractional cloud cover for each
!                                  model layer
!     scos            input        Cosine of solar zenith angle.

!     ----------------------------------------------------------------
!     dtdt            output       Temperature tendency (K/s) as a
!                                  result of radiative processes.
!     strad           output       Sum of radiative temperature ten-
!                                  dencies for each layer.
!                                  ( for statistics )
!     stdrad          output       Sum of squares of radiative tempe-
!                                  rature tendencies for each level.
!                                  ( for statistics )
!     stclo           output       Sum of cloud covers for every layer.
!                                  ( for statistics )
!     stdclo          output       Sum of squares of cloud covers
!                                  for each model layer.
!                                  ( for statistics )
!     sswnet          output       Net surface shortwave radiation
!     slwnet          output       Net surface longwave radiation
!     sswdn           output       Downwelling sfc shortwave radiation
!     slwdn           in-/output   Downwelling sfc longwave radiation
!     tswnet          output       Net t.o.a shortwave radiation
!     tlwnet          output       Net t.o.a longwave radiation
!     tswdn           output       Downwelling t.o.a shortwave radiation
!     lwnet           output       Net radiation flux density at
!                                  model half levels. (W/m2)
!     swnet           output       Net radiation flux density at
!                                  model half levels. (W/m2)
!     salbcor         output       Solar height correction for albedo
!     ----------------------------------------------------------------
!     slwup           work array   Grid average upward
!                                  longwave  radiation from the ground
!     tmpcov          work array   Temporary cloud cover.
!     scos03          work array   scos**0.3
!pr   scosre          work array   TRUE cosine of solar zenith angle
!pr                                (allowed to be smaller than 'cosmin')
!     fstopc          work array   Shortwave downward flux at the top
!                                  of the uppermost cloud layer.
!     trans           work array   Transmission (dimensionless)
!                                  for solar radiation.
!     cloabs          work array   Cloud absorption (dimensionless)
!                                  for solar radiation.
!     covmax          work array   Maximum fractional cloud cover
!                                  in a vertical column.
!                                  half levels.
!     bb              work array   Black body radiation at model half
!                                  levels
!     qpath           work array   Scaled water vapour path from top
!                                  of the atmosphere to the top of
!                                  layer "jk"
!     qbpath          work array   Scaled water vapour from bottom of
!                                  the atmosphere to the top of layer
!                                  "jk"
!     emiqu           work array   Clear air emissivity from top of
!                                  the atmosphere to the top of layer
!                                  "jk"
!     emiqb           work array   Clear air emissivity corresponding
!                                  to water path "qbpath"
!     emtotu          work array   Cloud emissivity over several model
!                                  layers above layer "jk"
!     emtotb          work array   Cloud emissivity over several model
!                                  layers below layer "jk"
!     cwin            work array   Vertical integral of cloud water
!                                  ( g/m2 ) in every layer.
!     dfrac          work array    Dimensionless "fractional emissi-
!                                  vity" for every model layer.
!     efcov           work array   Effective cloud cover for every
!                                  layer.
!     efcovu          work array   Effective total cloud cover above
!                                  layer "jk"
!     sumemi          work array   Vertical 'integral' of grid box
!                                  cloud water amount.
!     sumcwi          work array   Cloud water (g/m2) in layer scaled
!                                  by factor "totcov(jl,jk)/covmax(jl)"
!                                  to be valid for cloud cover "covmax"
!     ima             work array   Layer number with maximum effective
!                                  cloud cover "efcov(jl,ima(jl))"
!                                  below layer number "jk".
!     imau            work array   Layer number with maximum effective
!                                  cloud cover "efcovu(jl,imau(jl))"
!                                  above layer number "jk"
!lrkw emc1,fice,re,resw,reice,req,rewat,ibot
!lrkw                 work arrays  for effective radius calculation
!pr   qepath work array   Scaled path length for H2O e-type continuum
!pr                       absorption from TOA to the top of layer "jk"
!pr   qcpath work array   Scaled path length for CO2 absorption
!pr                       from TOA to the top of layer "jk"
!pr   econt  work array   Emissivity for H2O e-type continuum
!pr   eco2   work array   Emissivity for carbon dioxide
!gjlr lwdncl work array   LW flux below cloud

!sn-b 28-Sep-2005
!     fabso3(1:NLEV) work Prescribe the vertical distribution 
!                         of ozone shortwave absorption
!     cadd(1:NLEV)   work Tuning factor for longwave cooling.
!sn-e 28-Sep-2005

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
!     Nov-1992    Bent H.Sass       The Danish Meteorological Institute,
!     Jan-1993                      Modified for operational use.
!     Feb-1994    B.Sass (DMI),
!                 L.Rontu (FMI)     Revisions.
!     Dec-1998    C.Fortelius (FMI) 
!     Jan-2000    K.Wyser (MISU)
!     Oct-2000    P.Raisanen (DMUH)
!     Jun-2002    C.Jones (SMHI)
!     03-Jun-2005 S.Niemela         Version for ARPEGE/IFS/ALADIN

!     03-Jun-2005 S.Niemela       a) zscos(nhor) added and used instead of scos.
!                                    scos remains as input parameter.
!                                 b) zzq(nhor,nlev) added and used instead of q.

!     28-Sep-2005 S.Niemela       a) Renaming of subrouties and modules.
!                                 b) csusa(nlev),fabso3(nlev),cadd(nlev)
!                                    removed from argument list. 
!                                    These are calculated now inside
!                                    HLRADIA (previously done in SUHLRAD/INIRAD).
!                                 c) Cleaning of argument list. 
!                                    Following removed:
!                                    slwup, tmpcov, scos03, scosre, 
!                                    wsalb, fstopc, cloabs, trans, covmax, 
!                                    ima, imau, sumemi, sumcwi, bb, qpath, 
!                                    qbpath, emiqu, emiqb, emtotu, emtotb,
!                                    cwin, efcov, efcovu, icovu, dfrac, 
!                                    emc1, fice, re, resw, reice, req, rewat, 
!                                    ibot, dtlw, dtsw, qepath, qcpath, econt,
!                                    eco2 and lwdncl. 
!                                 d) zbeta, tlow and npower were not used 
!                                    ---> removed.

!     03-Oct-2005 S.Niemela          Calculation of scos externalized. In HIRLAM,
!                                    done in SOLAR. In Aladin, taken from YOMPHY3.
!                                    Consequently, some of the variables not needed
!                                    anymore. Following parameters removed:
!                                    hourc,minc,secc,coslat,sinlat,along,
!                                    cosd,sind.

!     04-Oct-2005 S.Niemela          Cloud liquid (clq) and ice (cice) as 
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


USE PARKIND1  ,ONLY : JPIM     ,JPRB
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
 &             B13B, B14, A1, A2, A3, SA

IMPLICIT NONE

! IN/OUT VARIABLES 

INTEGER(KIND=JPIM), INTENT(IN)    :: nhor
INTEGER(KIND=JPIM), INTENT(IN)    :: nlev
INTEGER(KIND=JPIM), INTENT(IN)    :: kstart
INTEGER(KIND=JPIM), INTENT(IN)    :: kstop

REAL(KIND=JPRB),    INTENT(IN)    :: hybf(nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: hybh(nlev+1)
REAL(KIND=JPRB),    INTENT(IN)    :: scos(nhor)
REAL(KIND=JPRB),    INTENT(IN)    :: albedo(nhor)
REAL(KIND=JPRB),    INTENT(IN)    :: emsurf(nhor)
REAL(KIND=JPRB),    INTENT(IN)    :: frland(nhor)
REAL(KIND=JPRB),    INTENT(IN)    :: tsk(nhor)
REAL(KIND=JPRB),    INTENT(IN)    :: t(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: q(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: clq(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: cice(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: pf(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: ph(nhor,nlev+1)
REAL(KIND=JPRB),    INTENT(IN)    :: dpf(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: totcov(nhor,nlev)

LOGICAL,            INTENT(IN)    :: lstat

REAL(KIND=JPRB),    INTENT(INOUT) :: strad(nlev)
REAL(KIND=JPRB),    INTENT(INOUT) :: stdrad(nlev)
REAL(KIND=JPRB),    INTENT(INOUT) :: stclo(nlev)
REAL(KIND=JPRB),    INTENT(INOUT) :: stdclo(nlev)
REAL(KIND=JPRB),    INTENT(INOUT) :: slwdn(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: sswdn(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: slwnet(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: sswnet(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: tswdn(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: tlwnet(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: tswnet(nhor)
REAL(KIND=JPRB),    INTENT(OUT)   :: lwnet(nhor,nlev+1)
REAL(KIND=JPRB),    INTENT(OUT)   :: swnet(nhor,nlev+1)
REAL(KIND=JPRB),    INTENT(OUT)   :: dtdt(nhor,nlev)
REAL(KIND=JPRB),    INTENT(OUT)   :: salbcor(nhor)

! WORKING ARRAYS.

INTEGER(KIND=JPIM) :: ibot(nhor)
INTEGER(KIND=JPIM) :: ima(nhor)
INTEGER(KIND=JPIM) :: imau(nhor)
INTEGER(KIND=JPIM) :: icovu(nhor,nlev+1)

REAL(KIND=JPRB)    :: slwup(nhor)
REAL(KIND=JPRB)    :: tmpcov(nhor)
REAL(KIND=JPRB)    :: scos03(nhor)
REAL(KIND=JPRB)    :: scosre(nhor)
REAL(KIND=JPRB)    :: wsalb(nhor)
REAL(KIND=JPRB)    :: cloabs(nhor)
REAL(KIND=JPRB)    :: fstopc(nhor)
REAL(KIND=JPRB)    :: trans(nhor)
REAL(KIND=JPRB)    :: covmax(nhor)
REAL(KIND=JPRB)    :: sumemi(nhor)
REAL(KIND=JPRB)    :: sumcwi(nhor)
REAL(KIND=JPRB)    :: bb(nhor,nlev+1)
REAL(KIND=JPRB)    :: qpath(nhor,nlev+1)
REAL(KIND=JPRB)    :: qbpath(nhor,nlev+1)
REAL(KIND=JPRB)    :: emiqu(nhor,nlev+1)
REAL(KIND=JPRB)    :: emiqb(nhor,nlev+1)
REAL(KIND=JPRB)    :: emtotu(nhor,nlev)
REAL(KIND=JPRB)    :: emtotb(nhor,nlev)
REAL(KIND=JPRB)    :: cwin(nhor,nlev)
REAL(KIND=JPRB)    :: efcov(nhor,nlev)
REAL(KIND=JPRB)    :: efcovu(nhor,nlev+1)
REAL(KIND=JPRB)    :: dfrac(nhor,nlev)
REAL(KIND=JPRB)    :: emc1(nhor,nlev)
REAL(KIND=JPRB)    :: fice(nhor,nlev)
REAL(KIND=JPRB)    :: re(nhor,nlev)
REAL(KIND=JPRB)    :: resw(nhor,nlev)
REAL(KIND=JPRB)    :: reice(nhor,nlev)
REAL(KIND=JPRB)    :: req(nhor,nlev)
REAL(KIND=JPRB)    :: rewat(nhor,nlev)
REAL(KIND=JPRB)    :: qepath(nhor,nlev+1)
REAL(KIND=JPRB)    :: qcpath(nhor,nlev+1)
REAL(KIND=JPRB)    :: econt(nhor)
REAL(KIND=JPRB)    :: eco2(nhor)
REAL(KIND=JPRB)    :: lwdncl(nhor)
REAL(KIND=JPRB)    :: dtsw(nhor,nlev+1)
REAL(KIND=JPRB)    :: dtlw(nhor,nlev+1)

! OTHER VARIABLES

INTEGER(KIND=JPIM) :: nlevp1,nlevm1,jl,jk,jkp1,jkm1,itab,itabr

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

REAL(KIND=JPRB)    :: zgrrcp,zrgrav,zcdpr,zemc,zeps,zeps2,         &
     &                zcos,zpath,dtcle,ztrc,zuzc,zemi,             &
     &     zusq,zrads,ztrad,ztdrad,ztclo,ztdclo,zdtdt,zcl,zt,zabc, &
     &     zefcov,zw1,zw2,zw3,zw4,zw5,zw6,zw7,zfls,zq,zabs2,       &
     &     zq1,zq2,zq3,zq4,zf1,zf2,zf3,zf4,zdif1,zdif3,zdif4,      &
     &     zdtcle,ztrs,zrad,zsur,ztran,zcw1

REAL(KIND=JPRB)    :: zrpath,zrbpath,zw8,zw9,zetmax,               &
     &                eline,eh2o,a,b,x,x0,cx,t3,u,ue,uc,           &
     &                zalbr,ztrf,zabf,zapr,zfl,zarfl,zden1,zden2

!gj040203
REAL(KIND=JPRB)    :: csur1_mod,csur1_coeff,csur1_wv(nhor),        &
     &                zzq(nhor,nlev)
!gj040203
!     ---------------------------------------------------------
REAL(KIND=JPRB)    :: emice,emwat,frmod,tc,                        &
     &                wei, weisum, reqsum, rewsum


!sn20050606-b
REAL(KIND=JPRB)    :: zscos(nhor)
!sn20050606-e

!sn-b 28-Sep-2005
REAL(KIND=JPRB) :: fabso3(nlev)
REAL(KIND=JPRB) :: cadd(nlev)
REAL(KIND=JPRB) :: zcabs1
REAL(KIND=JPRB) :: zcabs2
!sn-e 28-Sep-2005
!     =========================================================
!

!
IF (LHOOK) CALL DR_HOOK('HLRADIA',0,ZHOOK_HANDLE)
!


!     ------------------------------
!     definition of local constants.
!     ------------------------------

      zeps=0.001_JPRB
      zeps2=0.00000001_JPRB
      zgrrcp=gravit/cpair
      zrgrav=1._JPRB/gravit
      zcdpr=cask/cpsref
      zalbr=0.70_JPRB
      ztrf=40._JPRB
      zabf=0.013_JPRB
      zapr=0.8_JPRB
      zetmax=3.47E-5_JPRB
      nlevp1=nlev+1_JPIM
      nlevm1=nlev-1_JPIM

!sn-b 28-Sep-2005
      zcabs1 = 0._JPRB
      DO jk=1,nlev
        jkp1=jk+1
!       ------------------------------------------------------------------
!       Tuning factor for longwave cooling (now vertically non-constant)
!       ------------------------------------------------------------------

!PR/MtR, 991012
!        cadd(jk)=1.16E-6_JPRB*(6._JPRB*hybf(jk)-2._JPRB)

        cadd(jk)=1.5E-6_JPRB*(3._JPRB*hybf(jk)-1._JPRB)

!       ----------------------------------------------------------------
!       Prescribe the vertical distribution of ozone shortwave absorption
!       ----------------------------------------------------------------

        x = LOG(1._JPRB+1000._JPRB*hybh(jkp1))
        zcabs2 = 1._JPRB-EXP(x*(-6.52978e-3_JPRB+x*(-0.178512_JPRB &
     &         +x*(7.13869e-2_JPRB + x*(-1.45003e-2_JPRB+x*7.36790e-4_JPRB)))))
        fabso3(jk) = zcabs2-zcabs1
        zcabs1 = zcabs2

      ENDDO
!sn-e 28-Sep-2005

!     ==================
!     Longwave radiation
!     ==================

!     -----------------------------------------------------------------
!     "slwup(jl)" is the area averaged infrared
!     radiative flux from surface. Blackbody radiation at model
!     half levels is "bb(jl,jk)". At top jk=1, at bottom jk=nlevp1.
!     -----------------------------------------------------------------
!
      DO jl=kstart,kstop
!
!lrtest This is to test consistent formulation of surface emissivity
!lrtest in RADIA and surface scheme. slwup now contains upward
!lrtest LW flux emitted by the surface plus reflected downwelling LW
!lrtest flux. Downwelling LW flux is taken from previous time step
!lrtest (zero at kstep 1, initialized in PHYS).
        zt=tsk(jl)*tsk(jl)*tsk(jl)*tsk(jl)
        slwup(jl)=stebol*emsurf(jl)*zt+(1._JPRB-emsurf(jl))*slwdn(jl)
!lrtest        slwup(jl)=stebol*zt
        bb(jl,1)=stebol*t(jl,1)*t(jl,1)*t(jl,1)*t(jl,1)

! bb(jl,nlevp1) is used as the effective emission temperature
! of the lowest layer. In order not to overestimate "heating from
! ground" it should be closer to the surface temperature than the layer
! mid-point temperature is. The semi-empirical approxmn below is based
! on an assumption of a logarithmic temperature profile in the lowest
! half-layer with a roughness length of a few cm.
!
        zt= (2._JPRB*t(jl,nlev) + tsk(jl))/3._JPRB
        bb(jl,nlevp1)=stebol*zt*zt*zt*zt
      ENDDO
!
!     -----------------------------------------------------------------
!     Security check for negative humidity.
!     -----------------------------------------------------------------
!
      DO jk=1,nlev
        DO jl=kstart,kstop
!
          zzq(jl,jk)=MAX(q(jl,jk),0._JPRB)
!
        ENDDO
      ENDDO
!     -----------------------------------------------------------------
!     Atmospheric blackbody radiation "bb(jl,jk)" at model half levels.
!     -----------------------------------------------------------------
      DO jk=2,nlev
        jkm1=jk-1
          DO jl=kstart,kstop
!
            zt=t(jl,jkm1) +(t(jl,jk)-t(jl,jkm1))* &
     &                     dpf(jl,jkm1)/(dpf(jl,jk)+dpf(jl,jkm1)+zeps)
            bb(jl,jk)=stebol*zt*zt*zt*zt
!
          ENDDO
      ENDDO
!     ------------------------------------------------------------------
!pr  The modification of LW clear-sky emisvities starts here (PR 990329)
!pr ********************************************************************

!pr Initializations
      DO jl=kstart,kstop
        qpath(jl,1) = 0._JPRB
        qepath(jl,1) = 0._JPRB
        qcpath(jl,1) = 0._JPRB
        qbpath(jl,nlevp1)=0._JPRB
        emiqu(jl,1) = 0._JPRB
        emiqb(jl,nlevp1) =0._JPRB
      ENDDO

      DO jk =2,nlevp1
        jkm1=jk-1
        DO jl=kstart,kstop

!pr Compute effective absorber amounts from the TOA downwards
!pr qpath(jl,jk), qepath(jl,jk), and qcpath(jl.jk) are the path lengths
! for H2O line absorption, H2O e-type continuum absorption and CO2
! absorption from the top of the atmosphere to the top of layer 'jk'.

          cx = pf(jl,jkm1)*dpf(jl,jkm1)*cpat
          t3 = t(jl,jkm1)*t(jl,jkm1)*t(jl,jkm1)
          zpath = zzq(jl,jkm1)*cx

          qepath(jl,jk)= qepath(jl,jkm1)+ zpath                      &
     &      *1.6078_JPRB*zzq(jl,jkm1)/(1._JPRB+0.6078_JPRB*zzq(jl,jkm1)) &
     &      *6.0202E+14_JPRB/(t3*t3+zeps)
          qcpath(jl,jk)= qcpath(jl,jkm1)+ cqco2* cx *t3/1.3824e+7_JPRB

!pr Computation of individual layer emissivity for the the calculation
!pr of 'dfrac(jl,jkm1)'.

          x = SQRT(SQRT(SQRT(zpath)))
          zemc=(x*x*x*x*(ceml1+x*(ceml2+x*(ceml3+x*ceml4))) &
     &          +cemadd) / (dpf(jl,jkm1)+zeps)

          dfrac(jl,jkm1) = cfrac1 / (cfrac1 +cfrac2*zemc)
! cbhs050822-b
          zpath = max( zpath, cqpmin )
! cbhs050822-e 
          qpath(jl,jk) = qpath(jl,jkm1) + zpath
        ENDDO

!pr ********************************************************************
!pr Computation of upward clear air emissivities (emiqu) from level JK
! to TOA
!pr ********************************************************************

!PR H2O e-type continuum
        DO jl=kstart,kstop
          ue= qepath(jl,jk)
          IF (ue < cpate) THEN
            econt(jl) = ue*(ceme1a+ue*ceme2a)
          ELSE
            x = SQRT(ue)
            econt(jl) = ceme1b+x*(ceme2b+x*(ceme3b+x*(ceme4b+x*ceme5b)))
          ENDIF
        ENDDO
!PR CO2
        DO jl=kstart,kstop
          uc= qcpath(jl,jk)
          IF (uc < cpatc) THEN
            x = SQRT(uc)
            eco2(jl) = x*(cemc1a+x*(cemc2a+x*cemc3a))
          ELSE
            x = LOG(uc)
            eco2(jl) = cemc1b+x*(cemc2b+x*(cemc3b+x*cemc4b))
          ENDIF
        ENDDO

        DO JL=KSTART,KSTOP
!PR H2O lines and p-type continuum
          u = qpath(jl,jk)
          x0 = SQRT(SQRT(u))
          x = SQRT(x0)
          eline=x0*x0*(ceml1+x*(ceml2+x*(ceml3+x*ceml4)))
!PR a and b are the "overlap factors" between water vapor line and
!continuum
!PR absorption, and between water vapor and CO2 absorption, respectively
          a=1._JPRB+x0*(ca1+x0*(ca2+x0*(ca3+x0*(ca4+x0*ca5))))
          b=1._JPRB+x0*(cb1+x0*(cb2+x0*(cb3+x0*(cb4+x0*cb5))))
!PR Total emissivity for water vapor
          eh2o= eline +a*(1._JPRB-eline)*econt(jl)
!PR Total clear air emissivity
          emiqu(jl,jk) = eh2o+b*(1._JPRB-eh2o)*eco2(jl)
        ENDDO
      ENDDO

!************************************************************************
!pr Computation of "downward" clear air emissivities (emiqb) between
! level JK
!pr and the surface
!***********************************************************************

      DO jk=1,nlev
!pr H2O e-type continuum
        DO jl=kstart,kstop
          ue= qepath(jl,nlevp1)-qepath(jl,jk)
          IF (ue < cpate) THEN
            econt(jl) = ue*(ceme1a+ue*ceme2a)
          ELSE
            x = SQRT(ue)
            econt(jl) = ceme1b+x*(ceme2b+x*(ceme3b+x*(ceme4b+x*ceme5b)))
          ENDIF
        ENDDO
!pr CO2
        DO jl=kstart,kstop
          uc= qcpath(jl,nlevp1)-qcpath(jl,jk)
          IF (uc < cpatc) THEN
            x = SQRT(uc)
            eco2(jl) = x*(cemc1a+x*(cemc2a+x*cemc3a))
          ELSE
            x = LOG(uc)
            eco2(jl) = cemc1b+x*(cemc2b+x*(cemc3b+x*cemc4b))
          ENDIF
        ENDDO
!pr H2O lines and p-type continuum
        DO jl = kstart,kstop
          u = qpath(jl,nlevp1)-qpath(jl,jk)
!pr qbpath (the water vapor path length from the sfc upwards) is still
!pr needed for shortwave calculations
          qbpath(jl,jk) = u
          x0= SQRT(SQRT(u))
          x = SQRT(x0)
          eline=x0*x0*(ceml1+x*(ceml2+x*(ceml3+x*ceml4)))
!PR a and b are the "overlap factors" between water vapor line and
!continuum
!PR absorption, and between water vapor and CO2 absorption, respectively
          a=1._JPRB+x0*(ca1+x0*(ca2+x0*(ca3+x0*(ca4+x0*ca5))))
          b=1._JPRB+x0*(cb1+x0*(cb2+x0*(cb3+x0*(cb4+x0*cb5))))
!PR Total emissivity for water vapor
          eh2o= eline +a*(1._JPRB-eline)*econt(jl)
!PR Total clear air emissivity
          emiqb(jl,jk) = eh2o+b*(1._JPRB-eh2o)*eco2(jl)
        ENDDO
      ENDDO

!pr  *******************************************************************
!pr  The modification of LW clear-sky emissivities ends here (PR 990329)
!pr  *******************************************************************
!     ------------------------------------------------------------------
!     Estimate vertically integrated cloud water content "cwin(jl,jk)"
!     ( g/m**2 ), the integral inside clouds, not grid box value. .
!     Compute emissivity "zemc" of clouds and a reduced effective
!     fractional cloud cover "efcov(jl,jk)"
!     ------------------------------------------------------------------
!
!  initialize for layer 1, assuming there are no clouds
!
        DO jl=kstart,kstop
           re(jl,1)=0._JPRB
           resw(jl,1)=0._JPRB
           cwin(jl,1)=0._JPRB
           efcov(jl,1)=0._JPRB
        ENDDO
!
      DO jk=1,nlev
        DO jl=kstart,kstop
          IF (totcov(jl,jk) > zeps) THEN
            zcw1=(clq(jl,jk)+cice(jl,jk))/(totcov(jl,jk)+zeps)
          ELSE
            zcw1=0._JPRB
          ENDIF
          cwin(jl,jk)=zrgrav*ckilgr*dpf(jl,jk)*zcw1
!
!  calculate the effective radius for water and ice
!  relax the droplet number towards the background value at
!  sigma=0.7, the background value is identical with the sea value
!--------------------------------------------
!
        frmod=frland(jl)*MAX(0._JPRB,(hybf(jk)-.7_JPRB)/.3_JPRB)
        rewat(jl,jk)=MAX(remn, cmmy*(creland*frmod+cresea*(1._JPRB-frmod)) &
     &                  *(zcw1*pf(jl,jk)/(rair*t(jl,jk)))**.33333333_JPRB)

! Fraction of ice.
        fice(jl,jk)  = MIN(cice(jl,jk)/(clq(jl,jk)+cice(jl,jk)+zeps2), &
     &                     1._JPRB)

! re for ice is function of T, after Ou & Liou,1993
        tc=MIN(-20._JPRB,t(jl,jk)-273._JPRB)
        reice(jl,jk)=.5_JPRB*(((.0012_JPRB*tc+.197_JPRB)*tc  &
     &               +12.42_JPRB)*tc+326.3_JPRB)
!
!  Emissivity is a function of effective radius, different for
!  water and ice.
!
        emwat=.0255_JPRB+.2855_JPRB*EXP(-.0890_JPRB*rewat(jl,jk))
        emice=.0202_JPRB+.2059_JPRB*EXP(-.0676_JPRB*reice(jl,jk))
        emc1(jl,jk)=(1._JPRB-fice(jl,jk))*emwat+fice(jl,jk)*emice
        zw1=emc1(jl,jk)*cwin(jl,jk)
!
          IF (zw1 < 0.5_JPRB) THEN
             zemc=zw1
!1.-MAX(1.-zw1,0.)
          ELSEIF (zw1 < 5._JPRB) THEN
             zemc=1._JPRB-EXP(-zw1)
          ELSE
             zemc=1._JPRB
          ENDIF
!
          efcov(jl,jk)=zemc*totcov(jl,jk)
!
        ENDDO
      ENDDO
!
!     ---------------------------------------------------------------
!     Determine maximum effective cloud cover "efcovu(jl,jk)"
!     valid for layers above "jk" , and the associated layer
!     number "icovu(jl,jk)".
!     ---------------------------------------------------------------
!
      DO jl=kstart,kstop
!
        imau(jl)=1_JPIM
        sumemi(jl)=0._JPRB
        tmpcov(jl)=0._JPRB
!
      ENDDO
!
      DO jk=1,nlev
        DO jl=kstart,kstop
!
          sumemi(jl)=sumemi(jl) + totcov(jl,jk)*cwin(jl,jk)
!
          zw1=emc1(jl,jk)*sumemi(jl)
          IF (zw1 < 0.5_JPRB) THEN
             emtotu(jl,jk)=zw1
!1.-MAX(1.-zw1,0.)
          ELSEIF (zw1 < 5._JPRB) THEN
             emtotu(jl,jk)=1._JPRB-EXP(-zw1)
          ELSE
             emtotu(jl,jk)=1._JPRB
          ENDIF
!
          efcovu(jl,jk)=efcov(jl,1)
          icovu(jl,jk)=imau(jl)
!
        ENDDO
      ENDDO
!
      DO jk=2,nlev
        jkm1=jk-1
          DO jl=kstart,kstop
!
            efcovu(jl,jk)=tmpcov(jl)
            icovu(jl,jk)=imau(jl)
            zemi=MAX( totcov(jl,jkm1)*emtotu(jl,jkm1),  &
     &                efcov(jl,jkm1) )
            IF( zemi >= tmpcov(jl) ) THEN
               efcovu(jl,jk)=zemi
               icovu(jl,jk)=jkm1
               tmpcov(jl)=zemi
               imau(jl)=jkm1
            ENDIF
!
          ENDDO
      ENDDO
!
      DO jl=kstart,kstop
!
        efcovu(jl,nlevp1)=tmpcov(jl)
        icovu(jl,nlevp1)=imau(jl)
        zemi=MAX( totcov(jl,nlev)*emtotu(jl,nlev),  &
     &            efcov(jl,nlev) )
        IF( zemi >= tmpcov(jl) ) THEN
          efcovu(jl,nlevp1)=zemi
          icovu(jl,nlevp1)=nlev
        ENDIF
!
      ENDDO
!
!     --------------------------------------------------------------
!     Estimate a total cloud emissivity "emtotb" from the bottom of
!     the atmosphere to the top of layer "jk"
!     ---------------------------------------------------------------
!
      DO jl=kstart,kstop
!
        sumemi(jl)=0._JPRB
        ima(jl)=nlev
        tmpcov(jl)=0._JPRB
!
      ENDDO
!
      DO jk=nlev,1,-1
        DO jl=kstart,kstop
!
          sumemi(jl)=sumemi(jl) + totcov(jl,jk)*cwin(jl,jk)
          zw1=emc1(jl,jk)*sumemi(jl)
          IF (zw1 < 0.5_JPRB) THEN
             emtotb(jl,jk)=zw1
!1.-MAX(1.-zw1,0.)
          ELSEIF (zw1 < 5._JPRB) THEN
             emtotb(jl,jk)=1._JPRB-EXP(-zw1)
          ELSE
             emtotb(jl,jk)=1._JPRB
          ENDIF
!
        ENDDO
      ENDDO
!
! initialize longwave fluxes
!---------------------------
      DO jl=kstart,kstop
        slwdn(jl)=0._JPRB
        slwnet(jl)=0._JPRB
        tlwnet(jl)=0._JPRB
      ENDDO

      DO jk=1,nlev+1
      DO jl=kstart,kstop
           dtlw(jl,jk)=0._JPRB
           lwnet(jl,jk)=0._JPRB
      ENDDO
      ENDDO

!gj040203
!gj040203 Moved calculation of clear sky surface radiation flux to here
!gj040203 as we wish to use radf (integrated water vapour emission) to
!gj040203 determine a correction that should be applied to clear sky
!gj040203 as the water vapour concentration in the atmosphere goes down
!gj040203 (emission from other gases & aerosols becomes fractionally
!gj040203 more important as water vapour concentrations decrease)
!gj040203 and to account for know deficiencies in the water vapour
!gj040203 emission at low WV concentrations...we make csur1 afunction
!gj040203 of the water vapour emission radf.
!gj040203
!     ---------------------------------------------------------------
!     Determination of sfc downwelling longwave radiation "slwdn(jl)"
!     At first a cloud free contribution is calculated
!     in a loop over all model layers.The final net radiation is
!     determined by adding a cloudy contribution  with weight
!     "efcovu(jl,nlevp1)".
!     ---------------------------------------------------------------
!
      DO jl=kstart,kstop
        lwdncl(jl)=0._JPRB
      ENDDO
!
!pr990410-begin
!       To be consistent with the computation of "heating from ground"
!       in the lowest layer, compute the contribution of the lowest
!       layer to the downward flux at the surface separately

      DO jl=kstart,kstop
        slwdn(jl) = bb(jl,nlevp1)*(emiqb(jl,nlev)-emiqb(jl,nlevp1))
        lwdncl(jl) = slwdn(jl)
      ENDDO
!pr990410-end
!pr990410 'nlev' changed to 'nlev-1'
      DO jk=nlev-1,1,-1
        jkp1=jk+1
          DO jl=kstart,kstop
!
            slwdn(jl)=slwdn(jl) + 0.5_JPRB*( bb(jl,jk)+bb(jl,jkp1) )  &
     &               *( emiqb(jl,jk) - emiqb(jl,jkp1) )
!
!gjlr------------------------------
!gjlr calculate clear sky emission below cloud base
!gjlr
           IF(jk >= (icovu(jl,nlevp1)))THEN
            lwdncl(jl)=lwdncl(jl)+0.5_JPRB*( bb(jl,jk)+bb(jl,jkp1) )  &
     &               *( emiqb(jl,jk) - emiqb(jl,jkp1) )
           ENDIF
!gjlr------------------------------
          ENDDO
      ENDDO
!gj040203
!lr test:cold temperature increase of SLWDN not applied 30.9.2003
      csur1_coeff=6.92e-4_JPRB
      csur1_mod=0._JPRB
      DO jl=kstart,kstop
       csur1_wv(jl)= csur1+csur1_mod
      ENDDO
!gj040203
!
      DO jl=kstart,kstop
!
!pr990329: The empirical correction for e-type continuum is no longer
! needed!
!pr   slwdn(jl)=slwdn(jl) + csur1_wv(jl) + zcsur4*SQRT( zzq(jl,nlev) ) +
!pr     +                       csur2*zzq(jl,nlev)
!gjlr        slwdn(jl)=slwdn(jl) + csur1_wv(jl)
!
!gjlr------------------------------
!gjlr Caluclate clear sky contribution to LW flux at surface
!gjlr it is a combination of clear sky flux form
!gjlr depth of atmosphere in clear portion of grid box plus
!gjlr clear contribution from below cloud base, multiplied
!gjlr by cloud fraction plus csur1_wv(jl) (missing gas)
!gjlr contribution, which is assumed to be a full depth of atmos
!gjlr contribution (for want of knowing how better to partition it)
!gjlr
        slwdn(jl)=( (1._JPRB-efcovu(jl,nlevp1))*(slwdn(jl)+csur1_wv(jl)) ) &
     &           +( efcovu(jl,nlevp1)*(lwdncl(jl)+csur1_wv(jl)) )
!gjlr------------------------------
        zsur=t(jl,nlev) -cdpsur*(t(jl,nlev) -t(jl,nlevm1))    &
     &                   /(pf(jl,nlev) -pf(jl,nlevm1)+zeps)
        zrad=stebol*zsur*zsur*zsur*zsur
!gjlr        zemi=MIN( slwdn(jl)/zrad, 1. )
!gjlr------------------------------
!gjlr zemi normalised cloudy flux contribution as a function
!gjlr clear sky emissivity. this is now calculated from cloud base
!gjlr to surface in lwdncl array
!gjlr
        zemi=MIN( lwdncl(jl)/zrad, 1._JPRB )
!gjlr------------------------------
        slwdn(jl)=slwdn(jl) +csur3*(1._JPRB-zemi)*efcovu(jl,nlevp1)  &
     &           *bb(jl,icovu(jl,nlevp1)+1)
        slwnet(jl)=slwdn(jl)-slwup(jl)
!lrtest        slwnet(jl)=emsurf(jl)*(slwdn(jl)-slwup(jl))
!lrtest use the form with emsurf if slwup=sigma*Tskin**4
!lrtest the form without emsurf is identical to this in case
!lrtest slwup(jl)=stebol*emsurf(jl)*zt+(1.-emsurf(jl))*slwdn(jl)
!lrtest both forms correspond the definitions of subroutine RAD2SURF
!
      ENDDO
!     ======================================================
!gj040203
!
!     Compute infrared heating effect of all layers except the upper-
!     most and the lowest one. The heating rate consists of the fol-
!     lowing terms "zq1,zq2,zq3,zq4" described below.
!     ---------------------------------------------------------------
!
      DO jk=nlevm1,2,-1
        jkm1=jk-1
        jkp1=jk+1
          DO jl=kstart,kstop
!
            zefcov=tmpcov(jl)
            zemi=MAX( totcov(jl,jkp1)*emtotb(jl,jkp1),  &
     &           efcov(jl,jkp1) )
            IF( zemi >= tmpcov(jl) ) THEN
              ima(jl)=jkp1
              zefcov=zemi
              tmpcov(jl)=zemi
            ENDIF
!
!           ------------------------------------------------------------
!           "zq1" is the flux difference across the clear fraction of
!           the layer with no overlying clouds.
!           ------------------------------------------------------------
            zw1=1._JPRB-MAX( efcov(jl,jk),efcovu(jl,jk) )
            zt=0.5_JPRB*(bb(jl,jk) +bb(jl,jkp1))
            zfls=(slwup(jl)-zt)*(emiqb(jl,jk)-emiqb(jl,jkp1))

            zq=zt*(emiqu(jl,jk)-emiqu(jl,jkp1))  &
     &        -cadd(jk)*dpf(jl,jk)/zgrrcp
            zq1=zw1*( zq +zfls )
!           ------------------------------------------------------------
!           "zq2" is the flux difference across the clear fraction of
!           the layer with overlying clouds.
!           ------------------------------------------------------------
            zw2=MAX( efcovu(jl,jk) -efcov(jl,jk),0._JPRB )
            zw3=MIN( MAX( zefcov-efcov(jl,jk), 0._JPRB), zw2 )
            zf2=MIN( (ph(jl,jk) -ph(jl,icovu(jl,jk)+1))/cpc, 1._JPRB )
            zq2=zw2*zq*zf2 + (zw2-zw3)*zfls
!           ------------------------------------------------------------
!           "zq3" is the flux difference across the cloudy fraction of
!           the layer with no overlying clouds.
!           ------------------------------------------------------------
            zw4=MAX( efcov(jl,jk)-efcovu(jl,jk), 0._JPRB )
            zw5=MIN( efcov(jl,jkp1),efcov(jl,jk) )
            zw6=MAX( zw5-efcovu(jl,jk), 0._JPRB )
            zw7=MIN( zefcov,efcov(jl,jk) )
            zw8=MAX( zw7-efcovu(jl,jk),0._JPRB )
!
            zf3=MIN( cpf/(ph(jl,ima(jl))-ph(jl,jkp1)+zeps),1._JPRB )
            zdif3=bb(jl,ima(jl)) -bb(jl,jkp1)
            zf4=MIN( cpf/(ph(jl,nlevp1)-ph(jl,jkp1)+zeps),1._JPRB )
            zdif4=slwup(jl) -bb(jl,jkp1)
!
!pr990329: The empirical correction for e-type continuum is no longer
! needed!
!pr            zq3=zw4*( -bb(jl,jk) +0.5*(bb(jl,jk) +bb(jl,jkm1))*
!pr + emiqu(jl,jk) +csur1_wv(jl) +zcsur4*SQRT( zzq(jl,jkm1) ) +
!pr     +                               csur2*zzq(jl,jkm1) -
!pr     +          zcs1*MIN( (1.-hybh(jk))/(1.-chybcr) ,1. ) )
            zq3=zw4*( -bb(jl,jk) +0.5_JPRB*(bb(jl,jk) +bb(jl,jkm1))  &
     &          *emiqu(jl,jk) +csur1_wv(jl)*hybh(jk))
            zq3=zq3 + (zw8-zw6)*zdif3*(zf3+dfrac(jl,jkp1)*(1.-zf3))
            zq3=zq3 + (zw4-zw8)*zdif4*(zf4+dfrac(jl,jkp1)*(1.-zf4))
!           ------------------------------------------------------------
!           "zq4" is the flux difference across the cloudy fraction of
!           the layer with overlying clouds.
!           ------------------------------------------------------------
            zw6=MIN( efcovu(jl,jk), efcov(jl,jk) )
            zw7=MIN(MIN( zefcov,efcov(jl,jk) ),efcovu(jl,jk) )
            zw8=MAX( zw6 -efcov(jl,jkm1) ,0._JPRB )
            zw9=MAX( zw7 -efcov(jl,jkp1), 0._JPRB )
            zf1=MIN( cpf/(ph(jl,jk)-ph(jl,icovu(jl,jk)+1)+zeps),1._JPRB )
            zdif1=bb(jl,icovu(jl,jk)+1) -bb(jl,jk)
!
            zq4=zw8*zdif1*( zf1 +dfrac(jl,jkm1)*(1._JPRB-zf1) )
            zq4=zq4 + zw9*zdif3*( zf3 +dfrac(jl,jkp1)*(1._JPRB-zf3) )
            zq4=zq4 + (zw6-zw7)*zdif4*( zf4+dfrac(jl,jkp1)*(1._JPRB-zf4) )
!
!           -----------------------------------------------------------
!           Infrared heating rate "dtlw(jl,jk) in layer "jk" due to
!           all terms zq1, zq2, zq3 and zq4
!           ---------------------------------------------------------
!
            dtlw(jl,jk)=zgrrcp*( zq1 +zq2 + zq3 + zq4 )/dpf(jl,jk)
!
        ENDDO
      ENDDO
!
!     ---------------------------------------------------------------
!     Temperature tendencies of uppermost layer and of lowest model
!     layer.
!     ---------------------------------------------------------------
!
      DO jl=kstart,kstop
!
!pr990329 Assume pure "cooling to space" in the uppermost layer,
! instead of setting the temperature tendency to zero
!pr     dtdt(jl,1)=0.
        dtlw(jl,1)=0.5_JPRB*(bb(jl,1)+bb(jl,2))*(emiqu(jl,1)-emiqu(jl,2))  &
     &                *zgrrcp/(dpf(jl,1)+zeps)
!       -------------------------------------------------------------
        zw1=1._JPRB-MAX( efcov(jl,nlev),efcovu(jl,nlev) )
        zt=bb(jl,nlevp1)
        zfls=(slwup(jl)-zt)*(emiqb(jl,nlev)-emiqb(jl,nlevp1))

        zq=zt*(emiqu(jl,nlev)-emiqu(jl,nlevp1))  &
     &        -cadd(nlev)*dpf(jl,nlev)/zgrrcp
        zq1=zw1*( zq +zfls )
!       -------------------------------------------------------------
        zw2=MAX( efcovu(jl,nlev) -efcov(jl,nlev), 0._JPRB )
        zf2=MIN( (ph(jl,nlev) -ph(jl,icovu(jl,nlev)+1))/cpc, 1._JPRB )
        zq2=zw2*( zq*zf2 + zfls )
!       -------------------------------------------------------------
        zw4=MAX( efcov(jl,nlev) -efcovu(jl,nlev), 0._JPRB )
!
!pr990329: The empirical correction for e-type continuum is no longer
! needed!
        zq3=zw4*( -bb(jl,nlev) +0.5_JPRB*( bb(jl,nlev) +bb(jl,nlevm1)) &
     &       *emiqu(jl,nlev) + csur1_wv(jl)*hybh(nlev) - bb(jl,nlevp1) &
     &       +slwup(jl))
!lrcj+emiqu(jl,nlev) +csur1*hybh(nlev) -bb(jl,nlevp1) +slwup(jl))
!
!       -------------------------------------------------------------
        zw6=MIN( efcovu(jl,nlev), efcov(jl,nlev) )
        zw9=MAX( zw6 -efcov(jl,nlevm1), 0._JPRB )
        zf1=MIN( cpf/(ph(jl,nlev)-ph(jl,icovu(jl,nlev)+1)+zeps),1._JPRB )
        zdif1=bb(jl,icovu(jl,nlev)+1) -bb(jl,nlev)
!
        zq4=zw9*zdif1*(zf1 +dfrac(jl,nlevm1)*(1._JPRB-zf1))
        zq4= zq4 + zw6*( slwup(jl) -bb(jl,nlevp1) )
!
!       -------------------------------------------------------------
!
        dtlw(jl,nlev)=zgrrcp*( zq1 + zq2 + zq3 + zq4 )/dpf(jl,nlev)
!
      ENDDO
!
!     ======================================================
!
!     ===================
!     Shortwave radiation
!     ===================
!


!     local solar zenith angle:
!     -------------------------

      DO jl=kstart,kstop
        zcos=scos(jl)
        scosre(jl) = zcos
        zcos=MAX( zcos, cosmin )
        zscos(jl)=zcos
        scos03(jl)=zcos**0.3_JPRB
      ENDDO
!

      DO jl=kstart,kstop

        fstopc(jl)=0._JPRB
        sswdn(jl)=0._JPRB
        sswnet(jl)=0._JPRB
        tswnet(jl)=0._JPRB
        tswdn(jl)=0._JPRB
        DO jk=1,nlev+1
           swnet(jl,jk)=0._JPRB
           dtsw(jl,jk)=0._JPRB
        ENDDO

      ENDDO
!
!     Initialize horizontal arrays
!     ----------------------------
!
      DO jl=kstart,kstop
!
        covmax(jl)=0._JPRB
        sumcwi(jl)=0._JPRB
        trans(jl)=1._JPRB
        cloabs(jl)=0._JPRB
        ima(jl)=nlev+1
        ibot(jl)=nlev
!
      ENDDO
!
! Solar angle correction to surface alb (slightly modified by PR 990327)
! ----------------------------------------------------------------------
      DO jl = kstart,kstop
        salbcor(jl)=0.2_JPRB/(1._JPRB+zscos(jl)) - 0.12_JPRB
        salbcor(jl)=MAX(salbcor(jl),0._JPRB)
        wsalb(jl)=albedo(jl)+salbcor(jl)
      ENDDO
!     ------------------------------------------------------
!     Determine maximum cloud cover "covmax" in the vertical
!     column.
!     ------------------------------------------------------
!
      DO jk=1,nlev
        DO jl=kstart,kstop
!
          IF( totcov(jl,jk) > covmax(jl) ) THEN
            covmax(jl)=totcov(jl,jk)
          ENDIF
!
          IF( (totcov(jl,jk) > zeps).AND.(ima(jl) > nlev) ) THEN
            ima(jl)=jk
          ENDIF
          jkm1=MAX(1,jk-1)
          IF ( (totcov(jl,jk) < zeps).AND.(totcov(jl,jkm1) > zeps) ) THEN
             ibot(jl)=jk-1
          ENDIF
!
        ENDDO
      ENDDO
!
!     ------------------------------------------------------
!     Define effective radius resw for SW calculations
!     ------------------------------------------------------
!
        DO jl=kstart,kstop
           rewsum=0._JPRB
           reqsum=0._JPRB
           weisum=0._JPRB
           DO jk=1,nlev
              jkm1=MAX(1,jk-1)
              req(jl,jk)=a1*reice(jl,jk)+a2*zscos(jl)+a3
              wei=cice(jl,jk)*dpf(jl,jk)
              reqsum=reqsum+wei*req(jl,jk)
              weisum=weisum+wei
              wei=clq(jl,jk)*dpf(jl,jk)
              rewsum=rewsum+wei*rewat(jl,jk)
              weisum=weisum+wei
              IF (weisum > cqpmin) THEN
                 resw(jl,jk)=(reqsum+rewsum)/weisum
              ELSE
                 resw(jl,jk)=0._JPRB
              ENDIF
              IF ((clq(jl,jk)+cice(jl,jk)) > 1.0E-08_JPRB) THEN
                 resw(jl,jk)=MAX(remn,resw(jl,jk))
              ELSE
                 resw(jl,jk)=resw(jl,jkm1)
              ENDIF
!
           ENDDO
        ENDDO
!
!
!     Compute downward solar flux "fstopc(jl)" at the top of
!     the uppermost cloud layer.
!     ------------------------------------------------------
!
      DO jl=kstart,kstop
!
        IF( ima(jl) <= nlev ) THEN
!
!lrkw Define zalbr from cloud properties
!lrkw Calculation copied here from trans/abs calculations below
!lrkw
          DO jk=ima(jl),ibot(jl)
             sumcwi(jl)=sumcwi(jl)+cwin(jl,jk)
          ENDDO
          ztrc=(b13a*resw(jl,ibot(jl))+b13b)*(zscos(jl)+b14)
          ztrc=ztrc/(ztrc+sumcwi(jl))
          zabs2=(b10a*resw(jl,ibot(jl))+b10b)*(zscos(jl)  &
     &         +b11)*LOG(1._JPRB+b12*sumcwi(jl))
          zalbr=MAX(1._JPRB-ztrc-zabs2,0._JPRB)
          sumcwi(jl)=0._JPRB

          zuzc=SQRT( qpath(jl,ima(jl))/zscos(jl))
          zusq=SQRT( zuzc )
          fstopc(jl)=sa*zscos(jl)*(1._JPRB-0.024_JPRB/SQRT(zscos(jl)) &
     &               -0.11_JPRB*caak*zusq -zcdpr*pf(jl,ima(jl)-1)     &
     &               *( 0.28_JPRB/(1._JPRB+6.43_JPRB*zscos(jl))       &
     &               -0.07_JPRB*zalbr ) )
        ELSE
          fstopc(jl)=sa*scosre(jl)
        ENDIF
        fstopc(jl)=MAX(0._JPRB,fstopc(jl))
!
      ENDDO
!
!     solar radiative heating by H2O-absorption
!     (gas+cloud droplets);
!     start main loops:
!     ------------------------------------------------------
!
      DO jk=1,nlev
        jkp1=jk+1
          DO jl=kstart,kstop
!
!           ----------------------------------------------------------
!           Clear sky part as in Savijaervi (J. Appl. Meteor. 1990)
!           ( correction by BHS,i.e. multiplication of "dtcle"
!           by zscos(jl) to produce correct effect per unit area.
!           ----------------------------------------------------------
            zpath=0.5_JPRB*( qpath(jl,jkp1) + qpath(jl,jk) )
!lr
            zrbpath=qpath(jl,nlevp1)/zscos(jl)
            zrpath=0.5_JPRB*crefrad*( qbpath(jl,jkp1) + qbpath(jl,jk) ) &
     &             +zrbpath
!lr
!
            IF ( zpath < cpatsh ) THEN
!           --------------------------
!lr
!lr In dry case exponents for incoming radiation and 'shtab' for
!lr reflected radiation
!lr
               zw1=caadry*(zpath/zscos(jl))**(-cbbdry)
               itabr=NINT( 200._JPRB*zrpath )
               itabr=MAX0( MIN0(itabr,ntabm),1 )
               dtcle=sa*csac*zzq(jl,jk)*pf(jl,jk)*                    &
     &              (                                                 &
     &              zw1                                               &
     &              +caahum*albedo(jl)*crefrad*zscos(jl)*shtab(itabr) &
     &              )                                                 &
     &              +1.7E-06_JPRB*scos03(jl)
            ELSE
!lr
!lr In humid case 'shtab' for incoming and reflected radiation
!lr
              itab=NINT( 200._JPRB*zpath/zscos(jl) )
              itab=MAX0(MIN0( itab,ntabm ),1 )
              itabr=NINT( 200._JPRB*zrpath )
              itabr=MAX0( MIN0(itabr,ntabm),1 )
              dtcle=sa*csac*zzq(jl,jk)*pf(jl,jk)*caahum*        &
     &             (                                            &
     &              shtab(itab)                                 &
     &              +albedo(jl)*crefrad*zscos(jl)*shtab(itabr)  &
     &             )                                            &
     &             +1.7E-06_JPRB*scos03(jl)
            ENDIF
!
!pr990329 Add stratospheric ozone absorption to clear-sky SW heating
            dtcle = dtcle+0.024_JPRB*sa*SQRT(zscos(jl))*zgrrcp  &
     &           *fabso3(jk)/(dpf(jl,jk)+zeps)
!
!           ----------------------------------------------------------
!           Determine shortwave radiative temperature tendency "dtsw".
!           Cloud transmission and absorbtion from Slingo, Liou, et al.
!           ----------------------------------------------------------
!
            zabc=zabf*(1.4_JPRB +zscos(jl))
            ztrc=ztrf*(0.5_JPRB +zscos(jl))
!
!     Make transmission depend on re
!     ------------------------------
            ztrc=(b13a*resw(jl,jk)+b13b)*(zscos(jl)+b14)
            IF( jk >= ima(jl) ) THEN
              ztran=trans(jl)
            ELSE
              ztran=1.0_JPRB
            ENDIF
!----------------------------------------------------------------------
! An incredible experiment based on an ECMWF idea: multiply cwin by 0.8
! to simulate the effect of cloud horizontal inhomogeneity, but do not
! touch effective radius calculated above. This probably depends on grid
! size, as does totcov already ... Multiplying here only affects SW
! calculations.
!
            cwin(jl,jk)=0.8_JPRB*cwin(jl,jk)
!----------------------------------------------------------------------
!lrkw: make absorption depend on re
!aslr-07042003: bug in cloud absorption corrected
!----------------------------------------------------------------------

            cloabs(jl)=(b10a*resw(jl,jk)+b10b)*(zscos(jl)+b11) &
     &           *LOG(1._JPRB+b12*sumcwi(jl))
            sumcwi(jl)=sumcwi(jl)+totcov(jl,jk)*cwin(jl,jk)    &
     &           /(covmax(jl) +zeps)
            zabs2=(b10a*resw(jl,jk)+b10b)*(zscos(jl)+b11)      &
     &           *LOG(1._JPRB+b12*sumcwi(jl))
            zw1=MAX(0._JPRB,zabs2-cloabs(jl))

!----------------------------------------------------------------------

            zdtcle=dtcle*covmax(jl)*ztran
!
            IF (scosre(jl) <= 0) THEN
               dtsw(jl,jk)=0._JPRB
            ELSE
               dtsw(jl,jk)=zgrrcp/(dpf(jl,jk)+zeps)      &
     &              *covmax(jl)*fstopc(jl)*zw1           &
     &              +zdtcle + dtcle*(1._JPRB-covmax(jl))
            ENDIF
!
            trans(jl)=ztrc/(ztrc +sumcwi(jl))
            zabc=ztran -trans(jl)
            zabc=MAX( zabc, ztran*dtcle*dpf(jl,jk)/      &
     &           (zgrrcp*fstopc(jl)+zeps) )
            trans(jl)=MIN( 1.0_JPRB, MAX( ztran-zabc, 0.0_JPRB ) )
            trans(jl)=MIN(trans(jl),ztran)
!
!           ----------------------------------------------------------
!           Net surface shortwave radiative flux density at the ground
!           ----------------------------------------------------------
            IF( jk == nlev ) THEN
              zuzc=SQRT( qpath(jl,nlevp1)/zscos(jl) )
              zusq=SQRT( zuzc )
              ztrs=sa*zscos(jl)*(1._JPRB -0.024_JPRB/SQRT(zscos(jl))  &
     &             -0.11_JPRB*caak*zusq -zcdpr*pf(jl,nlev)            &
     &             *( 0.28_JPRB/(1._JPRB +6.43_JPRB*zscos(jl))        &
     &             -0.07_JPRB*wsalb(jl) ) )
!
              zrads=ztrs*(1._JPRB-covmax(jl))                     &
     &              + fstopc(jl)*covmax(jl)*trans(jl)/            &
!bhs940411 local variable 'zapr' introduced instead of '0.8'
     &              (1._JPRB -wsalb(jl)*(1._JPRB-trans(jl))*zapr)
!pr940411 For computational reasons, a minimum value 'scosmin' has been
!  assumed above for the cosine of solar zenith angle. However, if the
!  sun is really below the horizon, 'zrads' should be set to zero
!              if(scosre(jl) <= 0.) zrads=0.
              zrads=MAX(0._JPRB,zrads)
              sswdn(jl)=zrads
              sswnet(jl)=(1._JPRB-wsalb(jl))*sswdn(jl)
!
            ENDIF
!
          ENDDO
      ENDDO
!     ----------------------------------------------------------------
!bhs940411-begin
!     Include absorption of radiation from reflected beams
!     in cloudy part of grid box.
!     ----------------------------------------------------------------
      DO jk=1,nlev
        DO jl=kstart,kstop
!
          zfl=fstopc(jl)*covmax(jl)*trans(jl)
          zden1=wsalb(jl)*(1._JPRB-trans(jl))
          zden2=zden1*zapr
          IF( jk >= ima(jl) ) THEN
              zarfl=zgrrcp*zfl*( 1._JPRB/(1._JPRB-zden1)  &
     &              -1._JPRB/(1._JPRB-zden2) )/           &
     &              (ph(jl,nlevp1)-ph(jl,ima(jl))+zeps)
          ELSE
              zarfl=0.0_JPRB
          ENDIF

!pr 990327 The absorption of reflected radiation should also be
!pr 990327 accounted for in shortwave heating.
!pr940411 For computational reasons, a minimum value 'scosmin' has been
! assumed above for the cosine of solar zenith angle. However, if the
! sun is  really below the horizon, 'zarfl' should be set to zero

          IF (scosre(jl) <= 0.) zarfl=0._JPRB
          dtsw(jl,jk)=dtsw(jl,jk) + zarfl

!lr ---------------------------------------------------
!lr Total radiative heating as a sum of LW and SW parts
!lr ---------------------------------------------------

            dtdt(jl,jk)=dtlw(jl,jk)+dtsw(jl,jk)

        ENDDO
      ENDDO
!
!     ----------------------------------------------------------
!     Predicted temperature changes in the uppermost stra-
!     tosphere ( for "hybf(j) < hybcr" ) are neglected.
!lrpr now hybcr = 0, thus these lines do not have any effect
!     ----------------------------------------------------------
!
!lr      DO jk=1,nlev
!lr        DO jl=kstart,kstop
!lr
!lr          if( hybf(jk) < chybcr ) THEN
!lr             dtdt(jl,jk)=0.0
!lr             dtsw(jl,jk)=0.0
!lr          ENDIF
!lr
!lr        ENDDO
!lr      ENDDO
!
!     ----------------------------------------------------------------
!     Determine SW and LW net radiative flux densities (W/m2)
!     between layers.
!     ----------------------------------------------------------------
!
      DO jl=kstart,kstop
         swnet(jl,nlevp1)=sswnet(jl)
         lwnet(jl,nlevp1)=slwnet(jl)
      ENDDO

      DO jk=nlev,1,-1
        jkp1=jk+1
          DO jl=kstart,kstop
            swnet(jl,jk)=swnet(jl,jkp1)     &
     &      + dtsw(jl,jk)*dpf(jl,jk)/zgrrcp
            lwnet(jl,jk)=lwnet(jl,jkp1)     &
     &      + dtlw(jl,jk)*dpf(jl,jk)/zgrrcp
          ENDDO
      ENDDO
!
      DO jl=kstart,kstop
         tswnet(jl)=swnet(jl,1)
         tswdn(jl)=MAX(0._JPRB,sa*scosre(jl))
         tlwnet(jl)=lwnet(jl,1)
      ENDDO
!
!     -----------------------------------------------------------
!l    Do statistics of clouds and radiation
!     -----------------------------------------------------------
!
      DO jk=1,nlev
!
        ztrad=strad(jk)
        ztdrad=stdrad(jk)
        ztclo=stclo(jk)
        ztdclo=stdclo(jk)
!
        DO jl=kstart,kstop
!
          zcl=totcov(jl,jk)
          zdtdt=dtdt(jl,jk)
          ztrad=ztrad + zdtdt
          ztdrad=ztdrad + zdtdt*zdtdt
          ztclo=ztclo + zcl
          ztdclo=ztdclo + zcl*zcl
!
        ENDDO
!
        IF (lstat) THEN
!       ------------------------------------------------------
!l      update strad(jk),stdrad(jk),stclo(jk) and stdclo(jk)
!       ------------------------------------------------------
          strad(jk)=ztrad
          stdrad(jk)=ztdrad
          stclo(jk)=ztclo
          stdclo(jk)=ztdclo
        ENDIF
!       -----
!
      ENDDO
!

IF (LHOOK) CALL DR_HOOK('HLRADIA',1,ZHOOK_HANDLE)
END SUBROUTINE HLRADIA
