!options xopt(noeval)
  subroutine hlconds(                                          &
!   
!    integers and logicals
     &                 kcall,        knhor,         knlev,     &
     &                 kstart,       kstop,         kstep,     &                      
     &                 pdtime,       pconacc,       pdtheta,   & 
     &                 ldstat,       ldupd,                    &
!
!    prognostic variables 
     &                 pu,           pv,            pt,        &
     &                 pq,           pcw,           pcice,     &
     &                 pqampli,                                &
!
!    diagnostic variables 
     &                 pomf,         ptotcov,       pfrland,   &  
     &                 pdtdtin,      pdtdt,         pdqdtin,   &
     &                 pdqdt,        pdcwdin,       pdcwdt,    &
     &                 pdicedin,     pdicedt,                  &
     &                 ppf,          pdpf,          pps,       &
     &                 pdpsdin,      pahyb,         pbhyb,     &
!
!    fluxes/tendencies 
     &                 pdifcq,       pdifcqn,       pdifcql,   &
     &                 pdifcs,       pfccql,        pfccqn,    &
     &                 pfplcl,       pfplcn,        pfplsl,    &
     &                 pfplsn,       pfcsql,        pfcsqn     )
!
!     ===============================================================
!     PURPOSE:
!     --------   
!     Parameterize the effect of C C P E =
!     Cloud Condensation Precipitation Evaporation processes.
!     A detailed documentation of the scheme (April 2003)
!     is provided in DMI Technical report no. 02-10.
!     References to related work is included in this report.
!     The scheme is called 'STRACO' (Soft TRAnsition COndensation)
!
!     INTERFACE:  subroutine 'conds' called from subroutine 'straco'
!     ----------
!
!     EXTERNAL SUBROUTINES:
!     ---------------------
!     'hlqcampli'    ( computes relative amplitude of total
!                      humidity variations in grid box )
!     'hlnocondcv'   ( prepares for condensation without
!                      convective parameterization in 'hlcondcv' )
!     'hlcondcv'     ( computes heating and moistening due to
!                      convection )
!     'hlcloudcv'    ( computes cloud cover in all model layers )
!
!     'hlcondst'     ( computes heating and moistening due to
!                      stratiform condensation )
!     'hlprevap'     ( computes precipitation release and evaporation
!                      of precipitation )
!
!
!     LITTERATURE:   DMI Technical Report no. 02-10.
!     ------------   ( Available from the
!                    Danish Meteorological Institute )
!     AUTHOR:
!     -------
!     Bent H. Sass, (DMI), based on the research during the
!                    the HIRLAM I-V projects.
!                  
!     MODIFICATIONS:
!     ------------- 
!     Original version for ALADIN/ARPEGE: 2005-12-27
!
!     =========================================================
!     1. Declarations     
!     ---------------
!     1.1: MODULES USED:
!
use parkind1  ,only : jpim     ,jprb
use yomhook   ,only : lhook    ,dr_hook
use yhloption ,only : hloption
use yhlconst  ,only : gravit
!
!     1.2: Declaration of arguments
!     -----------------------------
      implicit none                                                           
!                                                                             
!                                                                             
! Scalars and logicals 
!
integer(kind=jpim),intent(in)    ::  kcall    ! mode of call 
integer(kind=jpim),intent(in)    ::  knhor    ! hor. loop dimension
integer(kind=jpim),intent(in)    ::  knlev    ! number of vert. lev.
integer(kind=jpim),intent(in)    ::  kstart   ! start index of loops
integer(kind=jpim),intent(in)    ::  kstop    ! end index of loops 
integer(kind=jpim),intent(in)    ::  kstep    ! step no. in forecast
real(kind=jprb),   intent(in)    ::  pdtime   ! time step (s)
real(kind=jprb),   intent(in)    ::  pconacc  ! factor for accum. statistics
real(kind=jprb),   intent(in)    ::  pdtheta  ! model resolution (deg.)
!
logical,           intent(in)    ::  ldstat   ! statistics switch
logical,           intent(in)    ::  ldupd    ! stratiform cond. on preliminary
!                                               forecast values or on old values
!
! Prognostic variables
!
real(kind=jprb),   intent(in)    ::  pu(knhor,knlev)    
!                                    first horiz. wind component  (m/s) 
real(kind=jprb),   intent(in)    ::  pv(knhor,knlev)
!                                    second horiz. wind component (m/s)  
real(kind=jprb),   intent(in)    ::  pt(knhor,knlev)
!                                    temperature (K)
real(kind=jprb),   intent(in)    ::  pq(knhor,knlev)
!                                    specific humidity    (kg/kg)
real(kind=jprb),   intent(inout) ::  pcw(knhor,knlev)
!                                    specific cloud water (kg/kg) 
real(kind=jprb),   intent(inout) ::  pcice(knhor,knlev)
!                                    specific cloud ice   (kg/kg)
real(kind=jprb),   intent(inout) ::  pqampli(knhor,knlev)
!                                    amplitude of hum. fluctuations
!
! Diagnostic variables 
!
real(kind=jprb),   intent(in)    ::  pomf(knhor,knlev)
!                                    vertical velocity (Pa/s)
real(kind=jprb),   intent(inout) ::  ptotcov(knhor,knlev)
!                                    fractional cloud cover
real(kind=jprb),   intent(in)    ::  pfrland(knhor)
!                                    fraction of land
real(kind=jprb),   intent(inout) ::  pdqdtin(knhor,knlev)
!                                    input specific humidity tendency (1/s) 
real(kind=jprb),   intent(inout) ::  pdqdt(knhor,knlev)
!                                    specific humidity tendency (1/s)
real(kind=jprb),   intent(inout) ::  pdcwdin(knhor,knlev)
!                                    input specific cloud water tendency (1/s)  
real(kind=jprb),   intent(inout) ::  pdcwdt(knhor,knlev)
!                                    specific cloud water tendency (1/s)
real(kind=jprb),   intent(inout) ::  pdicedin(knhor,knlev)
!                                    input specific cloud ice tendency (1/s) 
real(kind=jprb),   intent(inout) ::  pdicedt(knhor,knlev)
!                                    specific cloud ice tendency (1/s)
real(kind=jprb),   intent(inout) ::  pdtdtin(knhor,knlev)
!                                    input temperature tendency (K/s) 
real(kind=jprb),   intent(inout) ::  pdtdt(knhor,knlev)
!                                    temperature tendency (K/s)
real(kind=jprb),   intent(in)    ::  ppf(knhor,knlev)
!                                    full level pressure (Pa) 
real(kind=jprb),   intent(in)    ::  pdpf(knhor,knlev)
!                                    pressure thickness (half level diff. in Pa)
real(kind=jprb),   intent(in)    ::  pps(knhor)
!                                    surface pressure (Pa) 
real(kind=jprb),   intent(in)    ::  pdpsdin(knhor)
!                                    input surface pressure tendency (Pa/s)
real(kind=jprb),   intent(in)    ::  pahyb(knhor,knlev+1)
!                                    hybrid (A) type of parameter (Pa)
real(kind=jprb),   intent(in)    ::  pbhyb(knhor,knlev+1)
!                                    hybrid (B) type of parameter 
!
! Fluxes 
!
real(kind=jprb),   intent(inout) ::  pdifcq(knhor,0:knlev)
!                                    convective flux of spec. hum.  
real(kind=jprb),   intent(inout) ::  pdifcql(knhor,0:knlev)
!                                    convective flux of liquid water
real(kind=jprb),   intent(inout) ::  pdifcqn(knhor,0:knlev) 
!                                    convective flux of ice
real(kind=jprb),   intent(inout) ::  pdifcs(knhor,0:knlev)
!                                    convective flux of enthalpy
real(kind=jprb),   intent(inout) ::  pfccql(knhor,0:knlev)
!                                    convective liquid condensation flux
real(kind=jprb),   intent(inout) ::  pfccqn(knhor,0:knlev)
!                                    convective ice condensation flux
real(kind=jprb),   intent(inout) ::  pfcsql(knhor,0:knlev)
!                                    stratiform liquid condensation flux
real(kind=jprb),   intent(inout) ::  pfcsqn(knhor,0:knlev)
!                                    stratiform ice condensation flux
real(kind=jprb),   intent(inout) ::  pfplcl(knhor,0:knlev)
!                                    convective liquid precipitation flux
real(kind=jprb),   intent(inout) ::  pfplcn(knhor,0:knlev)
!                                    convective ice condensation flux
real(kind=jprb),   intent(inout) ::  pfplsl(knhor,0:knlev)
!                                    stratiform liquid precipitation flux
real(kind=jprb),   intent(inout) ::  pfplsn(knhor,0:knlev)  
!                                    stratiform ice precipitation flux 
!
!========================================================================
! 1.3 Work arrays used for computations in various subroutines  
! ----------------------------------------------------------------------- 
!
! First indicator arrays which are integer arrays.
!
integer(kind=jpim)      ::  jlabcv(knhor,knlev)
integer(kind=jpim)      ::  jlabc(knhor,knlev)
integer(kind=jpim)      ::  jlab(knhor,knlev)
integer(kind=jpim)      ::  jindic(knhor)
!
! Other work arrays 
!
real(kind=jprb)         ::  zrhuc(knhor,knlev)
real(kind=jprb)         ::  zdcusn(knhor)
real(kind=jprb)         ::  zdstsn(knhor)
real(kind=jprb)         ::  zmr(knhor)
real(kind=jprb)         ::  zpcoef(knhor)
real(kind=jprb)         ::  zpsp(knhor)
real(kind=jprb)         ::  zrk1(knhor)
real(kind=jprb)         ::  zrk2(knhor)
real(kind=jprb)         ::  zldcp(knhor,knlev)
real(kind=jprb)         ::  zdqsdt(knhor)
real(kind=jprb)         ::  zdqsdp(knhor)
real(kind=jprb)         ::  zqmax(knhor)
real(kind=jprb)         ::  zqsatc(knhor)
real(kind=jprb)         ::  zqsat(knhor,knlev)
real(kind=jprb)         ::  zqp(knhor,knlev)
real(kind=jprb)         ::  ztp(knhor,knlev)
real(kind=jprb)         ::  zcwp(knhor,knlev)
real(kind=jprb)         ::  zcicep(knhor,knlev)
real(kind=jprb)         ::  ztc(knhor,knlev)
real(kind=jprb)         ::  zqc(knhor,knlev)
real(kind=jprb)         ::  zrhu(knhor,knlev)
real(kind=jprb)         ::  zqliq(knhor,knlev)
real(kind=jprb)         ::  ztcdif(knhor,knlev)
real(kind=jprb)         ::  zqcdif(knhor,knlev)
real(kind=jprb)         ::  zqac(knhor,knlev)
real(kind=jprb)         ::  zdptot(knhor,knlev)
real(kind=jprb)         ::  zdpcld(knhor,knlev)
real(kind=jprb)         ::  zbfrac(knhor,knlev)
real(kind=jprb)         ::  zdift(knhor,knlev)
real(kind=jprb)         ::  zdifq(knhor,knlev) 
real(kind=jprb)         ::  zbu(knhor,knlev)
real(kind=jprb)         ::  zbuca(knhor,knlev)
real(kind=jprb)         ::  zgpot(knhor,knlev)
real(kind=jprb)         ::  zscdif(knhor,knlev)
real(kind=jprb)         ::  zdifs(knhor,knlev)
real(kind=jprb)         ::  zdptop(knhor,knlev)
real(kind=jprb)         ::  zcptop(knhor,knlev)
real(kind=jprb)         ::  zcpcld(knhor,knlev)
real(kind=jprb)         ::  zten(knhor,knlev)
real(kind=jprb)         ::  ztentop(knhor,knlev)
real(kind=jprb)         ::  ztencld(knhor,knlev)
real(kind=jprb)         ::  zqentop(knhor,knlev)
real(kind=jprb)         ::  zqencld(knhor,knlev)
real(kind=jprb)         ::  zqen(knhor,knlev)
real(kind=jprb)         ::  zqcen(knhor,knlev)
real(kind=jprb)         ::  zqcetop(knhor,knlev)
real(kind=jprb)         ::  zqcecld(knhor,knlev)
real(kind=jprb)         ::  zimfac(knhor,knlev)
real(kind=jprb)         ::  ztet(knhor,knlev)
real(kind=jprb)         ::  zcoefh(knhor,knlev)
real(kind=jprb)         ::  zedep(knhor)
real(kind=jprb)         ::  zwq(knhor,knlev)
real(kind=jprb)         ::  zwql(knhor,knlev)
real(kind=jprb)         ::  zwqi(knhor,knlev)
real(kind=jprb)         ::  zwt(knhor,knlev)
!
!   -----------------------------------------------------------
!   1.4 Inherited arrays related to previous HIRLAM diagnostics
!
real(kind=jprb)         ::  zcov2d(knhor)
real(kind=jprb)         ::  zcwpath(knhor)
real(kind=jprb)         ::  zdraindt(knhor)
real(kind=jprb)         ::  zdsnowdt(knhor)
real(kind=jprb)         ::  zpreta(knhor,knlev)
real(kind=jprb)         ::  zprst(knhor)
real(kind=jprb)         ::  zprcu(knhor)
real(kind=jprb)         ::  zstsno(knhor)
real(kind=jprb)         ::  zcusno(knhor)
real(kind=jprb)         ::  zstcon(knlev)
real(kind=jprb)         ::  zstdcon(knlev)
real(kind=jprb)         ::  zstcov(knlev)
real(kind=jprb)         ::  zstdcov(knlev)
real(kind=jprb)         ::  zstccov(knlev)
real(kind=jprb)         ::  zstscov(knlev)
real(kind=jprb)         ::  zstcw(knlev)
real(kind=jprb)         ::  zstcpnt(knlev)
real(kind=jprb)         ::  zsttpnt(knlev)
real(kind=jprb)         ::  zstscal(knlev)
!
!    1.5 Other local variables 
!    ---------------------------------------------------------
real(kind=jprb)      ::   zwrk1, zwrk2, zwrk3, zwrk4, &
 &                        zwrk5, zwrk6, zwrk7, zwrk8
real(kind=jprb)      ::   zhook_handle 
integer(kind=jpim)   ::   jl, jk   
!
!    -----------------------------------------------------------------------      
!    1.6 Nomenclature for labels describing convective structure  
!
!       jlabcv       label to identify convective cloud layers
!       jlabc        label to identify convective cloud layers (1 or 0)
!       jlab         label to identify bottom vertical level of new 
!                    convective 'entity', It contains the number 
!                    of the convective entity. 
!    -----------------------------------------------------------------------
!    1.7 Detailed parameter definition of fluxes for updating ALADIN:
!
!       pdifcs       convective temperature tendency associated with
!                    transport processes
!                    (disregarding precipitation and condensation processes)
!       pdifcq       convective specific humidity tendency associated with
!                    transport processes
!                    (disregarding precipitation and condensation processes)
!       pdifcql      convective tendency of liquid water associated with
!                    transport processes
!                    (disregarding precipitation and condensation processes)
!       pdifcqn      convective tendency of ice associated with
!                    transport processes
!
!       pfccql       convective tendency for specific humidity 
!                    (normally negative)
!                    associated with the convective liquid water 
!                    condensation (disregarding precipitation)
!
!       pfccqn       convective tendency for specific humidity
!                    (normally negative)
!                    associated with the convective ice condensation
!                    (disregarding precipitation)
!
!       pfplcl      flux profile of convective rain  
!
!       pfplcn      flux profile of convective snow  
!
!       pfplsl      flux profile of stratiform rain  
!
!       pfplsn      flux profile of stratiform snow
! 
!       pfcsql      tendency of specific humidity associated with
!                   condensation of cloud water
!                   involving latent heat release but not
!                   precipitation.
!
!       pfcsqn      tendency of specific humidity associated with
!                   condensation of cloud ice
!                   involving latent heat release but not
!                   precipitation.
!
!     ==============================================================
!     1.8  Special include files (interface files):
!
#include "hlnocondcv.intfb.h"
#include "hlcondcv.intfb.h"
#include "hlqcampli.intfb.h"
#include "hlcloudcv.intfb.h"
#include "hlcondst.intfb.h"
#include "hlprevap.intfb.h"
!
if(lhook) call dr_hook('hlconds',0,zhook_handle)
!
!     ==============================================================
!     2. Provisional updates due to 
!        dynamics, vertical diffusion and radiation 
!     ==============================================================
!
      do jk=1,knlev
        do jl=kstart,kstop
!
          ztp(jl,jk)   =pt(jl,jk)      + pdtime*pdtdtin(jl,jk)
          zqp(jl,jk)   =pq(jl,jk)      + pdtime*pdqdtin(jl,jk)
          zcwp(jl,jk)  =pcw(jl,jk)     + pdtime*pdcwdin(jl,jk)
          zcicep(jl,jk)=pcice(jl,jk)   + pdtime*pdicedin(jl,jk)
!
!         Security measures that do not involve moisture 
!         budget assessments. 
! 
          zqp(jl,jk)    = max( zqp(jl,jk),    0._jprb )
          zcwp(jl,jk)   = max( zcwp(jl,jk),   0._jprb )
          zcicep(jl,jk) = max( zcicep(jl,jk), 0._jprb )
!
          pdtdt(jl,jk)  =( ztp(jl,jk)    - pt(jl,jk)    )/pdtime 
          pdqdt(jl,jk)  =( zqp(jl,jk)    - pq(jl,jk)    )/pdtime 
          pdcwdt(jl,jk) =( zcwp(jl,jk)   - pcw(jl,jk)   )/pdtime
          pdicedt(jl,jk)=( zcicep(jl,jk) - pcice(jl,jk) )/pdtime
! 
!         The tendencies right above are no more used in 
!         the IFS/ALADIN model.
! 
        enddo
      enddo
!          
      do jl=kstart,kstop
        zpsp(jl)=pps(jl) +pdtime*pdpsdin(jl) 
      enddo 
!
!     Check incoming tendencies     
!
! 
!     =========================================================
!     3. If no convection scheme is to be activated call 
!        `hlnocondcv' otherwise determine label arrays defining 
!        convective layers, and subsequently convective heating
!        and moistening (subroutine 'hlcondcv')
!     =========================================================
      if( hloption(2) == 5 ) then 
!     ---------------------------------------------------------
        call hlnocondcv(                                  &
!    integers and logicals  
     &                     kcall,     knhor,    knlev,    &
     &                     kstart,    kstop,              &
!    work arrays   
     &                     jlabcv,    jlabc,    jlab      )
      else 
!     ---------------------------------------------------------
        call hlcondcv(                                    &
!
!    scalars and logicals 
     &                     kcall,     knhor,    knlev,    &
     &                     kstart,    kstop,    kstep,    &
     &                     pdtime,    pconacc,  pdtheta,  &
!    prognostic variables 
     &                     pu,        pv,       pt,       &
     &                     pq,        pcw,      pcice,    &  
     &                     pqampli,                       &
!
!    diagnostic fields
     &                     ptotcov,   pahyb,    pbhyb,    & 
     &                     ppf,       pdpf,     pdqdtin,  &
!    work arrays  
     &                     jlabcv,    jlabc,    jlab,     & 
     &                     jindic,                        &
     &                     zpsp,      zldcp,    ztc,      &
     &                     ztcdif,    zqc,      zqcdif,   &
     &                     zqp,       ztp,      zcwp,     &
     &                     zcicep,    zwt,      zedep,    &
     &                     zqsat,     zqsatc,   zdqsdt,   &
     &                     zrhu,      zqmax,    zqliq,    &
     &                     zqac,      zbfrac,   zdift,    &
     &                     zdifq,     zscdif,   zdifs,    &      
     &                     zbu,       zbuca,    zdpcld,   &
     &                     zdptot,    zgpot,    zdptop,   &
     &                     zcptop,    zcpcld,   zten,     &
     &                     ztentop,   ztencld,  zqen,     &
     &                     zqentop,   zqencld,  zqcen,    &
     &                     zqcetop,   zqcecld,  zimfac,   &
     &                     ztet,      zcoefh,             &
!    fluxes/tendencies 
     &                     pdifcq,    pdifcql,  pdifcqn,  &
     &                     pdifcs,    pfccql,   pfccqn    )
!     ---------------------------------------------------------
      endif 
!
!     =========================================================
!     4.  First estimate of the relative variation of  
!         total specific humidity in the absence of moist 
!         convection penetrating the grid cell 
!         (subroutine 'qcampli')     
!     =========================================================
!
        call hlqcampli(                                   &
!
!    scalars and logicals 
     &                     knhor,     knlev,    kstart,   &
     &                     kstop,     1,        pdtime,   &
     &                     pdtheta,                       &
!    prognostic variables  
     &                     pq,        pcw,      pcice,    & 
     &                     pqampli,                       &
!    diagnostic fields 
     &                     pps,       ppf,                &
!    work arrays 
     &                     zqp,       zcwp,     zcicep,   &
     &                     zrhuc                          )
!
!     =========================================================
!     5.  Determine cloud cover. This is needed not only 
!         in radiation scheme but also in the precipitation 
!         release routine 'hlprevap'. 
!     =========================================================
!
        call hlcloudcv(                                   &
!
!    scalars and logicals 
     &                     knhor,     knlev,    kstart,   &
     &                     kstop,     kstep,    pdtime,   &
     &                     pconacc,                       &
!    prognostic variables 
     &                     pt,        pq,       pcw,      &
     &                     pcice,     pqampli,            & 
!    diagnostic fields 
     &                     ptotcov,   ppf,                &
!    work arrays  
     &                     jlabcv,                        &
     &                     zrhuc,     zgpot,    ztc,      &
     &                     zqp,       zcwp,     zcicep,   & 
     &                     zqsat,     zqsatc              )
!
! cbhs0601      if( kcall == 0 ) goto 1000 
!
    if( kcall /= 0 ) then 
!       
!     =========================================================
!     6. Determine stratiform condensation and moistening,
!        and compute final tendencies due to condensation 
!        processes by calling subroutine 'condst' 
!     =========================================================
      if( ldupd ) then  
!     --------------------------------------------------------- 
        call hlcondst(                                 & 
!
!    scalars and logicals 
     &                  1,         knhor,    knlev,    &
     &                  kstep,     kstart,   kstop,    &
     &                  pdtime,                        &
!    prognostic variables 
     &                  pt,        pq,       pcw,      &
     &                  pcice,     pqampli,            &
!    diagnostic fields 
     &                  ppf,       pdpf,               & 
!    work arrays 
     &                  jlabcv,    jlab,               &
     &                  zpsp,      zldcp,    zqsat,    &
     &                  zdqsdt,    zdqsdp,   zqp,      &
     &                  ztp,       zcwp,     zcicep,   &
!    fluxes/tendencies  
     &                  pfcsql,    pfcsqn              )
      endif 
!    ----------------------------------------------------------
      if(.not.ldupd) then
!     ---------------------------------------------------------
        do jk=1,knlev
          do jl=kstart,kstop
            zwq(jl,jk)  =pq(jl,jk)
            zwql(jl,jk) =pcw(jl,jk)
            zwqi(jl,jk) =pcice(jl,jk)
            zwt(jl,jk)  =pt(jl,jk) 
          enddo
        enddo
!
        call hlcondst(                                 & 
!
!    scalars and logicals 
     &                  1,         knhor,    knlev,    &
     &                  kstep,     kstart,   kstop,    &
     &                  pdtime,                        &
!    prognostic variables 
     &                  pt,        pq,       pcw,      &
     &                  pcice,     pqampli,            &
!    diagnostic fields 
     &                  ppf,       pdpf,               & 
!    work arrays 
     &                  jlabcv,    jlab,               &
     &                  zpsp,      zldcp,    zqsat,    &
     &                  zdqsdt,    zdqsdp,   zwq,      &
     &                  zwt,       zwql,     zwqi,     &
!    fluxes/tendencies  
     &                  pfcsql,    pfcsqn              )
!     -------------------------------------------------------
      endif
! 
!     =========================================================
!     7. Determine precipitation and associated evaporation
!        by calling subroutine 'hlprevap'.
!        The computations are based on forecast variables
!        updated due to condensation processes during the
!        current time step. 
!     =========================================================
!
        call hlprevap (                                 & 
!
!    scalars and logicals 
     &                 knhor,     knlev,    kstep,      &
     &                 kstart,    kstop,    pdtime,     &
!    diagnostic variables 
     &                 ptotcov,   pomf,     pdpf,       &
     &                 pfrland,   pahyb,    pbhyb,      &
!    work arrays  
     &                 jlabcv,    jlab,                 &
     &                 zbu,       zpreta,   zdraindt,   &
     &                 zdsnowdt,  zprcu,    zprst,      & 
     &                 zcusno,    zstsno,   zpcoef,     &
     &                 zmr,       zdcusn,   zdstsn,     &
     &                 zpsp,      zldcp,    zbuca,      &
     &                 zqp,       ztp,      zcwp,       &
     &                 zcicep,    zqsat,    zdqsdt,     &
!    fluxes/tendencies 
     &                 pfplcl,    pfplcn,               &
     &                 pfplsl,    pfplsn,   pfccql,     &
     &                 pfccqn,    pfcsql,   pfcsqn      )
!
!    ============================================================
!     8. For the case of HIRLAM compute final tendencies 
!        due to condensation, of relevant variables. 
!     ===========================================================
! 
      do jk=1,knlev
        do jl=kstart,kstop
!
          pdtdt(jl,jk)=(ztp(jl,jk) -pt(jl,jk))/pdtime        -  &
     &    pdtdtin(jl,jk) 
          pdqdt(jl,jk)=(zqp(jl,jk) -pq(jl,jk))/pdtime        -  &
     &    pdqdtin(jl,jk) 
          pdcwdt(jl,jk)=(zcwp(jl,jk) -pcw(jl,jk))/pdtime     -  &
     &    pdcwdin(jl,jk) 
          pdicedt(jl,jk)=(zcicep(jl,jk) -pcice(jl,jk))/pdtime - &
     &    pdicedin(jl,jk)            
!
        enddo 
      enddo 
! 
!     ===========================================================
!     9. Second call to subroutine 'qcampli' to define
!        the time variation of total specific humidity  
!        within the grid box in the absence of penetrating
!        convection.
!     =======================================================

!
         call hlqcampli(                                  &
!
!    scalars and logicals 
     &                     knhor,     knlev,    kstart,   &
     &                     kstop,     2,        pdtime,   &
     &                     pdtheta,                       &
!    prognostic variables  
     &                     pq,        pcw,      pcice,    & 
     &                     pqampli,                       &
!    diagnostic fields 
     &                     pps,       ppf,                &
!    work arrays 
     &                     zqp,       zcwp,     zcicep,   &
     &                     zrhuc                          )
!
!     =======================================================
!     9. Diagnostic calculations  
!     =======================================================
!                                                                             
!     9.1  Initialize arrays and local constants.
!     -------------------------------------------------------
!     'zrk1'  : work array
!     'zrk2'  : work array
!     'zcov2d' : horizontal total cloud cover field 
!               (dimensionless)
!     'zcwpath': verticallly integrated cloud water
!               (kg water/m2)
!     -------------------------------------------------------
!
        do jl = kstart,kstop                                               
          zrk1(jl) = 0._JPRB                                                          
          zrk2(jl) = 0._JPRB                                                          
          zcov2d(jl)= 1._JPRB 
          zcwpath(jl)=0._JPRB     
        enddo
!                                                                             
!     9.2 compute total horizontal cloud cover in two steps
!         compute  vertically integrated cloud water.
!     -------------------------------------------------------
        do jk=1,knlev
          do jl=kstart,kstop
!       -------------------------------------------------------
            if(jk > 1) then
              zcov2d(jl) = zcov2d(jl)*                 &
     &       (1._JPRB - max(ptotcov(jl,jk-1),          &
     &       ptotcov(jl,jk))) /                        & 
     &       (1._JPRB - min(ptotcov(jl,jk-1),0.99_JPRB ))
            endif
!
            zcwpath(jl)=zcwpath(jl) +pcw(jl,jk)*pdpf(jl,jk)/gravit 
!
!         -----
          enddo 
!       -----
        enddo 
!       -------------------------------------------------------
!        final horizontal field 'cov2d' for total cloud cover
!
        do jl=kstart,kstop
          zcov2d(jl) = 1._JPRB - zcov2d(jl)
        enddo
!
!       -------------------------------------------------------
!       9.3 Compute remaining diagnostic variables. 
!       -------------------------------------------------------
      if (ldstat) then                                                        
!     ================
        zwrk1=0._JPRB                                                           
!
      do jk = 1,knlev                                                     
!
        zwrk2=0._JPRB
        zwrk3=0._JPRB                                                            
        zwrk4=0._JPRB                                                           
        zwrk5=0._JPRB                                                           
        zwrk6=0._JPRB                                                           
        zwrk7=0._JPRB                                                           
        zwrk8=0._JPRB
!                                                                             
      do jl = kstart,kstop                                               
!     ---------------------                                                                        
!
        zwrk2 = zwrk2 + pdtdt(jl,jk)                                            
        zwrk3 = zwrk3 + pdtdt(jl,jk)*pdtdt(jl,jk)                                
        zwrk4 = zwrk4 + pqampli(jl,jk)                                       
        zwrk5 = zwrk5 + ptotcov(jl,jk)                                       
        zwrk6 = zwrk6  +  zcwp(jl,jk)*pdpf(jl,jk)/gravit
!    cbhs0110  zwrk7 = zwrk7 + nint( pqampli(jl,jk)  + 0.499_JPRB) 
        zwrk8 = zwrk8 + nint( ptotcov(jl,jk) + 0.499_JPRB)
        zrk2(jl) = max(zrk2(jl), pqampli(jl,jk))                                
!
        if( (pqampli(jl,jk) > 0._JPRB) .and. &
     &      (zrk1(jl) == 0._JPRB) ) then                      
          zrk1(jl) = 1._JPRB 
          zwrk1=zwrk1 +1._JPRB                                                 
        endif                                                                  
!
      enddo
!     ---------------------
      zstcon (jk) = zstcon (jk) + zwrk2                                         
      zstdcon(jk) = zstdcon(jk) + zwrk3                                         
      zstcov (jk) = zstcov (jk) + 0._JPRB  
      zstdcov(jk) = zstdcov(jk) + 0._JPRB  
      zstccov(jk) = zstccov(jk) + zwrk4                                       
      zstscov(jk) = zstscov(jk) + zwrk5                                       
      zstcw  (jk) = zstcw  (jk) + zwrk6                                         
      zstcpnt(jk) = zstcpnt(jk) + zwrk7                                        
      zsttpnt(jk) = zsttpnt(jk) + zwrk8                                        
      zstscal(5)  = zstscal(5)  + zwrk8                                        
!
!     -----
      enddo
!     -----
!
      do jl = kstart, kstop                                              
        zstscal(1) = zstscal(1) + zrk2(jl)                                        
        zstscal(2) = zstscal(2) + zcov2d(jl)                                       
        zstscal(3) = zstscal(3) + zcwpath(jl)                                      
        zstscal(6) = zstscal(6) + zprcu(jl)                                      
        zstscal(7) = zstscal(7) + zprst(jl)                                      
      enddo
        zstscal(4) = zstscal(4) + zwrk1
        zstscal(8) = zstscal(8) 
        zstscal(9) = zstscal(9) 
        zstscal(10)= zstscal(10)
        zstscal(11)= zstscal(11)
        zstscal(12)= zstscal(12)
!                                                                             
      endif                                                                   
!     =======
!
!   ----------------------------------------------------------
    endif 
!   =============
! cbhs0601 1000 continue 
!    =============
!
if (lhook) call dr_hook('hlconds',1,zhook_handle)
end subroutine hlconds
