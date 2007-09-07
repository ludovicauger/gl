!options xopt(noeval)
subroutine hlstraco(                             &
!     scalars and logicals 
     &              kcall,    knhor,   knlev,    &
     &              kstart,   kstop,   kstep,    &
     &              pdtime,   ldstat,            &
!     prognostic arrays
     &              pu,       pv,      pt,       & 
     &              pq,       pcw,     pcice,    &
     &              pqampli,  ptke,              &
!     diagnostic arrays   
     &              ptotcov,  pomf,    pfrland,  &
     &              pdqdtin,  pdcwdin, pdicedin, & 
     &              pdtdtin,  pf,      phalf,    &
     &              ptendt,   ptendq,   ptendql, &
     &              ptendqi,                     &
!     fluxes 
     &              pdiftq,   pdiftql, pdiftqn,  & 
     &              pdifts,   pdifcq,  pdifcql,  & 
     &              pdifcqn,  pdifcs,  pfccql,   &    
     &              pfccqn,   pfcsql,  pfcsqn,   &
     &              pfplcl,   pfplcn,  pfplsl,   &
     &              pfplsn,                      &
!     closing 
     &              cdlock                       )
!     ======================================================
!     PURPOSE:

!     Subroutine to compute fluxes or tendencies 
!     due to condensation and evaporation/sublimation 
!     processes in the atmosphere. 
!     STRACO (Soft TRAnsition COndenstion)
!     implies that soft transitions between convective
!     and stratiform type of conditions are treated 
!     by the scheme.

!     METHOD: 
!     ------------------------------------------------------
!     The implementation of STRACO in ARPEGE/ALADIN  
!     environment imposes changes compared to the 
!     original implementation in HIRLAM. This is due to 

!     i)   application of fluxes instead of tendencies
!     ii)  use of enthalpy instead of temperature
!     iii) the order of physical parameterization calls
!          is different between HIRLAM and ARPEGE. 
!          As a consequence the heating effects 
!          (enthalpy fluxes) are involved in the  
!          convection scheme of ARPEGE. To be consistent,
!          the output enthalpy flux PDIFCS from ACONDS
!          (the STRACO scheme) will include enthalpy 
!          flux.

!     Remark:

!     A new pseudo-prognostic array `qampli( , )' is 
!     stored at the field location `pqva' ("QVA"-pointer)

!     ------------------------------------------------------
!     AUTHOR: Bent H. Sass, DMI.

!     MODIFICATIONS: 
!     Original version 2004-09-02.
!     13-May-2007  S.Niemela     Renaming from HLACONDS to HLSTRACO in order not
!                                to mix this interface to HIRLAM one.

!     ======================================================
!     1. DECLARATIONS.

!     1.1 MODULES USED:

use parkind1  ,only : jpim, jprb
use yomhook   ,only : lhook, dr_hook
use yomct0    ,only : ltwotl
use yemgeo    ,only : edelx,  edely
use yhlconst  ,only : pi, rearth, cpair, ccpq
use yhloption ,only : lhltend

!     1.2 OTHER DECLARATIONS:

      implicit none                                                           

! Scalars 

integer(kind=jpim),intent(in)    ::  kcall    ! mode of call 
integer(kind=jpim),intent(in)    ::  knhor    ! hor. loop dimension
integer(kind=jpim),intent(in)    ::  knlev    ! number of vert. lev.
integer(kind=jpim),intent(in)    ::  kstart   ! start index of loops
integer(kind=jpim),intent(in)    ::  kstop    ! end index of loops 
integer(kind=jpim),intent(in)    ::  kstep    ! step no. in forecast
real(kind=jprb),   intent(in)    ::  pdtime   ! time step (s)
logical,           intent(in)    ::  ldstat   ! statistics switch

! Prognostic variables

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
real(kind=jprb),   intent(inout) ::  ptke(knhor,knlev)
!                                    TKE

! Diagnostic variables 

real(kind=jprb),   intent(inout) ::  ptotcov(knhor,knlev)
!                                    fractional cloud cover
real(kind=jprb),   intent(in)    ::  pomf(knhor,knlev)
!                                    vertical velocity (Pa/s)
real(kind=jprb),   intent(in)    ::  pfrland(knhor)
!                                    fraction of land
real(kind=jprb),   intent(inout) ::  pdqdtin(knhor,knlev)
!                                    specific humidity tendency (1/s) 
real(kind=jprb),   intent(inout) ::  pdcwdin(knhor,knlev)
!                                    specific cloud water tendency (1/s)  
real(kind=jprb),   intent(inout) ::  pdicedin(knhor,knlev)
!                                    specific cloud ice tendency (1/s) 
real(kind=jprb),   intent(inout) ::  pdtdtin(knhor,knlev)
!                                    temperature tendency (K/s) 
real(kind=jprb),   intent(in)    ::  pf(knhor,knlev)
!                                    full level pressure (Pa) 
real(kind=jprb),   intent(in)    ::  phalf(knhor,0:knlev)
!                                    half level pressure (Pa)
real(kind=jprb),   intent(inout) ::  ptendt(knhor,knlev)
!                                    accumulated temperature ph-tendency
real(kind=jprb),   intent(inout) ::  ptendq(knhor,knlev)
!                                    accumulated spec. hum. ph-tendency 
real(kind=jprb),   intent(inout) ::  ptendql(knhor,knlev)
!                                    accumulated spec. cloud water ph-tendency
real(kind=jprb),   intent(inout) ::  ptendqi(knhor,knlev)
!                                    accumulated spec. cloud ice ph-tendency  

! Fluxes 

real(kind=jprb),   intent(inout) ::  pdiftq(knhor,0:knlev)
!                                    turbulence flux of spec. hum.
real(kind=jprb),   intent(inout) ::  pdiftql(knhor,0:knlev)
!                                    turbulence liquid water flux 
real(kind=jprb),   intent(inout) ::  pdiftqn(knhor,0:knlev)
!                                    turbulence snow/ice flux     
real(kind=jprb),   intent(inout) ::  pdifts(knhor,0:knlev)
!                                    turbulence flux of enthalpy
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

character(len=8)  ,intent(in)    ::  cdlock
! 
!========================================================================
!     Other declarations  

logical              ::   llpupd

real(kind=jprb)      ::   zahyb(knhor,knlev+1),zbhyb(knhor,knlev+1)
real(kind=jprb)      ::   zdtdt(knhor,knlev),zdcwdt(knhor,knlev)
real(kind=jprb)      ::   zdicedt(knhor,knlev)
real(kind=jprb)      ::   zdqdt(knhor,knlev)
real(kind=jprb)      ::   zps(knhor), zdpsdin(knhor)
real(kind=jprb)      ::   zdpf(knhor,knlev),zpf(knhor,knlev)
real(kind=jprb)      ::   zconacc
real(kind=jprb)      ::   zdtheta
real(kind=jprb)      ::   zhook_handle

!  Old HIRLAM diagnostic parameters to be computed   

real(kind=jprb)  ::   zcov2d  (knhor)
real(kind=jprb)  ::   zcwpath (knhor)
real(kind=jprb)  ::   zdraindt(knhor)
real(kind=jprb)  ::   zdsnowdt(knhor)
real(kind=jprb)  ::   zpreta   (knhor,knlev)
real(kind=jprb)  ::   zprcpst  (knhor) 
real(kind=jprb)  ::   zprcpcu  (knhor)
real(kind=jprb)  ::   zstsnow (knhor)
real(kind=jprb)  ::   zcusnow (knhor)
real(kind=jprb)  ::   zstcon  (knlev)
real(kind=jprb)  ::   zstdcon (knlev)
real(kind=jprb)  ::   zstcov  (knlev)
real(kind=jprb)  ::   zstdcov (knlev)
real(kind=jprb)  ::   zstccov (knlev)
real(kind=jprb)  ::   zstscov (knlev) 
real(kind=jprb)  ::   zstcw   (knlev)
real(kind=jprb)  ::   zstcpnt (knlev)
real(kind=jprb)  ::   zsttpnt (knlev)
real(kind=jprb)  ::   zstscal (knlev)

integer(kind=jpim)   ::   jl,  jk

#include "hlcondfc.intfb.h"
#include "hlconds.intfb.h"
#include "hltend2flx.intfb.h"

if (lhook) call dr_hook('hlstraco',0,zhook_handle)
!  ======================================================================
!     1) Make precautions for input fields to be within realistic bounds

      do jk=1,knlev
        do jl=kstart,kstop  
          if( kstep <= 1 ) pqampli(jl,jk)=0.05_JPRB 
          pqampli(jl,jk)=max(min( pqampli(jl,jk),0.5_JPRB ), 0.005_JPRB )
          ptotcov(jl,jk)=max(min( ptotcov(jl,jk),1.0_JPRB ), 0.0_JPRB )
          pcw(jl,jk)=max( pcw(jl,jk), 0.0_JPRB )
          pcice(jl,jk)=max( pcice(jl,jk), 0.0_JPRB )
        enddo 
      enddo 

!     ===================================================================   
!     2.  Transformation of input parameters to further treatment
!         by subroutines CONDS.

!     2.1  Basic parameters. 

!     logical switch "llpupd" defining if stratiform condensation 
!     is to be done on old (current variables' state (llpupd is false) 
!     or on preliminary updated state (llpupd is true)  

      llpupd=.true. 

!     Accumulation factor `zconacc' for time integr. of
!     precipitation

      if( ltwotl ) then
        zconacc=1.0_JPRB    
      else 
        zconacc=0.5_JPRB 
      endif 

!     Equivalent model resolution in deg. `zdtheta' 
!     used for parameterizing scale dependent processes
!     in the STRACO scheme.

      zdtheta=min( edelx,edely )*180._JPRB/(pi*rearth)

!     surface pressure and tendency
!     ( zero tendency is an approximation )

      do jl=kstart,kstop
        zps(jl)=phalf(jl,knlev) 
        zdpsdin(jl)=0._JPRB
      enddo      

!     Pseudo hybrid values `ahyb',`bhyb':
!     ( note that ahyb,bhyb are defined from 1:nlev,
!     but phalf is defined from 0:nlev.

      do jk=1,knlev+1
        do jl=kstart,kstop
          zahyb(jl,jk)=0._JPRB
          zbhyb(jl,jk)=phalf(jl,jk-1)/phalf(jl,knlev)
        enddo 
      enddo 

!     Initialize local arrays. 

      do jk=1,knlev
        do jl=kstart,kstop
          zdtdt(jl,jk)  =0.0_jprb
          zdqdt(jl,jk)  =0.0_jprb
          zdcwdt(jl,jk) =0.0_jprb
          zdicedt(jl,jk)=0.0_jprb
          zpf(jl,jk)=pf(jl,jk)
          zdpf(jl,jk)=phalf(jl,jk) -phalf(jl,jk-1) 

          zpreta(jl,jk)=0.0_jprb
        enddo
      enddo

      do jl=kstart,kstop
         zcov2d (jl)=0.0_jprb
         zcwpath (jl)=0.0_jprb
         zdraindt(jl)=0.0_jprb
         zdsnowdt(jl)=0.0_jprb
         zprcpst(jl)=0.0_jprb
         zprcpcu(jl)=0.0_jprb
         zstsnow(jl)=0.0_jprb
         zcusnow(jl)=0.0_jprb
      enddo

      do jk=1,knlev
         zstcon(jk)=0.0_jprb
         zstdcon(jk)=0.0_jprb
         zstcov(jk)=0.0_jprb
         zstdcov(jk)=0.0_jprb
         zstccov(jk)=0.0_jprb
         zstscov(jk)=0.0_jprb
         zstcw(jk)=0.0_jprb
         zstcpnt(jk)=0.0_jprb
         zsttpnt(jk)=0.0_jprb
         zstscal(jk)=0.0_jprb
      enddo


!     -------------------------------------------------------
!     2.2    Compute forcing from dynamics and turbulence
!     (fluxes of humidity variables and enthalpy are used
!     to produce temperature tendency and humidity tendency
!     forcings). 
!     -------------------------------------------------------
      call hlcondfc (                                      &
!     integers    
     &             knhor,        knlev,         kstart,    &
     &             kstop,        kstep,                    &
!     Prognostic variables   
     &             pt,           pq,                       &
!     Tendencies/fluxes   
     &             pdtdtin,      pdqdtin,       pdcwdin,   &
     &             pdicedin,                               &
     &             pdiftql,      pdiftqn,       pdiftq,    &
     &             pdifts,                                 &
!     other parameters  
     &             zdpf                                    )

!    ==============================================================
!     3.   Call the main routine 'hlconds' of the STRACO
!          cloud-and condensation scheme. 

!          NB: The output variables pdifcq, pdifcql,pdifcqn, 
!          'pfccql','pfccqn','pfcsql' and 'pfcsqn'
!          are all tendencies first  
!          (kg water/(kg*s))  while 'pdifcs'
!          is temperature output tendency (layer values due
!          to convection processes). 

!          For ALADIN the relevant conversions to fluxes are done 
!          by calling 'tend2flx' separately for each output flux.
!          For the precipitation fluxes
!          ( pfplcl, pfplcn, pfplsl, pfplsn) no conversion is 
!          needed since fluxes are already available. 
!     -------------------------------------------------------------
      call hlconds (                                       & 
!     integers and logicals
     &             kcall,        knhor,         knlev,     &
     &             kstart,       kstop,         kstep,     &                      
     &             pdtime,       zconacc,       zdtheta,   &
     &             ldstat,       llpupd,                   &
!     prognostic variables 
     &             pu,           pv,            pt,        &
     &             pq,           pcw,           pcice,     &
     &             pqampli,      ptke,                     &
!     diagnostic variables 
     &             pomf,         ptotcov,       pfrland,   &  
     &             pdtdtin,      zdtdt,         pdqdtin,   &
     &             zdqdt,        pdcwdin,       zdcwdt,    &
     &             pdicedin,     zdicedt,                  &
     &             zpf,          zdpf,          zps,       &
     &             zdpsdin,      zahyb,         zbhyb,     &
!
     &             zcov2d,       zcwpath,       zdraindt,  &
     &             zdsnowdt,     zpreta,        zprcpst,   &
     &             zprcpcu,      zstsnow,       zcusnow,   &
     &             zstcon,                                 &
     &             zstdcon,      zstcov,        zstdcov,   &
     &             zstccov,      zstscov,       zstcw,     &
     &             zstcpnt,      zsttpnt,       zstscal,   & 
!     fluxes/tendencies 
     &             pdifcq,       pdifcqn,       pdifcql,   &
     &             pdifcs,       pfccql,        pfccqn,    &
     &             pfplcl,       pfplcn,        pfplsl,    &
     &             pfplsn,       pfcsql,        pfcsqn     )

!     ===========================================================
!     4. Save effect of tendencies due to condensation/convection 
!        processes by adding them to the accumulated physics 
!        tendencies.
!     ===========================================================
!     
      if( lhltend ) then     
        do jk=1,knlev
          do jl=kstart,kstop
            ptendt(jl,jk)  = ptendt(jl,jk)  + zdtdt(jl,jk)
            ptendq(jl,jk)  = ptendq(jl,jk)  + zdqdt(jl,jk)
            ptendql(jl,jk) = ptendql(jl,jk) + zdcwdt(jl,jk)
            ptendqi(jl,jk) = ptendqi(jl,jk) + zdicedt(jl,jk)
          enddo
        enddo 
      endif 
!
!     =========================================================
!     5. Convert 'pdifcs' (temporary temperature tendency) and 
!        'pdifcq' (temporary humidity tendency) to enthalpy 
!        tendency ("enthalpy") = T*cpair*ccpq* dq/dt + cp*dT/dt
!     =========================================================
!
      do jk=1,knlev
        do jl=kstart,kstop
          pdifcs(jl,jk)=                              &
     &    pdifcs(jl,jk)*cpair*(1. +ccpq*pq(jl,jk)) +  &
     &    pt(jl,jk)*cpair*ccpq*pdifcq(jl,jk)
        enddo 
      enddo 
!
!     =========================================================
!     6. Compute the conversion from tendencies to fluxes for
!        the different output parameters , by calls to the
!        conversion routine 'hltend2flx':
!     ---------------------------------------------------------
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pdifcs     )
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pdifcq     )
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pdifcql    )
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pdifcqn    )
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pfccql     )
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pfccqn     )
!   
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pfcsql     )
!
      call hltend2flx ( knhor,    knlev,   kstart,    &
     &                  kstop,    zdpf,    pfcsqn     )
!
!    =========================================================
if(lhook)  call dr_hook('hlstraco',1,zhook_handle)
end subroutine hlstraco
