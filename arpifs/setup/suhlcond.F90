!options xopt(noeval)
subroutine suhlcond(kulout)

!**** *suhlcond*   - Initialize yhlcond
!                
!
!     Purpose.
!     --------
!     Initialize "yhlcond" which contains a group of 
!     constants for the HIRLAM condensation processes. 
!
!**   Interface.
!     ----------
!     *call* *suhlcond(kulout)
!
!     Explicit arguments :
!     --------------------
!     KULOUT : Logical unit for the output
!
!        Implicit arguments :
!        --------------------
!        yhlcond
!
!     Method.
!     -------
!     See documentation
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!     HIRLAM Documentation 
!
!     Author.
!     -------
!     B.H. Sass, (Danish Meteorological Institute).

!     Modifications.
!     --------------
!     Original : 01/09 2005
!     ----------------------------------------------------------------

use parkind1  ,only : jpim,    jprb
use yomhook   ,only : lhook,   dr_hook
use yhloption ,only : hlprt
use yhlconst  ,only : latvap,    rair,     cpair,    epsilo,   & 
     &                gravit,    tmelt,    latice 
use yhlcond 

implicit none

integer(kind=jpim),intent(in)    :: kulout 
real(kind=jprb)                  :: zhook_handle
!
!     Declaration of local variables.
!
 integer(kind=jpim) :: i10,it,i  
 real(kind=jprb)    :: hedldr,tci,topeq0,todpmx,tscale,demax,apri,test, &
 &                     tphalf,podpmx,fxt,xti,x,x232,bfmax,xpt1mp
!
!
!  Namelist not implemented for the time being   
!   (include "posnam.intfb.h")
!
!     ------------------------------------------------------------------
!
!*       1.    Set default values.
!              -------------------
!
!        1.1 Set implicit default values

if (lhook) call dr_hook ('suhlcond',0,zhook_handle)

!
!
!     ----------------------------------------------------------
!     Initialize variables used in common block 'COMCONDS'
!     used in connection with the STRACO cloud scheme.
!     ----------------------------------------------------------
      hdl    = 0.334e6_JPRB                                                          
      heldr  = epsilo*latvap/rair                                             
      hedldr = epsilo*hdl/rair                                                
!                                                                             
      hp0    = 1.e5_JPRB
      ht273  = 273._JPRB                                                           
      he273  = 611._JPRB                                                           
      tvirtc = 0.61_JPRB                                                           
!                                                                             
      tci    = 232._JPRB                                                           
      topeq0 = 273._JPRB                                                           
      todpmx = 299._JPRB                                                           
      tscale = (todpmx - tci)*sqrt(2._JPRB)                                        
!                                                                             
!               the table look up is done by finding the integer              
!               it = 1 + int((t- h273)/dttabl)                                
!                                                                             
      dttabl = 0.1_JPRB                                                            
!                                                                             
!
!     calculate saturation vapor pressure to be used as table         
!                                                                             
!     calculate difference of saturation pressure between             
!     water and ice, dewi, for t< t0                        
!     calculate a probability function, prbice, for existence of      
!     ice crystals                                          
!     calculate a temperature function, hmroft,                       
!     to multiply hmrcu and hmrst                           
!                                                                             
      demax = 0._JPRB
      apri = 1._JPRB/(1._JPRB -exp(-((topeq0-tci)/tscale)**2))                           
      test = 2._JPRB *apri/(2.*apri-1._JPRB )                                             
      if(test <= 0._JPRB ) &  
     &  write(KULOUT,*)  'warning: test is < 0 !!!!'                  
      tphalf = log(2._JPRB *apri/(2._JPRB *apri-1._JPRB ))                                     
      tphalf = tci + tscale*sqrt(tphalf)                                      
      if(tphalf < 0.) &
     &  write(KULOUT,*) 'before do 25,  tphalf=',tphalf             
      podpmx = apri*(exp(-0.5_JPRB)-1._JPRB ) +1._JPRB
!                                                                             
      do 25 i = 1,1750                                                        
      fxt = ht273 - (i-1._JPRB) * dttabl                                           
!                                                                             
      xti = 1._JPRB /ht273 - 1._JPRB /fxt                                                 
      hdewi(i)  = he273/fxt * exp(heldr*xti) * &
     &            (1._JPRB - exp(hedldr*xti))
      demax = max(demax,hdewi(i))                                             
!                                                                             
      prbice(i) = apri * (exp(-(((fxt - tci)/tscale)**2)) - &
     &            1._JPRB ) + 1._JPRB 
      prbice(i) = max( prbice(i) , 0._JPRB)                                        
      if(fxt < tci)  prbice(i) = 1._JPRB
      prbice(i) = min(prbice(i) , 1._JPRB)
      if(fxt > 250._JPRB) &
     & hmroft(i) = 1.33_JPRB *exp(-((fxt-ht273)*0.066_JPRB )**2)         
!                                                                             
      if(fxt <= 0._JPRB) then                                                  
      x = abs (fxt - 232._JPRB) / 18._JPRB
!                                                                             
      x = x * (1._JPRB + x * (1._JPRB + 1.333_JPRB * x))                                     
      x232 = 1._JPRB                                                               
      if (fxt < 232._JPRB) x232 = -1._JPRB
!                                                                             
      x = x / (1._JPRB + x) * x232                                                 
!                                                                             
      hmroft(i) = 0.5_JPRB*0.15_JPRB*(1.07_JPRB +x)                                           
      endif                                                                   
!    
      hmroft(i) = min( hmroft(i) , 1._JPRB)
      hmroft(i) = (1._JPRB -prbice(i))**2 + prbice(i) * hmroft(i)                   
      hmroft(i)   = max( hmroft(i) , 3.e-2_JPRB )
   25 continue                                                                
      prbice(1) = 0._JPRB
      hmroft(1) = 1._JPRB
!                                                                             
!     Normalize with max difference, demax                            
!     calculate the product of dewi and prbice, called bfeff          
!                                                                             
      bfmax = 0._JPRB                                                               
!                                                                             
      do 30 i = 1,1750                                                        
!                                                                             
      hdewi(i)  = hdewi(i)/demax                                              
      bfeff( i) = prbice(i) * (1._JPRB -prbice(i)) * hdewi(i)                       
      bfmax = max(bfmax,bfeff(i))                                             
   30 continue                                                                
!                                                                             
      do 32 i = 1,1750                                                        
      bfeff( i) = bfeff( i) / bfmax                                           
   32 continue                                                                
!                                                                             
!     ----------------------------------------------------------------
!     Do print-out 
!
!       write(KULOUT,600)
!       write(KULOUT,605) topeq0,tphalf,podpmx,todpmx
!       write(KULOUT,615)
!
        do 60 i10 = 1,47,3
          it = 1 - i10
          i = 1 + (i10-1) * 10
          xpt1mp = prbice(i)*(1._JPRB -prbice(i))
!         write(KULOUT,617) it, hdewi(i),prbice(i),bfeff(i), &
!    &    hmroft(i),xpt1mp
   60   continue
!                                                                             
! 600 format(//,' FROM SUHIR2 (condensation initialization) ',/)                                           
!        1         2         3         4         5         6         7        
!  23456789012345678901234567890123456789012345678901234567890123456789012      
!                                                                             
!   605 format('   PROBABILITY TABLES BETWEEN 273 AND 99 K FOR:',//,            
!    1 '     DIFFERENCE of saturation pressure over WATER and ICE;',/,        
!    2  '     TEMPERATURE FUNCTION to multiply hmrst and hmrcu;',//,          
!    3'     ICE CRYSTAL PROBABILITY P = 0 for T = ',f5.1,'  and P = 0.50      
!    4  for T = ',f5.1,/,20x,'     and P and T of dP/dT-max are P ='          
!    5 ,f5.2,'  and T = ',f5.1,/)                                             
!                                                                             
!  615 format(9x,'t',5x,'de',6x,'prob-ice',5x,'bf-f',4x,'hmroft',              
!    1  5x,'p*(1-p)')                                                         
  617 format(i10,f9.4,4x,f7.4,4x,f7.4,2x,f7.4,4x,f7.4)                        
!                                                                             
!                                                                             
!     parameter values in si units                                
!     ---------------------------------------------------         
!                                                                             
      conae  = 0.15_JPRB                                                            
      aecon  = exp(conae)                                                      
!                                                                             
      cfreez = 0.12_JPRB                                                           
      coales = 100._JPRB                                                           
      hccu   = 2.5e-4_JPRB
      hcst   = 1.0e-4_JPRB
      hcunrm = 3.e4_JPRB                                                           
      hmrcu  = 2.0e-3_JPRB
      hmrst  = 5.0e-4_JPRB
      htaucu = 3600._JPRB
      tanvil = 253._JPRB
!
      cbfeff = 4._JPRB                                                             
      hvterm = 5._JPRB                                                             
      hvsnow = 1._JPRB                                                             
      hkmelt = 5.e-5_JPRB                                                          
!                                                                             
      stpevp = 5.e-5_JPRB                                                          
      u00max = 0.975_JPRB                                                          
      hu00   = 0.85_JPRB                                                             
      pmoist = 3.0_JPRB
!
      hkevap = 5.0E-05_JPRB
      tcir   = 235._JPRB
!
!  asnow  - a parameter together with bsnow and snoref to govern the
!           rate of ice precip before the Bergeron-Findeisen mechanism
!           becomes effective, even if the precip from above is pure
!           ice;
!           the factor cbfsno = asnow*(snowrate/snoref)**bsnow
!           and cbfsno = cbfsno/(1+cbfsno)
!           which multiplies the modified ice probability
!  bsnow  - see asnow
!  snoref - see asnow
!
      asnow = 9._JPRB
      bsnow = 4._JPRB
      snoref = 0.05_JPRB
!
!  hkmelt - coefficient for melting of ice in precipitation
!  tanvil - temperature below which convective anvil is allowed and
!           treated as stratiform
!  hcst   - conversion rate of cloud to precipitation drops in stratifor
!           clouds
!  pmoist - exponent for computations of hmoist (eq. 3 in OSZ94)
!
      hkmelt = 2.5e-4_JPRB
      tanvil = 253._JPRB
      pmoist = 3.0_JPRB
!
!  hkap   - rair/cpair
!  hdldcp - latice/cpair
!  hecdr  - epsilo / hkap
!  hldcp  - latvap/cpair
!
      hkap   = rair/cpair
      hdldcp = latice/cpair
      hecdr  = epsilo / hkap
      hldcp  = latvap/cpair
!
!  coalcu - coalescence factor for convection clouds (c0.mr/2g)
!  coalst - coalescence factor for convection clouds (c0.mr/2g)
!  sqvsno - square root of the snow terminal velocity
!  elotci - epsilo*latice/rair/tcir
!
      coalcu = 0.5_JPRB * hccu* hmrcu / gravit
      coalst = 0.5_JPRB * hcst* hmrst / gravit
      sqvsno = sqrt(hvsnow)
      elotci = epsilo*latice/rair/tcir
!                                                                             
!  ----------------------------------------------------------------
!  Print some of the parameters                                       
!
   if( hlprt > 1 ) then 
!  ----------------------------------------------------------------
     write(unit=kulout,fmt='('' MODULE YHLCOND INITIALIZED '')')
!
!     write(KULOUT,3) tanvil,hu00,htaucu,hcunrm,hccu,hmrcu,cfreez,                 
!    1           coales,hkmelt,pmoist                                         
!    3 format(1h ,//,'  with ice phase,'              
!    1        ,/,'  convection scheme        
!    2 for T(cutop) <=',f5.0,' K',//,' other parameters are',/,              
!    3'   u0   taucu    cunrm     cuc0      cumr    cfreez  coales   hkm      
!    4elt    pmoist',                                                         
!    5  /,f6.2,f7.0,f10.0,e10.2,e10.2,f7.2,f8.0,e11.2,f7.1,//)                
!                                                                             
!     write(KULOUT,4) hu00,stpevp,cbfeff,hcst,hmrst,                               
!    1           cfreez,coales,hkmelt,pmoist                                  
!    4 format(1h ,//,'ice phase'              
!    1          ,/,'  stratiform cloud of sub-grid scale, i.e., even for      
!    2 u .lt. 1.',//,' other parameters are',/,'   u0     kevp    cbfeff      
!    3   stc0      stmr    cfreez  coales   hkmelt    pmoist'                 
!    4    , /,f6.2,e10.2,f6.1,2x,e9.2,e10.2,f7.2,f8.0,e11.2,f7.1,//)          
!
   endif 
!  ---------------------------------------------------------------------
if (lhook) call dr_hook('suhlcond',1,zhook_handle)
end subroutine suhlcond 
