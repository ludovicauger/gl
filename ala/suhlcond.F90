! Library:phys $Id$
!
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

use glkind, only: jpim,jprb
use konstants  ,only : levap,    rair,     cpair,    epsilo,   &
      &                gravit,   melt_heat
use yhlcond, only : aecon,asnow,bfeff,bsnow, &
                    cbfeff,cfreez,coalcu,coales,coalst,conae, &
                    dttabl,elotci,hccu,hcst,hcunrm,hdewi,hdl,hdldcp, &
                    he273,hecdr,heldr,hkap,hkevap,hkmelt,hldcp, &
                    hmrcu,hmrst,hmroft,hp0,ht273,htaucu,hu00, &
                    hvsnow,hvterm,pmoist,prbice, &
                    snoref,sqvsno,stpevp,tanvil,tcir,tvirtc,u00max

implicit none

 integer(kind=jpim),intent(in)    :: kulout 

!     Declaration of local variables.

 integer(kind=jpim) :: i10,it,i  
 real(kind=jprb)    :: hedldr,tci,topeq0,todpmx,tscale,demax,apri,test, &
 &                     tphalf,podpmx,fxt,xti,x,x232,bfmax,xpt1mp

!  Namelist not implemented for the time being   
!   (include "posnam.intfb.h")

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------
!
!        1.1 Set implicit default values

!     if (lhook) call dr_hook('suhlcond',0,zhook_handle)

!     ----------------------------------------------------------
!     Initialize variables used in common block 'COMCONDS'
!     used in connection with the STRACO cloud scheme.
!     ----------------------------------------------------------
      hdl    = 0.334e6_jprb
      heldr  = epsilo*levap/rair
      hedldr = epsilo*hdl/rair

      hp0    = 1.e5_jprb
      ht273  = 273._jprb
      he273  = 611._jprb
      tvirtc = 0.61_jprb

      tci    = 232._jprb
      topeq0 = 273._jprb
      todpmx = 299._jprb
      tscale = (todpmx - tci)*sqrt(2._jprb)

!               the table look up is done by finding the integer(kind=jpim)
!               it = 1 + int((t- h273)/dttabl)

      dttabl = 0.1_jprb

!     calculate saturation vapor pressure to be used as table
!     calculate difference of saturation pressure between
!     water and ice, dewi, for t< t0
!     calculate a probability function, prbice, for existence of
!     ice crystals
!     calculate a temperature function, hmroft,
!     to multiply hmrcu and hmrst

      demax = 0._jprb
      apri = 1._jprb/(1._jprb -exp(-((topeq0-tci)/tscale)**2))
      test = 2._jprb *apri/(2._jprb*apri-1._jprb )
      if(test <= 0._jprb ) &  
     &  write(KULOUT,*)  'warning: test is < 0 !!!!'
      tphalf = log(2._jprb *apri/(2._jprb *apri-1._jprb ))
      tphalf = tci + tscale*sqrt(tphalf)
      if(tphalf < 0._jprb) &
     &  write(KULOUT,*) 'before do 25,  tphalf=',tphalf
      podpmx = apri*(exp(-0.5_jprb)-1._jprb ) +1._jprb

      do 25 i = 1,1750
      fxt = ht273 - (i-1._jprb) * dttabl

      xti = 1._jprb /ht273 - 1._jprb /fxt
      hdewi(i)  = he273/fxt * exp(heldr*xti) * &
     &            (1._jprb - exp(hedldr*xti))
      demax = max(demax,hdewi(i))

      prbice(i) = apri * (exp(-(((fxt - tci)/tscale)**2)) - &
     &            1._jprb ) + 1._jprb
      prbice(i) = max( prbice(i) , 0._jprb)
      if(fxt < tci)  prbice(i) = 1._jprb
      prbice(i) = min(prbice(i) , 1._jprb)
      if(fxt > 250._jprb) &
     & hmroft(i) = 1.33_jprb *exp(-((fxt-ht273)*0.066_jprb )**2)

      if(fxt <= 250._jprb) then
      x = abs (fxt - 232._jprb) / 18._jprb

      x = x * (1._jprb + x * (1._jprb + 1.333_jprb * x))
      x232 = 1._jprb
      if (fxt .lt. 232._jprb) x232 = -1._jprb

      x = x / (1._jprb + x) * x232

      hmroft(i) = 0.5_jprb*0.15_jprb*(1.07_jprb +x)
      endif

      hmroft(i) = min( hmroft(i) , 1._jprb)
      hmroft(i) = (1._jprb -prbice(i))**2 + prbice(i) * hmroft(i)
      hmroft(i)   = max( hmroft(i) , 3.e-2_jprb )
   25 continue

      prbice(1) = 0._jprb
      hmroft(1) = 1._jprb

!     Normalize with max difference, demax
!     calculate the product of dewi and prbice, called bfeff

      bfmax = 0._jprb

      do 30 i = 1,1750

      hdewi(i)  = hdewi(i)/demax
      bfeff( i) = prbice(i) * (1._jprb -prbice(i)) * hdewi(i)
      bfmax = max(bfmax,bfeff(i))
   30 continue

      do 32 i = 1,1750
      bfeff( i) = bfeff( i) / bfmax
   32 continue

!     ----------------------------------------------------------------
!     Do print-out
!
!    	write(KULOUT,600)
!   	write(KULOUT,605) topeq0,tphalf,podpmx,todpmx
!       write(KULOUT,615)

        do 60 i10 = 1,47,3
          it = 1 - i10
          i = 1 + (i10-1) * 10
          xpt1mp = prbice(i)*(1._jprb -prbice(i))
!    	  write(KULOUT,617) it, hdewi(i),prbice(i),bfeff(i), &
!    &    hmroft(i),xpt1mp
   60  continue

! 600 format(//,' FROM SUHLCOND (condensation initialization) ',/)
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
! 617 format(i10,f9.4,4x,f7.4,4x,f7.4,2x,f7.4,4x,f7.4)


!     parameter values in si units
!     ---------------------------------------------------
!
      conae  = 0.15_jprb
      aecon  = exp(conae)

      cfreez = 0.12_jprb
      coales = 100._jprb
      hccu   = 2.5e-4_jprb
      hcst   = 1.0e-4_jprb
      hcunrm = 3.e4_jprb
      hmrcu  = 2.0e-3_jprb
      hmrst  = 5.0e-4_jprb
      htaucu = 3600._jprb
      tanvil = 253._jprb

      cbfeff = 4._jprb
      hvterm = 5._jprb
      hvsnow = 1._jprb
      hkmelt = 5.e-5_jprb

      stpevp = 5.e-5_jprb
      u00max = 0.975_jprb
      hu00   = 0.85_jprb
      pmoist = 3.0_jprb

      hkevap = 5.0E-05_jprb
      tcir   = 235._jprb

!  asnow  - a parameter together with bsnow and snoref to govern the
!           rate of ice precip before the Bergeron-Findeisen mechanism
!           becomes effective, even if the precip from above is pure
!           ice;
!           the factor cbfsno = asnow*(snowrate/snoref)**bsnow
!           and cbfsno = cbfsno/(1+cbfsno)
!           which multiplies the modified ice probability
!  bsnow  - see asnow
!  snoref - see asnow

      asnow = 9._jprb
      bsnow = 4._jprb
      snoref = 0.05_jprb

!  hkmelt - coefficient for melting of ice in precipitation
!  tanvil - temperature below which convective anvil is allowed and
!           treated as stratiform
!  hcst   - conversion rate of cloud to precipitation drops in stratifor
!           clouds
!  pmoist - exponent for computations of hmoist (eq. 3 in OSZ94)
!
      hkmelt = 2.5e-4_jprb
      tanvil = 253._jprb
      pmoist = 3.0_jprb

!  hkap   - rair/cpair
!  hdldcp - melt_heat/cpair
!  hecdr  - epsilo / hkap
!  hldcp  - levap/cpair

      hkap   = rair/cpair
      hdldcp = melt_heat/cpair
      hecdr  = epsilo / hkap
      hldcp  = levap/cpair

!  coalcu - coalescence factor for convection clouds (c0.mr/2g)
!  coalst - coalescence factor for convection clouds (c0.mr/2g)
!  sqvsno - square root of the snow terminal velocity
!  elotci - epsilo*melt_heat/rair/tcir

      coalcu = 0.5_jprb * hccu* hmrcu / gravit
      coalst = 0.5_jprb * hcst* hmrst / gravit
      sqvsno = sqrt(hvsnow)
      elotci = epsilo*melt_heat/rair/tcir
                                                                             
!  ----------------------------------------------------------------
!  Print some of the parameters                                       
!
!  if( hlprt > 1 ) then 
!  ----------------------------------------------------------------
!    write(unit=kulout,fmt='('' MODULE YHLCOND INITIALIZED '')')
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
!  endif 
!  ---------------------------------------------------------------------
!     if (lhook) call dr_hook('suhlcond',1,zhook_handle)
end subroutine suhlcond 
