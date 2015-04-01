!     path:      $Source: /storm/rc1/cvsroot/rc/rrtmg_sw/src/rrtmg_sw_spcvrt.f90,v $
!     author:    $Author: mike $
!     revision:  $Revision: 1.5 $
!     created:   $Date: 2009/05/22 22:22:22 $

      module rrtmg_sw_spcvrt

!  --------------------------------------------------------------------------
! |                                                                          |
! |  Copyright 2002-2009, Atmospheric & Environmental Research, Inc. (AER).  |
! |  This software may be used, copied, or redistributed as long as it is    |
! |  not sold and this copyright notice is reproduced on each copy made.     |
! |  This model is provided as is without any express or implied warranties. |
! |                       (http://www.rtweb.aer.com/)                        |
! |                                                                          |
!  --------------------------------------------------------------------------

! ------- Modules -------
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOESRTAB , ONLY : BPADE, TRANS, RODLOW, RTBLINT
      use rrtmg_sw_reftra, only: reftra_sw
      use rrtmg_sw_vrtqdr, only: vrtqdr_sw

      implicit none

      contains

! ---------------------------------------------------------------------------
      subroutine spcvrt_sw &
             & (klayers, kstart, kend, kcpr, kdelm, &
             & pavel, ptavel, pz, ptz, ptbound, palbd, palbp, &
             & pclfr, ptauc, pasyc, pomgc, ptaucorig, &
             & ptaur, ptaua, pasya, pomga, prmu0, ptaug, padjflux, &
             & pbbfd, pbbfu, pbbcd, pbbcu, &
             & pbbfddir, pbbcddir)
! ---------------------------------------------------------------------------
!
! Purpose: Contains spectral loop to compute the shortwave radiative fluxes, 
!          using the two-stream method of H. Barker. 
!
! Interface:  *spcvrt_sw* is called from *rrtmg_sw.F90* or rrtmg_sw.1col.F90*
!
! Method:
!    Adapted from two-stream model of H. Barker;
!    Two-stream model options (selected with kmodts in rrtmg_sw_reftra.F90):
!        1: Eddington, 2: PIFM, Zdunkowski et al., 3: discret ordinates
!
! Modifications:
!
! Original: H. Barker
! Revision: Merge with RRTMG_SW: J.-J.Morcrette, ECMWF, Feb 2003
! Revision: Add adjustment for Earth/Sun distance : MJIacono, AER, Oct 2003
! Revision: Bug fix for use of PALBP and PALBD: MJIacono, AER, Nov 2003
! Revision: Bug fix to apply delta scaling to clear sky: AER, Dec 2004
! Revision: Code modified so that delta scaling is not done in cloudy profiles
!           if routine cldprop is used; delta scaling can be applied by swithcing
!           code below if cldprop is not used to get cloud properties. 
!           AER, Jan 2005
! Revision: Uniform formatting for RRTMG: MJIacono, AER, Jul 2006 
! Revision: Use exponential lookup table for transmittance: MJIacono, AER, 
!           Aug 2007 

!!!!!!!!!!!!!!MODIFICATION FOR UV COMPUTATIONS ONLY!!!!!!!!!!!!!!!!!!!!!!!
! ABozzo dec 2014: modified to work at single wavelength in the UV range
!
! ------------------------------------------------------------------

! ------- Declarations ------

! -------- Input -------

      integer(kind=jpim), intent(in) :: klayers
      integer(kind=jpim), intent(in) :: kstart
      integer(kind=jpim), intent(in) :: kend
      integer(kind=jpim), intent(in) :: kcpr
      integer(kind=jpim), intent(in) :: kdelm   ! delta-m scaling flag
                                              ! [0 = direct and diffuse fluxes are unscaled]
                                              ! [1 = direct and diffuse fluxes are scaled]


      real(kind=jprb), intent(in) :: pavel(:)                    ! layer pressure (hPa, mb) 
                                                               !   Dimensions: (klayers)
      real(kind=jprb), intent(in) :: ptavel(:)                    ! layer temperature (K)
                                                               !   Dimensions: (klayers)
      real(kind=jprb), intent(in) :: pz(0:)                      ! level (interface) pressure (hPa, mb)
                                                               !   Dimensions: (0:klayers)
      real(kind=jprb), intent(in) :: ptz(0:)                      ! level temperatures (hPa, mb)
                                                               !   Dimensions: (0:klayers)
      real(kind=jprb), intent(in) :: ptbound                      ! surface temperature (K)
                                                               !   Dimensions: (klayers)
      real(kind=jprb), intent(in) :: padjflux                  ! Earth/Sun distance adjusted solar flux
                                                                  

      real(kind=jprb), intent(in) :: palbd                    ! surface albedo (diffuse)
                                                               !   Dimensions: (nbndsw)
      real(kind=jprb), intent(in) :: palbp                    ! surface albedo (direct)
                                                               !   Dimensions: (nbndsw)
      real(kind=jprb), intent(in) :: prmu0                       ! cosine of solar zenith angle
      real(kind=jprb), intent(in) :: pclfr(:)                    ! cloud fraction
                                                               !   Dimensions: (klayers)
      real(kind=jprb), intent(in) :: ptauc(:)                  ! cloud optical depth
                                                               !   Dimensions: (klayers,nbndsw)
      real(kind=jprb), intent(in) :: pasyc(:)                  ! cloud asymmetry parameter
                                                               !   Dimensions: (klayers,nbndsw)
      real(kind=jprb), intent(in) :: pomgc(:)                  ! cloud single scattering albedo
                                                               !   Dimensions: (klayers,nbndsw)
      real(kind=jprb), intent(in) :: ptaucorig(:)              ! cloud optical depth, non-delta scaled
                                                               !   Dimensions: (klayers,nbndsw)
      real(kind=jprb), intent(in) :: ptaua(:)                  ! aerosol optical depth
                                                               !   Dimensions: (klayers,nbndsw)
      real(kind=jprb), intent(in) :: pasya(:)                  ! aerosol asymmetry parameter
                                                               !   Dimensions: (klayers,nbndsw)
      real(kind=jprb), intent(in) :: pomga(:)                  ! aerosol single scattering albedo

      real(kind=jprb), intent(in) :: ptaur(:)                  !rayleigh optical depth
      real(kind=jprb), intent(in) :: ptaug(:)                  !gas optical depth. Here O3 only! 
 
! ------- Output -------
                                                               !   All Dimensions: (klayers+1)
      real(kind=jprb), intent(out) :: pbbcd(:)
      real(kind=jprb), intent(out) :: pbbcu(:)
      real(kind=jprb), intent(out) :: pbbfd(:)
      real(kind=jprb), intent(out) :: pbbfu(:)
      real(kind=jprb), intent(out) :: pbbfddir(:)
      real(kind=jprb), intent(out) :: pbbcddir(:)


!inactive output, reverted to local (got rid of the intent(out))
      real(kind=jprb) :: zuvcd(klayers+1)
      real(kind=jprb) :: zuvfd(klayers+1)
      real(kind=jprb) :: zuvcddir(klayers+1)
      real(kind=jprb) :: zuvfddir(klayers+1)

      real(kind=jprb) :: znicd(klayers+1)
      real(kind=jprb) :: znifd(klayers+1)
      real(kind=jprb) :: znicddir(klayers+1)
      real(kind=jprb) :: znifddir(klayers+1)

! Output - inactive                                            !   All Dimensions: (klayers+1)
!      real(kind=jprb), intent(out) :: puvcu(:)
!      real(kind=jprb), intent(out) :: puvfu(:)
!      real(kind=jprb), intent(out) :: pnicu(:)
!      real(kind=jprb), intent(out) :: pnifu(:)
!      real(kind=jprb), intent(out) :: pvscd(:)
!      real(kind=jprb), intent(out) :: pvscu(:)
!      real(kind=jprb), intent(out) :: pvsfd(:)
!      real(kind=jprb), intent(out) :: pvsfu(:)


! ------- Local -------

      logical :: llrtchkclr(klayers),llrtchkcld(klayers)

      integer(kind=jpim)  :: ilev
      integer(kind=jpim) :: ib1, ib2, ibm, igt, ikl
      integer(kind=jpim) :: iw, jb, jg, jk
!      integer(kind=jpim), parameter :: nuv = ?? 
      integer(kind=jpim), parameter ::  igptsw=1 
      integer(kind=jpim) :: itind

      real(kind=jprb) :: ztblind, ze1
      real(kind=jprb) :: zclear, zcloud
      real(kind=jprb) :: zdbt(klayers+1), zdbt_nodel(klayers+1)
      real(kind=jprb) :: zgcc(klayers), zgco(klayers)
      real(kind=jprb) :: zomcc(klayers), zomco(klayers)
      real(kind=jprb) :: zrdnd(klayers+1), zrdndc(klayers+1)
      real(kind=jprb) :: zref(klayers+1), zrefc(klayers+1), zrefo(klayers+1)
      real(kind=jprb) :: zrefd(klayers+1), zrefdc(klayers+1), zrefdo(klayers+1)
      real(kind=jprb) :: zrup(klayers+1), zrupd(klayers+1)
      real(kind=jprb) :: zrupc(klayers+1), zrupdc(klayers+1)
      real(kind=jprb) :: ztauc(klayers), ztauo(klayers)
      real(kind=jprb) :: ztdbt(klayers+1)
      real(kind=jprb) :: ztra(klayers+1), ztrac(klayers+1), ztrao(klayers+1)
      real(kind=jprb) :: ztrad(klayers+1), ztradc(klayers+1), ztrado(klayers+1)
      real(kind=jprb) :: zdbtc(klayers+1), ztdbtc(klayers+1)
      real(kind=jprb) :: zincflx, zdbtc_nodel(klayers+1) 
      real(kind=jprb) :: ztdbt_nodel(klayers+1), ztdbtc_nodel(klayers+1)

      real(kind=jprb) :: zdbtmc, zdbtmo, zf
      real(kind=jprb) :: zwf, ztauorig, zrepclc
!     real(kind=jprb) :: zincflux                                   ! inactive

! Arrays from rrtmg_sw_taumoln routines

!      real(kind=jprb) :: ptaug(klayers,16), ztaur(klayers,16)
!      real(kind=jprb) :: zsflxzen(16)



! Arrays from rrtmg_sw_vrtqdr routine

      real(kind=jprb) :: zcd(klayers+1,igptsw), zcu(klayers+1,igptsw)
      real(kind=jprb) :: zfd(klayers+1,igptsw), zfu(klayers+1,igptsw)

!for the exp lookup tables I use the arrays already available in IFS
!a bit dirty, it needs cleanup for final version
      real(kind=jprb) :: ztblint,zod_lo
      real(kind=jprb) , dimension(0:10000) :: zexp_tbl

! Inactive arrays
!     real(kind=jprb) :: zbbcd(klayers+1), zbbcu(klayers+1)
!     real(kind=jprb) :: zbbfd(klayers+1), zbbfu(klayers+1)
!     real(kind=jprb) :: zbbfddir(klayers+1), zbbcddir(klayers+1)

! ------------------------------------------------------------------

! Initializations

      zod_lo=RODLOW
      ztblint=RTBLINT
      zexp_tbl=TRANS

      ib1 = kstart
      ib2 = kend
      ilev = klayers
      iw = 0
      zrepclc = 1.e-12_jprb
!      zincflux = 0.0_jprb

      do jk=1,ilev+1
         pbbcd(jk)=0._jprb
         pbbcu(jk)=0._jprb
         pbbfd(jk)=0._jprb
         pbbfu(jk)=0._jprb
         pbbcddir(jk)=0._jprb
         pbbfddir(jk)=0._jprb
         zuvcd(jk)=0._jprb
         zuvfd(jk)=0._jprb
         zuvcddir(jk)=0._jprb
         zuvfddir(jk)=0._jprb
         znicd(jk)=0._jprb
         znifd(jk)=0._jprb
         znicddir(jk)=0._jprb
         znifddir(jk)=0._jprb
      enddo


! Calculate the optical depths for gaseous absorption and Rayleigh scattering

      
! Top of shortwave spectral band loop, jb = 16 -> 29; ibm = 1 -> 14
!UVmod (AB 2014): only one "band" between 250nm and 400nm. The g-points become here the
!monochromatic wavelengths. Their number depends on the resolution chosen in UVRAD.F90
!the call is done already in the spectral loop so no need here of any g-point loop

      do jb = ib1, ib2

!        do jk=1,ilev+1
!           zbbcd(jk)=0.0_jprb
!           zbbcu(jk)=0.0_jprb
!           zbbfd(jk)=0.0_jprb
!           zbbfu(jk)=0.0_jprb
!        enddo

! Top of g-point interval loop within each band (iw is cumulative counter) 
         do jg = 1,1 !igt
            iw = iw+1

! Apply adjustments for correct Earth/Sun distance and zenith angle to incoming solar flux
!            zincflx(iw) = padjflux(jb) * zsflxzen(iw) * prmu0
!already provided adjusted flux in input, computed in UVRAD
            zincflx = padjflux 
!             zincflux = zincflux + padjflux(jb) * zsflxzen(iw) * prmu0           ! inactive

! Compute layer reflectances and transmittances for direct and diffuse sources, 
! first clear then cloudy

! zrefc(jk)  direct albedo for clear
! zrefo(jk)  direct albedo for cloud
! zrefdc(jk) diffuse albedo for clear
! zrefdo(jk) diffuse albedo for cloud
! ztrac(jk)  direct transmittance for clear
! ztrao(jk)  direct transmittance for cloudy
! ztradc(jk) diffuse transmittance for clear
! ztrado(jk) diffuse transmittance for cloudy
!  
! zref(jk)   direct reflectance
! zrefd(jk)  diffuse reflectance
! ztra(jk)   direct transmittance
! ztrad(jk)  diffuse transmittance
!
! zdbtc(jk)  clear direct beam transmittance
! zdbto(jk)  cloudy direct beam transmittance
! zdbt(jk)   layer mean direct beam transmittance
! ztdbt(jk)  total direct beam transmittance at levels

! Clear-sky    
!   TOA direct beam    
            ztdbtc(1)=1.0_jprb
            ztdbtc_nodel(1)=1.0_jprb
!   Surface values
            zdbtc(ilev+1) =0.0_jprb
            ztrac(ilev+1) =0.0_jprb
            ztradc(ilev+1)=0.0_jprb
            zrefc(ilev+1) =palbp
            zrefdc(ilev+1)=palbd
            zrupc(ilev+1) =palbp
            zrupdc(ilev+1)=palbd
           
! Cloudy-sky    
!   Surface values
            ztrao(ilev+1) =0.0_jprb
            ztrado(ilev+1)=0.0_jprb
            zrefo(ilev+1) =palbp
            zrefdo(ilev+1)=palbd
           
! Total sky    
!   TOA direct beam    
            ztdbt(1)=1.0_jprb
            ztdbt_nodel(1)=1.0_jprb
!   Surface values
            zdbt(ilev+1) =0.0_jprb
            ztra(ilev+1) =0.0_jprb
            ztrad(ilev+1)=0.0_jprb
            zref(ilev+1) =palbp
            zrefd(ilev+1)=palbd
            zrup(ilev+1) =palbp
            zrupd(ilev+1)=palbd
    

! Top of layer loop
            do jk=1,ilev

! Note: two-stream calculations proceed from top to bottom; 
!   RRTMG_SW quantities are given bottom to top and are reversed here
! UV PROCESSOR: NO NEED TO REVERSE, INPUT ALREADY TOP-DOWN
               ikl=jk !ilev+1-jk

! Set logical flag to do REFTRA calculation
!   Do REFTRA for all clear layers
               llrtchkclr(jk)=.true.

!   Do REFTRA only for cloudy layers in profile, since already done for clear layers
               llrtchkcld(jk)=.false.
               llrtchkcld(jk)=(pclfr(ikl) > zrepclc)

! Clear-sky optical parameters - this section inactive     
!   Original
!               ztauc(jk) = ztaur(ikl,iw) + ptaug(ikl,iw)
!               zomcc(jk) = ztaur(ikl,iw) / ztauc(jk)
!               zgcc(jk) = 0.0001_jprb
!   Total sky optical parameters        
!               ztauo(jk) = ztaur(ikl,iw) + ptaug(ikl,iw) + ptauc(ikl,ibm)
!               zomco(jk) = ptauc(ikl,ibm) * pomgc(ikl,ibm) + ztaur(ikl,iw)
!               zgco (jk) = (ptauc(ikl,ibm) * pomgc(ikl,ibm) * pasyc(ikl,ibm) + &
!                           ztaur(ikl,iw) * 0.0001_jprb) / zomco(jk)
!               zomco(jk) = zomco(jk) / ztauo(jk)

! Clear-sky optical parameters including aerosols
               ztauc(jk) = ptaur(ikl) + ptaug(ikl) + ptaua(ikl)
               zomcc(jk) = ptaur(ikl) * 1.0_jprb + ptaua(ikl) * pomga(ikl)
               zgcc(jk) = pasya(ikl) * pomga(ikl) * ptaua(ikl) / zomcc(jk)
               zomcc(jk) = zomcc(jk) / ztauc(jk)

! Pre-delta-scaling clear and cloudy direct beam transmittance (must use 'orig', unscaled cloud OD)       
!   \/\/\/ This block of code is only needed for unscaled direct beam calculation
               if (kdelm == 0) then
!     
                  zclear = 1.0_jprb - pclfr(ikl)
                  zcloud = pclfr(ikl)

! Clear
!                   zdbtmc = exp(-ztauc(jk) / prmu0)
 
! Use exponential lookup table for transmittance, or expansion of exponential for low tau
                  ze1 = ztauc(jk) / prmu0
                  if (ze1 <= zod_lo) then
                     zdbtmc = 1._jprb - ze1 + 0.5_jprb * ze1 * ze1
                  else 
                     ztblind = ze1 / (bpade + ze1)
                     itind = ztblint * ztblind + 0.5_jprb
                     zdbtmc = zexp_tbl(itind)
                  endif

                  zdbtc_nodel(jk) = zdbtmc
                  ztdbtc_nodel(jk+1) = zdbtc_nodel(jk) * ztdbtc_nodel(jk)

! Clear + Cloud
                  ztauorig = ztauc(jk) + ptaucorig(ikl)
!                   zdbtmo = exp(-ztauorig / prmu0)

! Use exponential lookup table for transmittance, or expansion of exponential for low tau
                  ze1 = ztauorig / prmu0
                  if (ze1 <= zod_lo) then
                     zdbtmo = 1._jprb - ze1 + 0.5_jprb * ze1 * ze1
                  else
                     ztblind = ze1 / (bpade + ze1)
                     itind = ztblint * ztblind + 0.5_jprb
                     zdbtmo = zexp_tbl(itind)
                  endif

                  zdbt_nodel(jk) = zclear * zdbtmc + zcloud * zdbtmo
                  ztdbt_nodel(jk+1) = zdbt_nodel(jk) * ztdbt_nodel(jk)

               endif
!   /\/\/\ Above code only needed for unscaled direct beam calculation


! Delta scaling - clear   
               zf = zgcc(jk) * zgcc(jk)
               zwf = zomcc(jk) * zf
               ztauc(jk) = (1.0_jprb - zwf) * ztauc(jk)
               zomcc(jk) = (zomcc(jk) - zwf) / (1.0_jprb - zwf)
               zgcc (jk) = (zgcc(jk) - zf) / (1.0_jprb - zf)

! Total sky optical parameters (cloud properties already delta-scaled)
!   Use this code if cloud properties are derived in rrtmg_sw_cldprop       
               if (kcpr >= 1) then
                  ztauo(jk) = ztauc(jk) + ptauc(ikl)
                  zomco(jk) = ztauc(jk) * zomcc(jk) + ptauc(ikl) * pomgc(ikl) 
                  zgco (jk) = (ptauc(ikl) * pomgc(ikl) * pasyc(ikl) + &
                              & ztauc(jk) * zomcc(jk) * zgcc(jk)) / zomco(jk)
                  zomco(jk) = zomco(jk) / ztauo(jk)

! Total sky optical parameters (if cloud properties not delta scaled)
!   Use this code if cloud properties are not derived in rrtmg_sw_cldprop       
               elseif (kcpr == 0) then
                  ztauo(jk) = ptaur(ikl) + ptaug(ikl) + ptaua(ikl) + ptauc(ikl)
                  zomco(jk) = ptaua(ikl) * pomga(ikl) + ptauc(ikl) * pomgc(ikl) + &
                              & ptaur(ikl) * 1.0_jprb
                  zgco (jk) = (ptauc(ikl) * pomgc(ikl) * pasyc(ikl) + &
                              & ptaua(ikl)*pomga(ikl)*pasya(ikl)) / zomco(jk)
                  zomco(jk) = zomco(jk) / ztauo(jk)

! Delta scaling - clouds 
!   Use only if subroutine rrtmg_sw_cldprop is not used to get cloud properties and to apply delta scaling
                  zf = zgco(jk) * zgco(jk)
                  zwf = zomco(jk) * zf
                  ztauo(jk) = (1._jprb - zwf) * ztauo(jk)
                  zomco(jk) = (zomco(jk) - zwf) / (1.0_jprb - zwf)
                  zgco (jk) = (zgco(jk) - zf) / (1.0_jprb - zf)
               endif 

! End of layer loop
            enddo    


! Clear sky reflectivities
            call reftra_sw (ilev, &
                            & llrtchkclr, zgcc, prmu0, ztauc, zomcc, &
                            & zrefc, zrefdc, ztrac, ztradc)

! Total sky reflectivities      
            call reftra_sw (ilev, &
                            & llrtchkcld, zgco, prmu0, ztauo, zomco, &
                            & zrefo, zrefdo, ztrao, ztrado)


            do jk=1,ilev

! Combine clear and cloudy contributions for total sky
               ikl = jk !ilev+1-jk again, no need to reverse cloud cover
               zclear = 1.0_jprb - pclfr(ikl)
               zcloud = pclfr(ikl)

               zref(jk) = zclear*zrefc(jk) + zcloud*zrefo(jk)
               zrefd(jk)= zclear*zrefdc(jk) + zcloud*zrefdo(jk)
               ztra(jk) = zclear*ztrac(jk) + zcloud*ztrao(jk)
               ztrad(jk)= zclear*ztradc(jk) + zcloud*ztrado(jk)

! Direct beam transmittance        

! Clear
!                zdbtmc = exp(-ztauc(jk) / prmu0)

! Use exponential lookup table for transmittance, or expansion of 
! exponential for low tau
               ze1 = ztauc(jk) / prmu0
               if (ze1 <= zod_lo) then
                  zdbtmc = 1._jprb - ze1 + 0.5_jprb * ze1 * ze1
               else
                  ztblind = ze1 / (bpade + ze1)
                  itind = ztblint * ztblind + 0.5_jprb
                  zdbtmc = zexp_tbl(itind)
               endif

               zdbtc(jk) = zdbtmc
               ztdbtc(jk+1) = zdbtc(jk)*ztdbtc(jk)

! Clear + Cloud
!                zdbtmo = exp(-ztauo(jk) / prmu0)

! Use exponential lookup table for transmittance, or expansion of 
! exponential for low tau
               ze1 = ztauo(jk) / prmu0
               if (ze1 <= zod_lo) then
                  zdbtmo = 1._jprb - ze1 + 0.5_jprb * ze1 * ze1
               else
                  ztblind = ze1 / (bpade + ze1)
                  itind = ztblint * ztblind + 0.5_jprb
                  zdbtmo = zexp_tbl(itind)
               endif

               zdbt(jk) = zclear*zdbtmc + zcloud*zdbtmo
               ztdbt(jk+1) = zdbt(jk)*ztdbt(jk)
        
            enddo           
                 
! Vertical quadrature for clear-sky fluxes

            call vrtqdr_sw (ilev, iw, &
                            & zrefc, zrefdc, ztrac, ztradc, &
                            & zdbtc, zrdndc, zrupc, zrupdc, ztdbtc, &
                            & zcd, zcu)
      
! Vertical quadrature for cloudy fluxes

            call vrtqdr_sw (ilev, iw, &
                            & zref, zrefd, ztra, ztrad, &
                            & zdbt, zrdnd, zrup, zrupd, ztdbt, &
                            & zfd, zfu)

! Upwelling and downwelling fluxes at levels
!   Two-stream calculations go from top to bottom; 
!   layer indexing is reversed to go bottom to top for output arrays

            do jk=1,ilev+1
               ikl=ilev+2-jk 



! Accumulate spectral fluxes over bands - inactive
!               zbbfu(ikl) = zbbfu(ikl) + zincflx*zfu(jk,iw)  
!               zbbfd(ikl) = zbbfd(ikl) + zincflx(iw)*zfd(jk,iw)
!               zbbcu(ikl) = zbbcu(ikl) + zincflx(iw)*zcu(jk,iw)
!               zbbcd(ikl) = zbbcd(ikl) + zincflx(iw)*zcd(jk,iw)
!               zbbfddir(ikl) = zbbfddir(ikl) + zincflx(iw)*ztdbt_nodel(jk)
!               zbbcddir(ikl) = zbbcddir(ikl) + zincflx(iw)*ztdbtc_nodel(jk)

! Accumulate spectral fluxes over whole spectrum  
               pbbfu(ikl) = pbbfu(ikl) + zincflx*zfu(jk,iw)
               pbbfd(ikl) = pbbfd(ikl) + zincflx*zfd(jk,iw)
               pbbcu(ikl) = pbbcu(ikl) + zincflx*zcu(jk,iw)
               pbbcd(ikl) = pbbcd(ikl) + zincflx*zcd(jk,iw)
               if (kdelm == 0) then 
                  pbbfddir(ikl) = pbbfddir(ikl) + zincflx*ztdbt_nodel(jk)
                  pbbcddir(ikl) = pbbcddir(ikl) + zincflx*ztdbtc_nodel(jk)
               elseif (kdelm == 1) then
                  pbbfddir(ikl) = pbbfddir(ikl) + zincflx*ztdbt(jk)
                  pbbcddir(ikl) = pbbcddir(ikl) + zincflx*ztdbtc(jk)
               endif

! Accumulate direct fluxes for UV/visible bands
               if (ibm >= 10 .and. ibm <= 13) then
                  zuvcd(ikl) = zuvcd(ikl) + zincflx*zcd(jk,iw)
                  zuvfd(ikl) = zuvfd(ikl) + zincflx*zfd(jk,iw)
                  if (kdelm == 0) then 
                     zuvfddir(ikl) = zuvfddir(ikl) + zincflx*ztdbt_nodel(jk)
                     zuvcddir(ikl) = zuvcddir(ikl) + zincflx*ztdbtc_nodel(jk)
                  elseif (kdelm == 1) then
                     zuvfddir(ikl) = zuvfddir(ikl) + zincflx*ztdbt(jk)
                     zuvcddir(ikl) = zuvcddir(ikl) + zincflx*ztdbtc(jk)
                  endif
! Accumulate direct fluxes for near-IR bands
               elseif (ibm == 14 .or. ibm <= 9) then  
                  znicd(ikl) = znicd(ikl) + zincflx*zcd(jk,iw)
                  znifd(ikl) = znifd(ikl) + zincflx*zfd(jk,iw)
                  if (kdelm == 0) then 
                     znifddir(ikl) = znifddir(ikl) + zincflx*ztdbt_nodel(jk)
                     znicddir(ikl) = znicddir(ikl) + zincflx*ztdbtc_nodel(jk)
                  elseif (kdelm == 1) then
                     znifddir(ikl) = znifddir(ikl) + zincflx*ztdbt(jk)
                     znicddir(ikl) = znicddir(ikl) + zincflx*ztdbtc(jk)
                  endif
               endif

            enddo

! End loop on jg, g-point interval
         enddo             

! End loop on jb, spectral band
      enddo                    

      end subroutine spcvrt_sw

      end module rrtmg_sw_spcvrt


