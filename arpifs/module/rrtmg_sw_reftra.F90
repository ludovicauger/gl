!     path:      $Source: /storm/rc1/cvsroot/rc/rrtmg_sw/src/rrtmg_sw_reftra.f90,v $
!     author:    $Author: mike $
!     revision:  $Revision: 1.5 $
!     created:   $Date: 2009/05/22 22:22:22 $

      module rrtmg_sw_reftra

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

      USE PARKIND1  ,ONLY : JPIM     , JPRB
      USE YOESRTAB , ONLY : BPADE, TRANS, RODLOW, RTBLINT
      USE YOERAD , ONLY : YRERAD
      implicit none

      contains

! --------------------------------------------------------------------
      subroutine reftra_sw(klayers, ldrtchk, pgg, prmuz, ptau, pw, &
                         &  pref, prefd, ptra, ptrad)
! --------------------------------------------------------------------
  
! Purpose: computes the reflectivity and transmissivity of a clear or 
!   cloudy layer using a choice of various approximations.
!
! Interface:  *rrtmg_sw_reftra* is called by *rrtmg_sw_spcvrt*
!
! Description:
! explicit arguments :
! --------------------
! inputs
! ------ 
!      ldrtchk = .t. for all layers in clear profile
!      ldrtchk = .t. for cloudy layers in cloud profile 
!              = .f. for clear layers in cloud profile
!      pgg     = assymetry factor
!      prmuz   = cosine solar zenith angle
!      ptau    = optical thickness
!      pw      = single scattering albedo
!
! outputs
! -------
!      pref    : collimated beam reflectivity
!      prefd   : diffuse beam reflectivity 
!      ptra    : collimated beam transmissivity
!      ptrad   : diffuse beam transmissivity
!
!
! Method:
! -------
!      standard delta-eddington, p.i.f.m., or d.o.m. layer calculations.
!      kmodts  = 1 eddington (joseph et al., 1976)
!              = 2 pifm (zdunkowski et al., 1980)
!              = 3 discrete ordinates (liou, 1973)
!
!
! Modifications:
! --------------
! Original: J-JMorcrette, ECMWF, Feb 2003
! Revised for F90 reformatting: MJIacono, AER, Jul 2006
! Revised to add exponential lookup table: MJIacono, AER, Aug 2007
!
! ABozzo Dec 2014: small changes (modules) to work 
! as monochromatic UV code in ECMWF IFS
! ------------------------------------------------------------------

! ------- Declarations ------

! ------- Input -------
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      integer(kind=JPIM), intent(in) :: klayers

      logical, intent(in) :: ldrtchk(:)                         ! Logical flag for reflectivity and
                                                               ! and transmissivity calculation; 
                                                               !   Dimensions: (klayers)

      real(kind=JPRB), intent(in) :: pgg(:)                      ! asymmetry parameter
                                                               !   Dimensions: (klayers)
      real(kind=JPRB), intent(in) :: ptau(:)                     ! optical depth
                                                               !   Dimensions: (klayers)
      real(kind=JPRB), intent(in) :: pw(:)                       ! single scattering albedo 
                                                               !   Dimensions: (klayers)
      real(kind=JPRB), intent(in) :: prmuz                       ! cosine of solar zenith angle

! ------- Output -------

      real(kind=JPRB), intent(inout) :: pref(:)                  ! direct beam reflectivity
                                                               !   Dimensions: (klayers+1)
      real(kind=JPRB), intent(inout) :: prefd(:)                 ! diffuse beam reflectivity
                                                               !   Dimensions: (klayers+1)
      real(kind=JPRB), intent(inout) :: ptra(:)                  ! direct beam transmissivity
                                                               !   Dimensions: (klayers+1)
      real(kind=JPRB), intent(inout) :: ptrad(:)                 ! diffuse beam transmissivity
                                                               !   Dimensions: (klayers+1)

! ------- Local -------

      integer(kind=JPIM) :: jk!, kmodts
      integer(kind=JPIM) :: itind

      real(kind=JPRB) :: ztblind
      real(kind=JPRB) :: za, za1, za2
      real(kind=JPRB) :: zbeta, zdend, zdenr, zdent
      real(kind=JPRB) :: ze1, ze2, zem1, zem2, zemm, zep1, zep2
      real(kind=JPRB) :: zg, zg3, zgamma1, zgamma2, zgamma3, zgamma4, zgt
      real(kind=JPRB) :: zr1, zr2, zr3, zr4, zr5
      real(kind=JPRB) :: zrk, zrk2, zrkg, zrm1, zrp, zrp1, zrpp
      real(kind=JPRB) :: zsr3, zt1, zt2, zt3, zt4, zt5, zto1
      real(kind=JPRB) :: zw, zwcrit, zwo

      real(kind=JPRB), parameter :: eps = 1.e-08_JPRB

!for the exp lookup tables I use the arrays already available in IFS
!a bit dirty, it needs cleanup in the final version
      real(kind=JPRB) :: ztblint,zod_lo
      real(kind=JPRB) , dimension(0:10000) :: zexp_tbl
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

! Initialize
IF (LHOOK) CALL DR_HOOK('rrtmg_sw_reftra:reftra_sw',0,ZHOOK_HANDLE)
      zod_lo=RODLOW
      ztblint=RTBLINT
      zexp_tbl=TRANS


      zsr3=sqrt(3._JPRB)
      zwcrit=0.9999995_JPRB
      !kmodts=2 !AB passed through naerad

      do jk=1, klayers
         if (.not.ldrtchk(jk)) then
            pref(jk) =0._JPRB
            ptra(jk) =1._JPRB
            prefd(jk)=0._JPRB
            ptrad(jk)=1._JPRB
         else
            zto1=ptau(jk)
            zw  =pw(jk)
            zg  =pgg(jk)  

! General two-stream expressions

            zg3= 3._JPRB * zg
            if (YRERAD%kmodts == 1) then
               zgamma1= (7._JPRB - zw * (4._JPRB + zg3)) * 0.25_JPRB
               zgamma2=-(1._JPRB - zw * (4._JPRB - zg3)) * 0.25_JPRB
               zgamma3= (2._JPRB - zg3 * prmuz ) * 0.25_JPRB
            elseif (YRERAD%kmodts == 2) then  
               zgamma1= (8._JPRB - zw * (5._JPRB + zg3)) * 0.25_JPRB
               zgamma2=  3._JPRB *(zw * (1._JPRB - zg )) * 0.25_JPRB
               zgamma3= (2._JPRB - zg3 * prmuz ) * 0.25_JPRB
            elseif (YRERAD%kmodts == 3) then  
               zgamma1= zsr3 * (2._JPRB - zw * (1._JPRB + zg)) * 0.5_JPRB
               zgamma2= zsr3 * zw * (1._JPRB - zg ) * 0.5_JPRB
               zgamma3= (1._JPRB - zsr3 * zg * prmuz ) * 0.5_JPRB
            endif
            zgamma4= 1._JPRB - zgamma3
    
! Recompute original s.s.a. to test for conservative solution

            zwo= zw / (1._JPRB - (1._JPRB - zw) * (zg / (1._JPRB - zg))**2)


            if (zwo >= zwcrit) then
! Conservative scattering

               za  = zgamma1 * prmuz 
               za1 = za - zgamma3
               zgt = zgamma1 * zto1
        
! Homogeneous reflectance and transmittance,
! collimated beam

               ze1 = min ( zto1 / prmuz , 500._JPRB)
!               ze2 = exp( -ze1 )

! Use exponential lookup table for transmittance, or expansion of 
! exponential for low tau
               if (ze1 <= zod_lo) then 
                  ze2 = 1._JPRB - ze1 + 0.5_JPRB * ze1 * ze1
               else
                  ztblind = ze1 / (bpade + ze1)
                  itind = ztblint * ztblind + 0.5_JPRB
                  ze2 = zexp_tbl(itind)
               endif
!

               pref(jk) = (zgt - za1 * (1._JPRB - ze2)) / (1._JPRB + zgt)
               ptra(jk) = 1._JPRB - pref(jk)

! isotropic incidence

               prefd(jk) = zgt / (1._JPRB + zgt)
               ptrad(jk) = 1._JPRB - prefd(jk)        

! This is applied for consistency between total (delta-scaled) and direct (unscaled) 
! calculations at very low optical depths (tau < 1.e-4) when the exponential lookup
! table returns a transmittance of 1.0.
               if (ze2 == 1.0_JPRB) then 
                  pref(jk) = 0.0_JPRB
                  ptra(jk) = 1.0_JPRB
                  prefd(jk) = 0.0_JPRB
                  ptrad(jk) = 1.0_JPRB
               endif

            else
! Non-conservative scattering

               za1 = zgamma1 * zgamma4 + zgamma2 * zgamma3
               za2 = zgamma1 * zgamma3 + zgamma2 * zgamma4
               zrk = sqrt ( zgamma1**2 - zgamma2**2)
               zrp = zrk * prmuz               
               zrp1 = 1._JPRB + zrp
               zrm1 = 1._JPRB - zrp
               zrk2 = 2._JPRB * zrk
               zrpp = 1._JPRB - zrp*zrp
               zrkg = zrk + zgamma1
               zr1  = zrm1 * (za2 + zrk * zgamma3)
               zr2  = zrp1 * (za2 - zrk * zgamma3)
               zr3  = zrk2 * (zgamma3 - za2 * prmuz )
               zr4  = zrpp * zrkg
               zr5  = zrpp * (zrk - zgamma1)
               zt1  = zrp1 * (za1 + zrk * zgamma4)
               zt2  = zrm1 * (za1 - zrk * zgamma4)
               zt3  = zrk2 * (zgamma4 + za1 * prmuz )
               zt4  = zr4
               zt5  = zr5

! mji - reformulated code to avoid potential floating point exceptions
!               zbeta = - zr5 / zr4
               zbeta = (zgamma1 - zrk) / zrkg
!!
        
! Homogeneous reflectance and transmittance

               ze1 = min ( zrk * zto1, 500._JPRB)
               ze2 = min ( zto1 / prmuz , 500._JPRB)
!
! Original
!              zep1 = exp( ze1 )
!              zem1 = exp(-ze1 )
!              zep2 = exp( ze2 )
!              zem2 = exp(-ze2 )
!
! Revised original, to reduce exponentials
!              zep1 = exp( ze1 )
!              zem1 = 1._JPRB / zep1
!              zep2 = exp( ze2 )
!              zem2 = 1._JPRB / zep2
!

! Use exponential lookup table for transmittance, or expansion of 
! exponential for low tau
               if (ze1 <= zod_lo) then 
                  zem1 = 1._JPRB - ze1 + 0.5_JPRB * ze1 * ze1
                  zep1 = 1._JPRB / zem1
               else
                  ztblind = ze1 / (bpade + ze1)
                  itind = ztblint * ztblind + 0.5_JPRB
                  zem1 = zexp_tbl(itind)
                  zep1 = 1._JPRB / zem1
               endif



               if (ze2 <= zod_lo) then 
                  zem2 = 1._JPRB - ze2 + 0.5_JPRB * ze2 * ze2
                  zep2 = 1._JPRB / zem2
               else
                  ztblind = ze2 / (bpade + ze2)
                  itind = ztblint * ztblind + 0.5_JPRB
                  zem2 = zexp_tbl(itind)
                  zep2 = 1._JPRB / zem2
               endif



! collimated beam

! mji - reformulated code to avoid potential floating point exceptions
!               zdenr = zr4*zep1 + zr5*zem1
!               pref(jk) = zw * (zr1*zep1 - zr2*zem1 - zr3*zem2) / zdenr
!               zdent = zt4*zep1 + zt5*zem1
!               ptra(jk) = zem2 - zem2 * zw * (zt1*zep1 - zt2*zem1 - zt3*zep2) / zdent

               zdenr = zr4*zep1 + zr5*zem1
               zdent = zt4*zep1 + zt5*zem1
               if (zdenr >= -eps .and. zdenr <= eps) then
                  pref(jk) = eps
                  ptra(jk) = zem2
               else 
                  pref(jk) = zw * (zr1*zep1 - zr2*zem1 - zr3*zem2) / zdenr
                  ptra(jk) = zem2 - zem2 * zw * (zt1*zep1 - zt2*zem1 - zt3*zep2) / zdent
               endif
!!

! diffuse beam

               zemm = zem1*zem1
               zdend = 1._JPRB / ( (1._JPRB - zbeta*zemm ) * zrkg)
               prefd(jk) =  zgamma2 * (1._JPRB - zemm) * zdend
               ptrad(jk) =  zrk2*zem1*zdend

            endif

         endif         



      enddo    

IF (LHOOK) CALL DR_HOOK('rrtmg_sw_reftra:reftra_sw',1,ZHOOK_HANDLE)

      end subroutine reftra_sw

      end module rrtmg_sw_reftra

