!     path:      $Source:rrtmg_sw_vrtqdr /storm/rc1/cvsroot/rc/rrtmg_sw/src/rrtmg_sw_vrtqdr.f90,v $
!     author:    $Author: mike $
!     revision:  $Revision: 1.4 $
!     created:   $Date: 2009/05/22 22:22:22 $
!
      module rrtmg_sw_vrtqdr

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
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!      use parrrsw, only: ngptsw

      implicit none

      contains

! --------------------------------------------------------------------------
      subroutine vrtqdr_sw(klev, kw, &
                           & pref, prefd, ptra, ptrad, &
                           & pdbt, prdnd, prup, prupd, ptdbt, &
                           & pfd, pfu)
! --------------------------------------------------------------------------
 
! Purpose: This routine performs the vertical quadrature integration
!
! Interface:  *vrtqdr_sw* is called from *spcvrt_sw* and *spcvmc_sw*
!
! Modifications.
! 
! Original: H. Barker
! Revision: Integrated with rrtmg_sw, J.-J. Morcrette, ECMWF, Oct 2002
! Revision: Reformatted for consistency with rrtmg_lw: MJIacono, AER, Jul 2006

!!!!!!!!MODIFICATIONS FOR UV PROCESSOR!!!!!!!
! ABozzo Dec 2014. Small changes to work as monochromatic UV code
!-----------------------------------------------------------------------

! ------- Declarations -------

! Input

      integer(kind=JPIM), intent (in) :: klev                   ! number of model layers
      integer(kind=JPIM), intent (in) :: kw                     ! g-point index

      real(kind=JPRB), intent(in) :: pref(:)                    ! direct beam reflectivity
                                                              !   Dimensions: (nlayers+1)
      real(kind=JPRB), intent(in) :: prefd(:)                   ! diffuse beam reflectivity
                                                              !   Dimensions: (nlayers+1)
      real(kind=JPRB), intent(in) :: ptra(:)                    ! direct beam transmissivity
                                                              !   Dimensions: (nlayers+1)
      real(kind=JPRB), intent(in) :: ptrad(:)                   ! diffuse beam transmissivity
                                                              !   Dimensions: (nlayers+1)

      real(kind=JPRB), intent(in) :: pdbt(:)
                                                              !   Dimensions: (nlayers+1)
      real(kind=JPRB), intent(in) :: ptdbt(:)
                                                              !   Dimensions: (nlayers+1)

      real(kind=JPRB), intent(inout) :: prdnd(:)
                                                              !   Dimensions: (nlayers+1)
      real(kind=JPRB), intent(inout) :: prup(:)
                                                              !   Dimensions: (nlayers+1)
      real(kind=JPRB), intent(inout) :: prupd(:)
                                                              !   Dimensions: (nlayers+1)

! Output
      real(kind=JPRB), intent(out) :: pfd(:,:)                  ! downwelling flux (W/m2)
                                                              !   Dimensions: (nlayers+1,ngptsw)
                                                              ! unadjusted for earth/sun distance or zenith angle
      real(kind=JPRB), intent(out) :: pfu(:,:)                  ! upwelling flux (W/m2)
                                                              !   Dimensions: (nlayers+1,ngptsw)
                                                              ! unadjusted for earth/sun distance or zenith angle

! Local

      integer(kind=JPIM) :: ikp, ikx, jk

      real(kind=JPRB) :: zreflect
      real(kind=JPRB) :: ztdn(klev+1)  
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! Definitions
!
! pref(jk)   direct reflectance
! prefd(jk)  diffuse reflectance
! ptra(jk)   direct transmittance
! ptrad(jk)  diffuse transmittance
!
! pdbt(jk)   layer mean direct beam transmittance
! ptdbt(jk)  total direct beam transmittance at levels
!
!-----------------------------------------------------------------------------
                   
! Link lowest layer with surface
IF (LHOOK) CALL DR_HOOK('rrtmg_sw_vrtqdr',0,ZHOOK_HANDLE)

      zreflect = 1._JPRB / (1._JPRB - prefd(klev+1) * prefd(klev))
      prup(klev) = pref(klev) + (ptrad(klev) * &
                 & ((ptra(klev) - pdbt(klev)) * prefd(klev+1) + &
                 &  pdbt(klev) * pref(klev+1))) * zreflect
      prupd(klev) = prefd(klev) + ptrad(klev) * ptrad(klev) * &
                    & prefd(klev+1) * zreflect

! Pass from bottom to top 

      do jk = 1,klev-1
         ikp = klev+1-jk                       
         ikx = ikp-1
         zreflect = 1._JPRB / (1._JPRB -prupd(ikp) * prefd(ikx))
         prup(ikx) = pref(ikx) + (ptrad(ikx) * &
                   & ((ptra(ikx) - pdbt(ikx)) * prupd(ikp) + &
                   &  pdbt(ikx) * prup(ikp))) * zreflect
         prupd(ikx) = prefd(ikx) + ptrad(ikx) * ptrad(ikx) * &
                      & prupd(ikp) * zreflect
      enddo
    
! Upper boundary conditions

      ztdn(1) = 1._JPRB
      prdnd(1) = 0._JPRB
      ztdn(2) = ptra(1)
      prdnd(2) = prefd(1)

! Pass from top to bottom

      do jk = 2,klev
         ikp = jk+1
         zreflect = 1._JPRB / (1._JPRB - prefd(jk) * prdnd(jk))
         ztdn(ikp) = ptdbt(jk) * ptra(jk) + &
                    & (ptrad(jk) * ((ztdn(jk) - ptdbt(jk)) + &
                    & ptdbt(jk) * pref(jk) * prdnd(jk))) * zreflect
         prdnd(ikp) = prefd(jk) + ptrad(jk) * ptrad(jk) * &
                      & prdnd(jk) * zreflect
      enddo
    
! Up and down-welling fluxes at levels

      do jk = 1,klev+1
         zreflect = 1._JPRB / (1._JPRB - prdnd(jk) * prupd(jk))
         pfu(jk,kw) = (ptdbt(jk) * prup(jk) + &
                      & (ztdn(jk) - ptdbt(jk)) * prupd(jk)) * zreflect
         pfd(jk,kw) = ptdbt(jk) + (ztdn(jk) - ptdbt(jk)+ &
                      & ptdbt(jk) * prup(jk) * prdnd(jk)) * zreflect
      enddo
IF (LHOOK) CALL DR_HOOK('rrtmg_sw_vrtqdr',1,ZHOOK_HANDLE)
      end subroutine vrtqdr_sw

      end module rrtmg_sw_vrtqdr
