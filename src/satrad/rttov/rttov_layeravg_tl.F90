SUBROUTINE RTTOV_LAYERAVG_TL( &
    &   PX1,PX1_TL,PX2,PX2_TL,KN1,KN2, & ! in
    &   PZ,PZ_TL,kstart,kend, &          ! out
    &   errorstatus &                    ! inout
    &   )
!
!-----------------------------------------------------------------------
!
!     Description:
!     
!     Tangent linear code (by Niels Bormann) for the piecewise 
!     weighted averaging interpolator described in the next
!     paragraph.
!
!     The module RTTOV_LAYERAVG determines profile interpolation
!     weights by considering integrations over of series of
!     segments [PX1(KI-1),PX1(KI+1)] using  piecewise linear
!     weighting having weights of zero at  KI-1 and KI+1 and
!     max weight at KI. KI ranges from 1 to KN1.
!
!     Method:
!     - Piecewise weighted interpolation in ln(P).
!     - Journal reference:
!       Rochon, Y.J., L. Garand, D.S. Turner, and S. Polavarapu.
!       Jacobian mapping between coordinate systems in data assimilation,
!       Q. J. of the Royal Met. Soc., vol 133, 1547-1558, 2007.
!       (www.interscience.wiley.com) DOI:10.1002/qj.117
!
!     History:
!
!     The original version of this routine (layeravg.f90) was developed 
!     and tested by Yves J. Rochon with contributions from L. Garand, 
!     D.S. Turner, and S. Polavarapu of the Atmospheric Science and 
!     Technology Directorate, Environment Canada (EC).
!
!     Copyright 2006, Environment Canada, All Rights Reserved.
!
!     The RTTOV-9 development team made significant improvements and 
!     changes to the code of the forward interpolator and TLM adjoint 
!     pair (i.e. the 'rttov_layeravg*' and 'rttov_sublayer*' routines). 
!     Contributors consist of Niels Bormann, Alan Geer, Deborah Salmond, 
!     Mats Hamrud, Roger Saunders, Peter Rayer, and Pascal Brunel.
!
!     Please provide appropriate acknowledgement through referencing 
!     of the corresponding journal article (see above), and of the 
!     RTTOV-9 Science and Validation Report (in preparation), available 
!     from the NWP SAF website at
!     http://www.metoffice.gov.uk/research/interproj/nwpsaf/rtm/rtm_rttov9.html
!
!     Version   Date        Comment
!     -------   ----        -------
!     1         10/2005     Original F77 code by Y.J. Rochon with
!                           contributions from S. Polavarapu. (EC)
!     2         10/2006     Adaptation for F90 and for improved consistency
!                           with RTTOV code format (Y.J. Rochon, EC).
!                           Argument names of original code were not changed.
!     ----------------------------------------------------------------------
!                           Application within RTTOV (for NWP SAF)
!
!     3         12/2006     Some restructuring. (Peter Rayer)
!     4         11/2007     Assuming extrapolation at constant amount, better
!                           deal with output layers intersecting the 
!                           highest or lowest input domain levels. 
!                           In the process, significantly changed the 
!                           preparation setup for calling rttov_sublayer.
!                           Added comments / tidied. See comment 2 below.
!                           (A. Geer, ECMWF) 
!     5         01/2008     Cleaning. Removal of variables and code
!                           related to calculation towards TL and AD
!                           contributions. (Niels Bormann)
!                           See comment 1 below.
!     6         02/2008     Updating of header section and 
!                           additions/modifications of comments. 
!                           (Y.J. Rochon, EC)
!     7         04/2008     Optimisations: (some done earlier)
!                           - Re-write to reduce number of IF tests
!                           - Inlining of SUBLAYER
!                           - KSTART & KEND to remove multiplies by zero
!                           - Levels loop over KN1 moved into this routine
!                           (D. Salmond and M. Hamrud, ECMWF)
!
!     Arguments:
!     
!     Input
!
!     PX1(KN1).................Levels of output domain (e.g. lnP; in increasing values)
!     PX2(KN2).................Levels of input domain (e.g. lnP; in increasing values)
!     PX1_TL(KN1)..............Perturbations on PX1
!     PX2_TL(KN2)..............Perturbations on PX2
!     KN1......................Dimension of PX1.
!     KN2......................Dimension of other arrays.
!
!     Output
!
!     PZ(KN2,KN1)..............Resultant accumulated weighting factors for
!                              interpolation from input to output domains.
!     PZ_TL(KN2,KN1)...........TL of PZ   
!     kstart(KN1)..............Start index for relevant PZ row array segment.
!     kend(KN1)................End index for relevant PZ row array segment.
!     Errorstatus..............Returns error status to allow a soft failure.
!
!     External functions and subroutines: RTTOV_SUBLAYER
!
!     Assumptions:
!
!     1) PX1(i)<PX1(i+1) & PX2(i)<PX2(i+1)
!
!     Comments:
!
!     1) The calculations related to the TL and AD contributions 
!     (and related arguments) were removed as this is now done 
!     using separate routines.
!         
!     2) The behaviour has been changed from the original Rochon code
!     in dealing with weighting integrals when extending outside the input 
!     level range. The input profile is now extrapolated at constant value.
!
!     The impact is of most practical significance for instruments where 
!     the weighting function peaks at or near the surface such as SSMI.
!
!     The new approach increases the weights of contribution from
!     the lowest and highest input domain levels for output
!     layers intersecting these input domain boundaries.
!     It consists of applying contant value extrapolation by 
!     introducing 'fake' layers. For the surface of the input domain, 
!     as example, this implies creating a virtual surface layer which 
!     extends to the lower boundary of the output domain layer which 
!     contains the input domain surface. This increases the
!     contributing weight of the surface which would be otherwise 
!     underestimated in the original code due to the interpolator 
!     actually doing piecewise weighted averaging.
!
!--------------------------------------------------------------------
!     
Use parkind1, Only : jpim     ,jprb
Use YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_const, Only :     &
 & errorstatus_fatal
!
IMPLICIT NONE
!     
! --- Subroutine arguments ---------------------
!
INTEGER(Kind=jpim), INTENT(in) :: KN1,KN2
REAL(Kind=jprb), INTENT(in)    :: PX1(KN1),PX1_TL(KN1)
REAL(Kind=jprb), INTENT(in)    :: PX2(KN2),PX2_TL(KN2)
REAL(Kind=jprb), INTENT(out) :: PZ(KN2,KN1),PZ_TL(KN2,KN1)
INTEGER(Kind=jpim), INTENT(out) :: kstart(KN1),kend(KN1)
INTEGER(Kind=jpim), INTENT(inout) :: errorstatus

!INTF

#include "rttov_sublayer_tl.h"

!                  
! --- Local scalars and arrays ----------------
!
INTEGER(Kind=jpim) :: J, KI, istartn, ipart, istartnp1,istart,iend
REAL(Kind=jprb)    :: Z1, Z2, Z3, ZW_THIS, ZW_NEXT, ZSUM, ZSUM_R
REAL(Kind=jprb)    :: Z1_tl, Z2_tl, Z3_tl, ZW_THIS_tl, ZW_NEXT_tl, ZSUM_tl, ZSUM_R_tl
REAL(Kind=jprb)    :: px2_this
REAL(Kind=jprb)    :: px2_next, zz(kn2)
REAL(Kind=jprb)    :: px2_this_tl
REAL(Kind=jprb)    :: px2_next_tl, zz_tl(kn2)
REAL(Kind=jprb)    :: y1,y2,d,w10,w20,dz12,dz32,dx,dy,dzd12,dzd32,dxd(kn2),dzddy
REAL(Kind=jprb)    :: y1_tl,y2_tl,d_tl,w10_tl,w20_tl,dz12_tl, &
 &                   dz32_tl,dx_tl,dy_tl,dzd12_tl,dzd32_tl,dxd_tl(kn2),dzddy_tl
INTEGER(Kind=jpim) :: ibot,itop

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------
! 1. Initialization
! -----------------

IF (LHOOK) CALL DR_HOOK('RTTOV_LAYERAVG_TL',0_JPIM,ZHOOK_HANDLE)

istartn=0

do j=1,kn2-1
  dx=(px2(j+1)-px2(j))
  dxd(j)=1.0_JPRB/dx
  dx_tl=(px2_tl(j+1)-px2_tl(j))
  dxd_tl(j)=-dx_tl/(dx**2)
enddo

! ----------------------------------------------  
! 2. Loop through output ('reference') levels
!    for linear interpolator contribution to TLM
! ----------------------------------------------

DO KI=1,KN1

  ! ----------------------------------------------------------
  ! 2.1 Set integration/averaging range boundaries and related 
  !     perturbations for output domain
  !     Ranges of integration are z1 to z3: (z1,z3) 
  ! ----------------------------------------------------------

  ! --- Central output level (ki) ----------------------
  z2=px1(ki)
  z2_tl=px1_tl(ki)

  ! --- Output level ki-1 (upper bound of weighting intergral) ---
  if (ki.eq.1) then 
    z1=2.0_JPRB*z2-px1(ki+1)
    z1_tl=2.0_JPRB*z2_tl-px1_tl(ki+1)
  else
    z1=px1(ki-1)
    z1_tl=px1_tl(ki-1)
  endif

  ! --- Output level ki+1 (lower bound of weighting integral) ---
  if (ki.eq.kn1) then
    z3=2.0_JPRB*z2-z1
    z3_tl=2.0_JPRB*z2_tl-z1_tl
  else   
    z3=px1(ki+1)
    z3_tl=px1_tl(ki+1)
  endif

  dz12=z1-z2
  dz32=z3-z2
  dzd12=1.0_JPRB/dz12
  dzd32=1.0_JPRB/dz32

  dz12_tl=z1_tl-z2_tl
  dz32_tl=z3_tl-z2_tl
  dzd12_tl=-dz12_tl/(dz12**2)
  dzd32_tl=-dz32_tl/(dz32**2)

  istart=kn2
  iend=1
  
  ! ----------------------------------------------------------------
  ! 2.2 Loop through input ('available') levels, starting initially
  !     from a fake layer 0, used for extrapolation beyond the upper
  !     bound of the input levels.
  ! ----------------------------------------------------------------

  if(istartn==0)then
    zz(1)=0.0_JPRB
    zz_tl(1)=0.0_JPRB
    j=0

    ! ----------------------------------------------------------------
    ! 2.2.1 Loop through upper and lower integral for fake extra level
    !       above highest input level = extrapolation
    !       of input variable at constant values.
    ! ----------------------------------------------------------------

    if (px2(j+1) .gt. z1 ) then 

      ! --- Input layer is involved in upper integral (ki-1 to ki) ---

      call rttov_sublayer_tl(z1, z1_tl, &
       & z2, z2_tl, &
       & z1, z1_tl, px2(j+1), px2_tl(j+1), &
       & zw_this, zw_this_tl, zw_next, zw_next_tl, errorstatus)

      ! --- Add weight contributions from the
      !     fake layer to the top input layer. ---------------------

      zz( 1  ) = zz( 1  ) + zw_this
      zz( j+1) = zz( j+1) + zw_next
      zz_tl( 1  ) = zz_tl( 1  ) + zw_this_tl
      zz_tl( j+1) = zz_tl( j+1) + zw_next_tl

      istart = 1
    endif
    if ( px2(j+1) .ge. z2 ) then

      ! --- Input layer is involved in lower integral (ki to ki+1) ---

      call rttov_sublayer_tl(z3, z3_tl, z2, z2_tl,&
       & z1, z1_tl, px2(j+1), px2_tl(j+1), &
       & zw_this, zw_this_tl, zw_next, zw_next_tl, errorstatus)

      ! --- Add weight contributions from the
      !     fake layer to the top input layer. ---------------------

      zz( 1  ) = zz( 1  ) + zw_this
      zz( j+1) = zz( j+1) + zw_next
      zz_tl( 1  ) = zz_tl( 1  ) + zw_this_tl
      zz_tl( j+1) = zz_tl( j+1) + zw_next_tl

      istart = 1
    endif
    istartnp1=1
  else
    istartnp1=istartn
    zz(istartnp1)=0.0_JPRB
    zz_tl(istartnp1)=0.0_JPRB
  endif

  ! --------------------------------------------------------
  ! 2.2.2 Loop through upper and lower integral accumulating
  !       weight contributions.
  ! --------------------------------------------------------

  do j=istartnp1,kn2-1
    zz(j+1)=0.0_JPRB
    zz_tl(j+1)=0.0_JPRB
    if ( px2(j) .lt. z3 ) then

      if ( (px2(j) .le. z2) .and. (px2(j+1) .gt. z1) ) then 

        ! --- Input layer is involved in upper integral (ki-1 to ki) ---

        ! --- Following code from rttov_sublayer_tl inlined for optimisation --
        !
        !     call rttov_sublayer_tl(z1, z1_tl, z2,  z2_tl, &
        !           & px2(j), px2_tl(j), px2(j+1), px2_tl(j+1), &
        !           & zw_this, zw_this_tl, zw_next, zw_next_tl, errorstatus)

        if (px2(j).gt.z1) then
          y1=px2(j)
          y1_tl=px2_tl(j)
        else
          y1=z1
          y1_tl=z1_tl
        endif
        if (px2(j+1).lt.z2) then
          y2=px2(j+1)
          y2_tl=px2_tl(j+1)
          ibot=1
        else
          y2=z2
          y2_tl=z2_tl
          ibot=0
        endif

        ! --- Set weight contributions ----------------------

        dy=y2-y1
        dzddy=dzd12*dy
        w10=(z1-y1)*dzddy
        w20=(z1-y2)*dzddy
        dy_tl=y2_tl-y1_tl
        dzddy_tl=dzd12*dy_tl+dzd12_tl*dy
        w10_tl=(z1-y1)*dzddy_tl+(z1_tl-y1_tl)*dzddy
        w20_tl=(z1-y2)*dzddy_tl+(z1_tl-y2_tl)*dzddy

        if (ibot.eq.0) then
          d=(px2(j+1)-z2)*dxd(j)
          zw_this=w10+w20*d
          zw_next=w20*(1.0_JPRB-d)
          d_tl=(px2(j+1)-z2)*dxd_tl(j)+(px2_tl(j+1)-z2_tl)*dxd(j)
          zw_this_tl=w10_tl+w20*d_tl+w20_tl*d
          zw_next_tl=-w20*d_tl+w20_tl*(1.0_JPRB-d)
        else
          zw_this=w10
          zw_next=w20
          zw_this_tl=w10_tl
          zw_next_tl=w20_tl
        end if

        ! --- End of inlined rttov_sublayer_tl -------------

        ! --- Add weight contributions ----------------------

        zz(j) = zz(j) + zw_this
        zz(j+1) = zz(j+1) + zw_next
        zz_tl(j) = zz_tl(j) + zw_this_tl
        zz_tl(j+1) = zz_tl(j+1) + zw_next_tl

        istart = min(j,istart)
        iend   = j+1

      endif

      if ( (px2(j+1) .ge. z2) ) then

        ! --- Input layer is involved in lower integral (ki to ki+1) ---
          
        ! --- Following code from rttov_sublayer_tl inlined for optimisation --
        !
        !     call rttov_sublayer_tl(z3, z3_tl, z2, z2_tl,&
        !        & px2(j), px2_tl(j), px2(j+1), px2_tl(j+1), & 
        !        & zw_this, zw_this_tl, zw_next, zw_next_tl, errorstatus)

        if (px2(j).gt.z2) then
          y1=px2(j)
          y1_tl=px2_tl(j)
          itop=1
        else
          y1=z2
          y1_tl=z2_tl
          itop=0
        endif

        if (px2(j+1).lt.z3) then
          y2=px2(j+1)
          y2_tl=px2_tl(j+1)
        else
          y2=z3
          y2_tl=z3_tl
        endif

        ! --- Set weight contributions ----------------------

        dy=y2-y1
        dzddy=dzd32*dy
        w10=(z3-y1)*dzddy
        w20=(z3-y2)*dzddy

        dy_tl=y2_tl-y1_tl
        dzddy_tl=dzd32*dy_tl+dzd32_tl*dy
        w10_tl=(z3-y1)*dzddy_tl+(z3_tl-y1_tl)*dzddy
        w20_tl=(z3-y2)*dzddy_tl+(z3_tl-y2_tl)*dzddy

        if (itop.eq.0) then
          d=(px2(j+1)-z2)*dxd(j)
          zw_next=w20+w10*(1.0_JPRB-d)
          zw_this=w10*d
          d_tl=(px2(j+1)-z2)*dxd_tl(j)+(px2_tl(j+1)-z2_tl)*dxd(j)
          zw_next_tl=w20_tl-w10*d_tl+w10_tl*(1.0_JPRB-d)
          zw_this_tl=w10*d_tl+w10_tl*d
        else
          zw_this=w10
          zw_next=w20
          zw_this_tl=w10_tl
          zw_next_tl=w20_tl
        end if

        ! --- End of inlined rttov_sublayer_tl -------------
        
        ! --- Add weight contributions ----------------------

        zz( j) = zz( j) + zw_this
        zz( j+1) = zz( j+1) + zw_next
        zz_tl( j) = zz_tl( j) + zw_this_tl
        zz_tl( j+1) = zz_tl( j+1) + zw_next_tl

        if( j   < istart ) istart = j
        iend   = j+1

      endif
    else
      exit
    endif
  enddo

  j=kn2
  if ( (px2(j) .lt. z3) ) then
    
    ! ----------------------------------------------------------
    ! 2.2.3 Loop through upper and lower integral for fake extra
    !       level below lowest input level = extrapolation
    !       of input variable at constant value.
    ! ----------------------------------------------------------

    if ( (px2(j) .le. z2) ) then 

      ! --- Input layer is involved in upper integral (ki-1 to ki) ---

      call rttov_sublayer_tl(z1, z1_tl, z2, z2_tl, &
       & px2(j), px2_tl(j), z3, z3_tl, &
       & zw_this, zw_this_tl, zw_next, zw_next_tl, errorstatus)

      ! --- Add weight contributions from the
      !     fake layer to the bottom input layer. ----------------

      zz( j    ) = zz( j    ) + zw_this
      zz( kn2) = zz( kn2) + zw_next
      zz_tl( j    ) = zz_tl( j    ) + zw_this_tl
      zz_tl( kn2) = zz_tl( kn2) + zw_next_tl

      iend   = kn2

    endif
    if ( (px2(j) .lt. z3) ) then

      ! --- Input layer is involved in lower integral (ki to ki+1) ---

      call rttov_sublayer_tl(z3, z3_tl, z2, z2_tl, &
       & px2(j), px2_tl(j), z3, z3_tl, &
       & zw_this, zw_this_tl, zw_next, zw_next_tl, errorstatus)

      ! --- Add weight contributions from the
      !     fake layer to the bottom input layer. ------------------

      zz( j    ) = zz( j    ) + zw_this
      zz( kn2) = zz( kn2) + zw_next
      zz_tl( j    ) = zz_tl( j    ) + zw_this_tl
      zz_tl( kn2) = zz_tl( kn2) + zw_next_tl

      iend   = kn2

    endif

  endif

  ! -------------------------------------------------------------
  ! 2.3 Normalize sum of weights to unity (instead of calculating
  !     and dividing by weighting denominator)
  ! -------------------------------------------------------------

  zsum=sum(zz(istart:iend))
  zsum_tl=sum(zz_tl(istart:iend))
  zsum_r=1.0_JPRB/zsum
  zsum_r_tl=-zsum_tl/(zsum*zsum)
  pz(istart:iend,ki)=zz(istart:iend)*zsum_r
  pz_tl(istart:iend,ki)=zz_tl(istart:iend)*zsum_r + zz(istart:iend)*zsum_r_tl

  ! --- Save time in the input layer loop by ignoring irrelevant layers ---

  if ( istart > 1 ) istartn=istart
  kstart(ki)=istart
  kend(ki)=iend

ENDDO
IF (LHOOK) CALL DR_HOOK('RTTOV_LAYERAVG_TL',1_JPIM,ZHOOK_HANDLE)
!
RETURN
!
END SUBROUTINE RTTOV_LAYERAVG_TL
