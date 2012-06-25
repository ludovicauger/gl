!
   SUBROUTINE RTTOV_SUBLAYER_AD( &
        &   z1, &          ! in
        &   z1_ad, &       ! inout
        &   z2, &          ! in
        &   z2_ad, &       ! inout
        &   x1, &          ! in
        &   x1_ad, &       ! inout
        &   x2, &          ! in
        &   x2_ad, &       ! inout
        &   w1, &          ! out
        &   w1_ad, &       ! inout
        &   w2, &          ! out
        &   w2_ad, &       ! inout
        &   errorstatus &  ! inout
        &   )
!
!-----------------------------------------------------------------------
!     
!     Description:
!
!     Adjoint of TL code (by Niels Bormann) for the segment of the 
!     piecewise weighted averaging interpolator described in the next 
!     paragraph.
!
!     The module RTTOV_SUBLAYER determines weight coefficient contributions 
!     w1 and w2 to assign to input domain (e.g. NWP model) variables at 
!     x1 and x2. Weights are determined from integration over the 
!     intersecting segment (y1,y2) of the ranges (x1,x2) for the input 
!     domain and (z1,z2) for the output domain. Integrals are approximated 
!     via the trapezoidal rule:
!
!         integral of f(x)=w(x)*t(x) from y1 to y2
!
!                                      = (f(y1)+f(y2))/2*(y2-y1)
!                                      = w(y1)*t(y1)+w(y2)*t(y2)
!                                      = w1*t(x1)+w2*t(x2)
!                                      = w1*t1+w2*t2
!
!     This is synonomous to having an integrand linear in x.
!
!     Method:
!     - Piecewise weighted interpolation in ln(P).
!     - Journal reference:
!       Rochon, Y.J., L. Garand, D.S. Turner, and S. Polavarapu.
!       Q. J. of the Royal Met. Soc., vol 133, 1547-1558, 2007. 
!       (www.interscience.wiley.com) DOI:10.1002/qj.117
!       
!     History:
!
!     The original version of this routine (sublayer.f90) was developed
!     and tested by Yves J. Rochon with contributions from L. Garand,
!     D.S. Turner, and S. Polavarapu of the Atmospheric Science and
!     Technology Directorate, Environment Canada (EC).
!
!     Copyright 2006, Environment Canada, All Rights Reserved.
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
!     4         01/2008     Adjoint version for TL of input/output 
!                           levels (lgradp option), Niels Bormann
!     5         02/2008     Updating of header and comments segments.
!                           (Y.J. Rochon, EC)
!     6         04/2008     Commenting out of tests for zero values
!                           done for speed optimisation (lines preceeded
!                           by !!$). (D. Salmond and M. Hamrud, ECMWF)
!
!     Arguments: (reflects changes under item 4 above)
!
!
!     Input
!
!     z1.......................Outer boundary of output domain half-layer
!                              (above or below z2)
!     z2.......................Inner boundary of output domain half-layer
!                              (position of reference output domain level)
!     z3.......................Calling routine only - here use z2
!
!     x1.......................Upper boundary of input domain layer (x1<x2)
!     x2.......................Lower boundary from input domain layer
!     w1_ad....................AD of weight assigned to variable at upper input level
!     w2_ad....................AD of weight assigned to variable at lower input level
!
!
!     Output
!     z1_ad....................AD of z1
!     z2_ad................... AD of z1
!     x1_ad....................AD of x1
!     x2_ad....................AD of x2
!     w1.......................Weight assigned to variable at upper input level
!     w2.......................Weight assigned to variable at lower input level
!
!     Other
!
!     y1......................Upper boundary of integral range (y1<y2)
!     y2......................Lower boundary of integral range
!     errorstatus.............Returns error status to allow soft failure
!                              
!     External functions and subroutines: None
!
!     Related calling routine: RTTOV_LAYERAVG_AD
!     
!     Assumptions:
!     
!     1) x1<x2
!
!     2) The ranges (z1,z2) and (x1,x2) overlap. The overlap region
!     will be identified as (y1,y2) with y1<y2.
!
!     Comments: (related to above description section)
!
!     1) w(y1) and w(y2) are obtained by linear interpolation of the linear
!     weighting function w with w(z1)=0 and w(z2)= 1.
!                                      
!     2) The w1 and w2 above are determined by expanding t(y1) and t(y2)
!     as linear functions of t(x1)=t1 and t(x2)=t2.
!
!     3) The factor of 1/2 in
!
!                          (f(y1)+f(y2))/2*(y2-y1)
!                           = w(y1)*t(y1)+w(y2)*t(y2)
!
!     is omitted as normalization is performed in the calling routine
!     RTTOV_LAYERAVG.
!
!     4) See RTTOV_SUBLAYER for a detailled description of steps reflected 
!     in the condensed representation of the integration.
!
!--------------------------------------------------------------------
!       
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  

      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      IMPLICIT NONE
!     
!     --- Subroutine arguments ---------------------
!                              
      REAL(Kind=jprb), INTENT(in)    :: z1,z2
      REAL(Kind=jprb), INTENT(inout) :: z1_ad,z2_ad
      REAL(Kind=jprb), INTENT(in)    :: x1,x2
      REAL(Kind=jprb), INTENT(inout) :: x1_ad,x2_ad
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(inout)   :: w1_ad,w2_ad
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code

!INTF

!     
!     --- Local scalars and arrays -----------------
!               
      REAL(Kind=jprb)    :: y1,y2,d,w10,w20,dz,dz_ad,dx,dy,dzd,dzd_ad
      REAL(Kind=jprb)    :: y1_ad,y2_ad, dx_ad, d_ad, dy_ad,dxd , dxd_ad
      REAL(Kind=jprb)    :: w10_ad, w20_ad
      INTEGER(Kind=jpim) :: ibot,itop
      Character (len=80) :: errMessage
      Character (len=17) :: NameOfRoutine = 'rttov_sublayer_ad'
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!     -------------------------------------------------
!     1. Identify and set upper and lower boundaries of
!        integration/averaging layers (y1 and y2)
!     -------------------------------------------------
!
!     IF (LHOOK) CALL DR_HOOK('RTTOV_SUBLAYER_AD',0_jpim,ZHOOK_HANDLE)
      itop=0
      ibot=0
      if (z1.lt.z2) then
         y1=z1
         if (x1.gt.z1) then
            y1=x1
            itop=1
         endif
         y2=z2
         if (x2.lt.z2) then
            y2=x2
            ibot=1
         endif
      else
         y1=z2
         if (x1.gt.z2) then
            y1=x1
            itop=1
         endif
         y2=z1
         if (x2.lt.z1) then
            y2=x2
            ibot=1
         endif
      endif
!
!     ----------------------------------------------------------
!     2. Set weights for linear interpolator contribution to TLM
!     ----------------------------------------------------------
!
      dy=y2-y1
      dz=z1-z2

      w1=y1
      w2=dy

! Thickness of output layers all non-zero - divisor dz is positive 
      dzd=1.0_JPRB/dz

      w10=(z1-y1)*dzd*dy
      w20=(z1-y2)*dzd*dy

      dx=(x2-x1)

! Thickness of input layers all non-zero - divisor dx is positive 
      dxd=1.0_JPRB/dx
      d=(x2-z2)*dxd

      if (z1.lt.z2.and.ibot.eq.0) then
         w1=w10+w20*d
         w2=w20*(1.0_JPRB-d)
      else if (z1.gt.z2.and.itop.eq.0) then
         w2=w20+w10*(1.0_JPRB-d)
         w1=w10*d
      else
         w1=w10
         w2=w20
      end if
!
!     ------------------------------------------------------
!     3. AD Part (for linearized contribution to non-linear 
!                 interpolator component)
!     ------------------------------------------------------
!
      if (z1.lt.z2.and.ibot.eq.0) then
         w20_ad = (1.0_JPRB-d) * w2_ad
         d_ad   = -w20         * w2_ad

         w10_ad =              w1_ad
         w20_ad = w20_ad + d * w1_ad
         d_ad   = d_ad + w20 * w1_ad
      else if (z1.gt.z2.and.itop.eq.0) then
         w10_ad = d   * w1_ad
         d_ad   = w10 * w1_ad

         w20_ad =                         w2_ad
         w10_ad = w10_ad + (1.0_JPRB-d) * w2_ad
         d_ad   = d_ad            - w10 * w2_ad
      else
         w10_ad = w1_ad
         w20_ad = w2_ad
         d_ad   = 0.0_JPRB
      end if
      w1_ad = 0.0_JPRB
      w2_ad = 0.0_JPRB

      x2_ad  = x2_ad + dxd * d_ad
      z2_ad  = z2_ad - dxd * d_ad
      dxd_ad = (x2-z2)     * d_ad

      dx_ad = - dxd**2 * dxd_ad  

      x2_ad = x2_ad + dx_ad
      x1_ad = x1_ad - dx_ad

      z1_ad  = z1_ad + dzd*dy * w20_ad
      y2_ad  = - dzd*dy       * w20_ad
      dzd_ad = (z1-y2)*dy     * w20_ad
      dy_ad  = (z1-y2)*dzd    * w20_ad

      z1_ad  = z1_ad + dzd*dy      * w10_ad
      y1_ad  = - dzd*dy            * w10_ad
      dzd_ad = dzd_ad + (z1-y1)*dy * w10_ad
      dy_ad  = dy_ad + (z1-y1)*dzd * w10_ad

      w10_ad = 0.0_JPRB
      w20_ad = 0.0_JPRB

      dz_ad  = - 1.*dzd**2 * dzd_ad
      dzd_ad = 0.0_JPRB

      z1_ad = z1_ad + dz_ad
      z2_ad = z2_ad - dz_ad
      dz_ad = 0.0_JPRB
  
      y2_ad = y2_ad + dy_ad
      y1_ad = y1_ad - dy_ad
      dy_ad = 0.0_JPRB

      if (z1.lt.z2) then
         if (x2.lt.z2) then
            x2_ad = x2_ad + y2_ad
         else
            z2_ad = z2_ad + y2_ad
         endif
         if (x1.gt.z1) then
            x1_ad = x1_ad + y1_ad 
         else
            z1_ad = z1_ad + y1_ad
         endif
      else
         if (x2.lt.z1) then
            x2_ad = x2_ad + y2_ad
         else
            z1_ad = z1_ad + y2_ad 
         endif
         if (x1.gt.z2) then
            x1_ad = x1_ad + y1_ad
         else
            z2_ad = z2_ad + y1_ad
         endif
      endif

!
!     IF (LHOOK) CALL DR_HOOK('RTTOV_SUBLAYER_AD',1_jpim,ZHOOK_HANDLE)
!
   END SUBROUTINE RTTOV_SUBLAYER_AD
