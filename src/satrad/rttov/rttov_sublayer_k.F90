!
   SUBROUTINE RTTOV_SUBLAYER_K(z1,z1_k,z2,z2_k,z3,z3_k,x1,x1_k,x2,x2_k, &
                       w1,w1_k,w2,w2_k,errorstatus)
!     
!-----------------------------------------------------------------------
!     Description:
!
!     Adjoint of TL code (by A. Niels Bormann) for the segment of the 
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
!                                      = (f(y1)+f(y2))/2*abs(y2-y1)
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
!     and tested by Y.J. Rochon with contributions from L. Garand,
!     D.S. Turner, and S. Polavarapu of the Atmospheric Science and
!     Technology Directorate, Environment Canada (EC).
!
!     Copyright 2006, Environment Canada, All Rights Reserved.
!
!     Please send any improvements to any one of the above authors
!     at firstname.lastname@ec.gc.ca (e.g yves.rochon@ec.gc.ca) and provide
!     appropriate aknowledgement through referencing to the authors or
!     the corresponding journal article (see above).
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
!     z3.......................Additional boundary completing the
!                              the definition of output domain full layer
!     x1.......................Upper boundary of input domain layer (x1<x2)
!     x2.......................Lower boundary from input domain layer
!     w1_k.....................K of weight assigned to variable at upper input level
!     w2_k.....................K of weight assigned to variable at lower input level
!
!
!     Output
!     z1_k.....................K of z1
!     z2_k.................... K of z1
!     z3_k.....................K of z3
!     x1_k.....................K of x1
!     x2_k.....................K of x2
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
!     Related calling routine: RTTOV_LAYERAVG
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
!                          (f(y1)+f(y2))/2*abs(y2-y1)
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
! --- Subroutine arguments
!                              
      REAL(Kind=jprb), INTENT(in)    :: z1,z2,z3
      REAL(Kind=jprb), INTENT(inout) :: z1_k,z2_k,z3_k
      REAL(Kind=jprb), INTENT(in)    :: x1,x2
      REAL(Kind=jprb), INTENT(inout) :: x1_k,x2_k
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(inout)   :: w1_k,w2_k
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code

!INTF

#include "rttov_errorreport.h"
!     
! --- Local scalars and arrays
!               
      REAL(Kind=jprb)    :: y1,y2,d,w10,w20,dz,dz_k,dx,dy,dzd,dzd_k
      REAL(Kind=jprb)    :: y1_k,y2_k, dx_k, d_k, dy_k,dxd , dxd_k
      REAL(Kind=jprb)    :: w10_k, w20_k
      INTEGER(Kind=jpim) :: ibot,itop
      Character (len=80) :: errMessage
      Character (len=17) :: NameOfRoutine = 'rttov_sublayer_k'
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! --- Identify and set upper and lower boundaries of
!     integration/averaging layers (y1 and y2)
!
!     IF (LHOOK) CALL DR_HOOK('RTTOV_SUBLAYER_K',0_jpim,ZHOOK_HANDLE)
      itop=0
      ibot=0

      if (z1.lt.z3) then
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
! --- Set weights for forward interpolator and linear model contribution to TLM
!

      dy=y2-y1
      dz=z1-z2

      w1=y1
      w2=dy

      if (dz == 0.0_JPRB) then
!         write(6,*) 'RTTOV_SUBLAYER: ERROR: dz is <=0. dz = ',dz
!         write(6,*) 'z1,z2,z3 = ',z1,z2,z3
!         write(6,*) 'x1,x2    = ',x1,x2
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "Sublayer error: dz is zero" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        Return
      else
         dzd=1.0_JPRB/dz
      endif

      w10=(z1-y1)*dzd*dy
      w20=(z1-y2)*dzd*dy

      dx=(x2-x1)
      if (dx == 0.0_JPRB) then
!         write(6,*) 'RTTOV_SUBLAYER: ERROR: dx is <=0. dx = ',dx
!         write(6,*) 'z1,z2,z3 = ',z1,z2,z3
!         write(6,*) 'x1,x2    = ',x1,x2
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "Sublayer error: dz is zero" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        Return
      else
         dxd=1.0_JPRB/dx
      endif
!
      d=(x2-z2)*dxd
      if (z1.lt.z3.and.ibot.eq.0) then
         w1=w10+w20*d
         w2=w20*(1.0_JPRB-d)
      else if (z1.gt.z3.and.itop.eq.0) then
         w2=w20+w10*(1.0_JPRB-d)
         w1=w10*d
      else
         w1=w10
         w2=w20
      end if

! K part

      if (z1.lt.z3.and.ibot.eq.0) then
         w20_k = (1.0_JPRB-d) * w2_k
         d_k   = -w20         * w2_k

         w10_k =              w1_k
         w20_k = w20_k + d * w1_k
         d_k   = d_k + w20 * w1_k
      else if (z1.gt.z3.and.itop.eq.0) then
         w10_k = d   * w1_k
         d_k   = w10 * w1_k

         w20_k =                         w2_k 
         w10_k = w10_k + (1.0_JPRB-d) * w2_k
         d_k   = d_k            - w10 * w2_k
      else
         w10_k = w1_k
         w20_k = w2_k
         d_k   = 0.0_JPRB
      end if
      w1_k = 0.0_JPRB
      w2_k = 0.0_JPRB

      x2_k  = x2_k + dxd * d_k
      z2_k  = z2_k - dxd * d_k
      dxd_k = (x2-z2)     * d_k

      dx_k = - dxd**2 * dxd_k  

      x2_k = x2_k + dx_k
      x1_k = x1_k - dx_k

      z1_k  = z1_k + dzd*dy * w20_k
      y2_k  = - dzd*dy       * w20_k
      dzd_k = (z1-y2)*dy     * w20_k
      dy_k  = (z1-y2)*dzd    * w20_k

      z1_k  = z1_k + dzd*dy      * w10_k
      y1_k  = - dzd*dy            * w10_k
      dzd_k = dzd_k + (z1-y1)*dy * w10_k
      dy_k  = dy_k + (z1-y1)*dzd * w10_k

      w10_k = 0.0_JPRB
      w20_k = 0.0_JPRB

      dz_k  = - 1.*dzd**2 * dzd_k
      dzd_k = 0.0_JPRB

      z1_k = z1_k + dz_k
      z2_k = z2_k - dz_k
      dz_k = 0.0_JPRB
  
      y2_k = y2_k + dy_k
      y1_k = y1_k - dy_k
      dy_k = 0.0_JPRB

      if (z1.lt.z3) then
         if (x2.lt.z2) then
            x2_k = x2_k + y2_k
         else
            z2_k = z2_k + y2_k
         endif
         if (x1.gt.z1) then
            x1_k = x1_k + y1_k 
         else
            z1_k = z1_k + y1_k
         endif
      else
         if (x2.lt.z1) then
            x2_k = x2_k + y2_k
         else
            z1_k = z1_k + y2_k 
         endif
         if (x1.gt.z2) then
            x1_k = x1_k + y1_k
         else
            z2_k = z2_k + y1_k
         endif
      endif

!
!     IF (LHOOK) CALL DR_HOOK('RTTOV_SUBLAYER_K',1_jpim,ZHOOK_HANDLE)
!
   END SUBROUTINE RTTOV_SUBLAYER_K
