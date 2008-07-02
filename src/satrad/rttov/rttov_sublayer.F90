!
   SUBROUTINE RTTOV_SUBLAYER(z1,z2,z3,x1,x2, &
                       w1,w2,errorstatus)
!
!-----------------------------------------------------------------------
!     
!     Description:
!
!     Determine weight coefficient contributions w1 and w2 to assign
!     to input domain (e.g. NWP model) variables at x1 and x2. Weights 
!     are determined from integration over the intersecting segment (y1,y2) 
!     of the ranges (x1,x2) for the input domain and (z1,z2) for the 
!     output domain. Integrals are approximated via the trapezoidal rule:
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
!     4         01/2008     Removal of parts related to the calc of
!                           gradient contributions from sensitivity
!                           to changes in the vertical coordinate.
!                           This is now done in other routines.
!                           (Alan Geer and Neils Bormann, ECMWF)
!     5         02/2008     Updating of header and comments segments and 
!                           removal of unused declared variables. 
!                           Addition of expanded code version
!                           in comment section (item 4) which describes
!                           code used (in condensed form).
!                           (Y.J. Rochon, EC)
!
!     Arguments: (reflects changes under item 4 above)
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
!
!     Output
!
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
!     weighting function w with w(z1)= 0 and w(z2)= 1.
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
!     4) Detailled description of steps reflected in the condensed
!     representation used as code in this routine. 
! 
!     The lines beginning with !! denote the code in uncondensed form.
!
!     Given y1,y2,dy,dz,dzd,dxd, 
!
!     i) First determine averaging/interpolation weights w(y1) and w(y2) of 
!
!                      f = w(y1)*t(y1)+w(y2)*t(y2)
!                        = wy1*t(y1)+wy2*t(y2)
!
!     for averaging/interpolation from t(y1) and t(y2) using the following
!     steps.
! 
!     Weights are obtained by linear interpolation of the linear
!     weighting function w with w(z1)=wgt1 and w(z2)=wgt2.
!
!!      dzd=dzd*(wgt2-wgt1)
!!      wx1=wgt1+(y1-z1)*dzd
!!      wx2=wx1+(y2-y1)*dzd    !  wx2=wgt1+(y2-z1)*dzd
!
!!      dy=y2-y1
!!      wy1=dy*wx1
!!      wy2=dy*wx2
!
!     ii) Determine w1 and w2 of f=w1*t(x1)+w2*t(x2). 
!
!     The w1 and w2 above are determined by expanding t(y1) and t(y2)
!     in f = w(y1)*t(y1)+w(y2)*t(y2) as linear functions of t(x1)=t1 
!     and t(x2)=t2.
! 
!           t(y1) = t1+(y1-x1)*(t2-t1)/(x2-x1) = t1+(y1-x1)*dxd*(t2-t1)
!           t(y2) = t2+(y2-x2)*(t2-t1)/(x2-x1) = t2+(y2-x2)*dxd*(t2-t1)
!
!     Therefore,
!
!           f = wy1*[t1+(y1-x1)*dxd*(t2-t1)]
!              +wy2*[t2+(y2-x2)*dxd*(t2-t1)]
!
!             = t1*[wy1-wy1*(y1-x1)*dxd-wy2*(y2-x2)*dxd]
!              +t2*[wy1*(y1-x1)*dxd+wy2+wy2*(y2-x2)*dxd]
!
!
!     Aside: w1+w2 = wy1+wy2 = 2 * w[(y2+y1)/2]
! 
!!      dxy1=y1-x1
!!      d1=dxy1*dxd
!
!!      dxy2=y2-x2
!!      d2=dxy2*dxd
!
!!      w1=wy1*(1.0-d1)-wy2*d2
!!      w2=wy1+wy2-w1         ! w2=wy1*d1+wy2*(1.0+d2)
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
      REAL(Kind=jprb), INTENT(in)    :: z1,z2,z3,x1,x2
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code

!INTF

!!!!#include "rttov_errorreport.interface"
!     
! --- Local scalars and arrays
!               
      REAL(Kind=jprb)    :: y1,y2,d,w10,w20,dz,dx,dy,dzd,dxd,dzddy
      INTEGER(Kind=jpim) :: ibot,itop
      Character (len=80) :: errMessage
      Character (len=16) :: NameOfRoutine = 'rttov_sublayer'
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! --- Identify and set upper and lower boundaries of
!     integration/averaging layers (y1 and y2)
!
!     IF (LHOOK) CALL DR_HOOK('RTTOV_SUBLAYER',0_JPIM,ZHOOK_HANDLE)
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
! --- Set weights for forward interpolator
!
      dy=y2-y1
      dz=z1-z2

!!$      if (dz == 0.0_JPRB) then
!!$         write(6,*)  'RTTOV_SUBLAYER: ERROR: dz is <=0. dz = ',dz
!!$         write(6,*)  'z1,z2,z3 = ',z1,z2,z3
!!$         write(6,*)   'x1,x2    = ',x1,x2
!!$         errorstatus = errorstatus_fatal
!!$         Write( errMessage, '( "Sublayer error: dz is zero" )' )
!!$         Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
!!$         Return
!!$      else
         dzd=1.0_JPRB/dz
!!$      endif
      dzddy=dzd*dy
      w10=(z1-y1)*dzddy
      w20=(z1-y2)*dzddy
      dx=(x2-x1)
!!$      if (dx == 0.0_JPRB) then
!!$         write(6,*) 'RTTOV_SUBLAYER: ERROR: dx is <=0. dx = ',dx
!!$         write(6,*) 'z1,z2,z3 = ',z1,z2,z3
!!$         write(6,*) 'x1,x2    = ',x1,x2
!!$         errorstatus = errorstatus_fatal
!!$         Write( errMessage, '( "Sublayer error: dx is zero" )' )
!!$         Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
!!$         Return
!!$      else
         dxd=1.0_JPRB/dx
!!$      endif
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
!
!     IF (LHOOK) CALL DR_HOOK('RTTOV_SUBLAYER',1_JPIM,ZHOOK_HANDLE)
!
   END SUBROUTINE RTTOV_SUBLAYER
