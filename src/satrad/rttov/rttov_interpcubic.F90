Subroutine rttov_interpcubic (&
    & coef_scatt,        &! in
    & tab,               &! in
    & itemp,             &! in
    & iwc,               &! in
    & temp,              &! in
    & wc,                &! in
    & val)                ! out 

  ! Description:
  ! interface to Numerical Recipes for cubic interpolation
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  ! Chevallier, F., and P. Bauer, 2003:
  ! Model rain and clouds over oceans:
  ! comparison with SSM/I observations.
  ! Mon. Wea. Rev., 131, 1240-1255.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2002   Initial version (P. Bauer, E. Moreau)
  !  1.1       05/2003   RTTOV-7.3 compatible (F. Chevallier)
  !  1.2       07/2003   E. Moreau
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
      & rttov_scatt_coef     
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Type(rttov_scatt_coef),   Intent(in)                 :: coef_scatt   ! RTTOV_SCATT Coefficients
  Real(Kind=jprb),          Intent(in), Dimension(2,4) :: tab          ! part of the mie-tables [2x4]
    		                                                       ! = mie-tab(itemp:itemp+1,ilwc-1:ilwc+2)
  Integer(Kind=jpim),       Intent( in)                :: itemp, iwc  
  Real(Kind=jprb),          Intent( in)                :: temp, wc     ! coord. of the interp. variable.
  Real(Kind=jprb),          Intent(out)                :: val          ! interpolate  value

  !local
  Real(Kind=jprb), Dimension(4)   :: x, y, coef
  Real(Kind=jprb)                 :: xx, t
  Integer(Kind=jpim)              :: i
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !# linear interpolation w.r.t temperature
  IF (LHOOK) CALL DR_HOOK('RTTOV_INTERPCUBIC',0,ZHOOK_HANDLE)
  do i = 1, 4
     t = (temp - real(itemp))
     y(i) = (1._JPRB - t) * tab(1,i) + t * tab(2,i)
  enddo
    
  x(1) = 10._JPRB**( (real(iwc-2+1)+coef_scatt % offset_water)/coef_scatt % scale_water)
  do i = 2, 4
     x(i) = x(i-1) * coef_scatt % from_scale_water
  enddo

  !# cubic interpolation w.r.t  water content
  call polcoe(x, y, 4, coef)

  !# interpolate value
  xx = 10._JPRB**( (wc + coef_scatt % offset_water)/coef_scatt % scale_water )
  val = coef(1) + coef(2) * xx + coef(3) * xx**2._JPRB + coef(4) * xx**3._JPRB

  IF (LHOOK) CALL DR_HOOK('RTTOV_INTERPCUBIC',1,ZHOOK_HANDLE)
End subroutine rttov_interpcubic

!----------------------------------------------------------------------------------------------------!
SUBROUTINE polcoe(x,y,n,cof)
  Use parkind1, Only : jpim     ,jprb
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None
  Integer(Kind=jpim) :: n,NMAX
  Real(Kind=jprb) :: cof(n),x(n),y(n)
  PARAMETER (NMAX=15)
  Integer(Kind=jpim) :: i,j,k
  Real(Kind=jprb) :: b,ff,phi,s(NMAX)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('POLCOE',0,ZHOOK_HANDLE)

  do  i=1,n
     s(i)=0._JPRB
     cof(i)=0._JPRB
  enddo
  s(n)=-x(1)
  do i=2,n
     do j=n+1-i,n-1
        s(j)=s(j)-x(i)*s(j+1)
     enddo
     s(n)=s(n)-x(i)
  enddo
  do j=1,n
     phi=n
     do k=n-1,1,-1
        phi=k*s(k+1)+x(j)*phi
     enddo
     ff=y(j)/phi
     b=1._JPRB
     do k=n,1,-1
        cof(k)=cof(k)+b*ff
        b=s(k)+x(j)*b
     enddo
  enddo

  IF (LHOOK) CALL DR_HOOK('POLCOE',1,ZHOOK_HANDLE)

END SUBROUTINE polcoe
!  (C) Copr. 1986-92 Numerical Recipes Software
!----------------------------------------------------------------------------------------------------!
