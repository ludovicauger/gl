!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_fov(             &
                      errorstatus, &
                      nftan,       &
                      ntan,        &
                      coef,        &
                      zftan,       &
                      ztan,        &
                      radcl,       &
                      lradcl_fov,  &
                      radcl_fov) 
  !
  ! Description:
  ! Subroutine to perform field of view convolution. Convolves the
  ! radiances given in radcl with the FOV function specified in the
  ! coef structure. It assumes an coef%mfov-th order fit of the radiances 
  ! against tangent height (zftan) of the pencil beams, and a linear
  ! behaviour of the FOV function between tabulated points.
  ! As the FOV tabulation points and the zftan points do not
  ! necessarily coincide, the routine loops through the FOV
  ! intervals, and the integrates whatever zftan intervals
  ! fall within the interval considered.  
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      Jan 2004  Original - Niels Bormann
  !--------------------------------------------------------------

  Use rtlimb_const, Only :    &
        errorstatus_success,  &
        errorstatus_fatal

  Use rtlimb_types, Only :    &
        rtlimb_coef

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None
 
#include "rtlimb_errorreport.h"

  Integer(Kind=jpim), Intent(out) :: errorstatus
  Integer(Kind=jpim), Intent(in)  :: nftan ! Number of fixed tngt levs used
  Integer(Kind=jpim), Intent(in)  :: ntan  ! Number of conv. tangent levels
  Type(rtlimb_coef),  Intent(in)  :: coef        ! RTTOV coef info.
  Real(Kind=jprb),    Intent(in)  :: zftan(nftan)! Height prof. fix (low->high)
  Real(Kind=jprb),    Intent(in)  :: ztan (ntan)  ! Height profile for FOV
  Real(Kind=jprb),    Intent(in)  :: radcl(nftan) ! Radiance profile
  Logical,            Intent(in)  :: lradcl_fov(ntan)! Convolved radiances required?
  Real(Kind=jprb),    Intent(out) :: radcl_fov(ntan)  ! Convolved radiances

! Variables
  Integer(Kind=jpim) :: i, j, itan, n
  Integer(Kind=jpim) :: jlow(1)
  Integer(Kind=jpim) :: jstart(1), jend(1)
  Real(Kind=jprb)    :: fa(coef%nfov - 1)     ! Slope of linear FOV
  Real(Kind=jprb)    :: fb(coef%nfov - 1)     ! Intercept of linear FOV (rel.z)
  Real(Kind=jprb)    :: fzt(coef%nfov)          ! z relative to tan.z
  Real(Kind=jprb)    :: fit(nftan-1,0:coef%mfov)! Fitting coefficients
  Real(Kind=jprb)    :: aa(coef%mfov, coef%mfov)! Auxiliary matrix
  Real(Kind=jprb)    :: zz(nftan,coef%mfov)     ! Auxiliary matrix

  Real(Kind=jprb)    :: det_aa       ! Determinant of aa
  Real(Kind=jprb)    :: zmax, zmin   ! z boundaries of integration interval

  Character (len=80) :: errMessage
  Character (len=12) :: NameOfRoutine = 'rtlimb_fov'

  Real(Kind=jprb)    :: zhook_handle

!--------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_FOV',0,zhook_handle)

  errorstatus = errorstatus_success

  fa    = coef%fov_a

!--------------------------------------------------------
! 1  Calculate fitting coefficients 
!    Coefficients are calculated local, polynomial in z, with order coef%mfov
!    Coefficients are per layer, using the following boundary points,
!    relative to the i-th layer (shown in the first column) for each order:
!               1       2       3
!                       -       -
!     -         -       -       -
!     -         -       -       -
!                               -
!--------------------------------------------------------

  Select Case (coef%mfov)
    Case(1) 
      fit(:,1) =    (radcl(2:nftan) - radcl(1:nftan-1))   &
                  / (zftan(2:nftan) - zftan(1:nftan-1))
      fit(:,0) = radcl(1:nftan-1) - zftan(1:nftan-1)*fit(:,1)
    Case(2)
      zz(:,1) = zftan
      zz(:,2) = zz(:,1)*zftan 
      Do i = 2, nftan - 1
        Do j = 1, 2
          aa(:,j) =   zz   (i:i+1,j) - zz   (i-1,j)
        End Do
        
        fit(i,1) = (  ( radcl(i+1) - radcl(i-1) ) * aa(1,2)  &
                    - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )&
                 / (  aa(2,1) * aa(1,2) - aa(1,1) * aa(2,2) )
        fit(i,2) = ( radcl(i) - radcl(i-1) - fit(i,1) * aa(1,1) ) / aa(1,2) 
        fit(i,0) = radcl(i-1) - SUM(fit(i,1:2)*zz(i-1,:))
      End Do
      fit(1,:) = fit(2,:)
    Case(3)
      zz(:,1) = zftan
      zz(:,2) = zz(:,1)*zftan
      zz(:,3) = zz(:,2)*zftan

      Do i = 2, nftan-2
        Do j = 1, 3
          aa(:,j) = zz(i:i+2,j) - zz(i-1,j)
        End Do

        det_aa =    aa(1,3) * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )     &
                  + aa(1,2) * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )     &
                  + aa(1,1) * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) ) 

        fit(i,3) = (   ( radcl(i) - radcl(i-1) ) &
                         * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )    &
                     + ( radcl(i+1) - radcl(i-1) ) &
                         * ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )    &
                     + ( radcl(i+2) - radcl(i-1) ) &
                         * ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) ) )  &
                  / det_aa

        fit(i,2) = (   ( radcl(i) - radcl(i-1) ) &
                         * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )    &
                     + ( radcl(i+1) - radcl(i-1) ) &
                         * ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )    &
                     + ( radcl(i+2) - radcl(i-1) ) &
                         * ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) ) )  &
                  / det_aa

        fit(i,1) =  (   ( radcl(i) - radcl(i-1) ) &
                         * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )    &
                     + ( radcl(i+1) - radcl(i-1) ) &
                         * ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )    &
                       + ( radcl(i+2) - radcl(i-1) ) &
                         * ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) ) )  &
                  / det_aa

        fit(i,0) = radcl(i-1) - Sum(fit(i,1:3)*zz(i-1,:))

      End Do
    
      fit(1,:)      = fit(2,:)
      fit(nftan-1,:) = fit(nftan-2,:)
    Case Default
      errorstatus = errorstatus_fatal
      errMessage = "unimplemented order of FOV convolution"
      Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      If (lhook) Call dr_hook('RTLIMB_FOV',1,zhook_handle)
      Return
  End Select

!--------------------------------------------------------
! 2 Loop through chosen tangent heights and calculate
!--------------------------------------------------------

  Do itan = 1, ntan
    If ( lradcl_fov(itan) ) Then
      radcl_fov(itan) = 0.0_jprb
    Else
      Cycle
    End If
    fzt = ztan(itan)+coef%fov_z         ! FOV tabulation points on z-axis

    fb = &                              ! Intercepts of FOV(z) for linear shape
         coef%fov_y(1:coef%nfov-1) - fzt(1:coef%nfov-1)*fa 

    ! Limit the lowest j used in the calculations to within FOV
    If ( Any(zftan(:) < fzt(1)) )Then
      jlow = Maxloc(zftan, MASK=zftan<fzt(1))
      jlow(1) = Min(jlow(1)+coef%mfov/2, Size(fit, Dim=1))
    Else
      jlow(1) = Min(1+coef%mfov/2, Size(fit, Dim=1))
    End If

    !--------------------------------------
    ! Loop through FOV tabulation intervals, 
    ! i points to lower boundary of FOV tabulation
    !--------------------------------------
    Do i=1, coef%nfov-1              
      If ( zftan(1) >= fzt(i) ) Then ! If fzt(i) outside zftan then extrapolate
        zmax = Min(fzt(i+1),zftan(1))
        radcl_fov(itan) = radcl_fov(itan) + fb(i)*fit(1,0)*(zmax - fzt(i))    &
                + fa(i)*fit(1,coef%mfov)/(coef%mfov+2)*(zmax**(coef%mfov+2)   &
                - fzt(i)**(coef%mfov+2))         
        Do n = 2, coef%mfov+1
          radcl_fov(itan) = radcl_fov(itan) &
                + (fa(i)*fit(1,n-2)+fb(i)*fit(1,n-1))/n*(zmax**n - fzt(i)**n)
        End Do
      End If

      ! Work out the fzt intervals which fall within the current FOV interval
      If ( Any(zftan(:) < fzt(i)) )Then
        jstart    = Maxloc(zftan, Mask=zftan<fzt(i))
      Else
        jstart(1) = 1
      End If
      If ( Any(zftan>=fzt(i+1)) )Then
        jend    = Minloc(zftan, Mask=zftan>=fzt(i+1)) - 1
      Else
        jend(1) = nftan-1
      End If

      Do j = jstart(1), jend(1)
        zmax = Min(fzt(i+1),zftan(j+1))! Upper end of interv. to integr. over
        zmin = Max(fzt(i),zftan(j))   ! Lower end of interval to integrate over
      ! Integrate from zmin to zmax, using fit calculated above; 
      ! limit influence from below by using coefficients from MAX(j,jlow(1)) 
        radcl_fov(itan) = radcl_fov(itan)                &
          + fb(i)*fit(Max(j,jlow(1)),0)*(zmax - zmin)    &
          + fa(i)*fit(Max(j,jlow(1)),coef%mfov)          &
            /(coef%mfov+2)*(zmax**(coef%mfov+2)          &
          - zmin**(coef%mfov+2))
        Do n = 2, coef%mfov+1
          radcl_fov(itan) = radcl_fov(itan)              &
                + ( fa(i)*fit(Max(j,jlow(1)),n-2)        &
                   +fb(i)*fit(Max(j,jlow(1)),n-1) )/n*(zmax**n - zmin**n)
        End Do
      End Do
    End Do

    ! Finally, scale by integral over FOV
    radcl_fov(itan) = radcl_fov(itan) / coef%fov_int
  End Do

  If (lhook) Call dr_hook('RTLIMB_FOV',1,zhook_handle)

  Return

End Subroutine rtlimb_fov
