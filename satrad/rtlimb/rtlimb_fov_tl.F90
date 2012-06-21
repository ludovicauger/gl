!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_fov_tl(               &
                         errorstatus,   &
                         nftan,         &
                         ntan,          &
                         coef,          &
                         zftan,         &
                         zftan_tl,      &
                         ztan,          &
                         ztan_tl,       &
                         radcl,         &
                         radcl_tl,      &
                         lradcl_fov,    &
                         radcl_fov_tl)
  !
  ! Description:
  ! TL routine to perform field of view convolution. Convolves the
  ! radiances given in radcl with the FOV function specified in the
  ! coef structure. It assumes an coef%mfov-th order fit of the radiances 
  ! against tangent height (zftan) of the pencil beams, and a linear
  ! behaviour of the FOV function between tabulated points.
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      Jan 2004  Original - Niels Bormann
  !--------------------------------------------------------------

  Use rtlimb_const, Only :     &
        errorstatus_success,   &
        errorstatus_fatal

  Use rtlimb_types, Only :     &
        rtlimb_coef

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

#include "rtlimb_errorreport.h"
 
  ! Arguments:
  Integer(Kind=jpim), Intent(out) :: errorstatus
  Integer(Kind=jpim), Intent(in)  :: nftan ! Number of fixed tngt levs used
  Integer(Kind=jpim), Intent(in)  :: ntan  ! Number of conv. tangent levels
  Type(rtlimb_coef),  Intent(in)  :: coef           ! RT coef info.
  Real(Kind=jprb),    Intent(in)  :: zftan(nftan)   ! Height prof. (low->high)
  Real(Kind=jprb),    Intent(in)  :: zftan_tl(nftan)!
  Real(Kind=jprb),    Intent(in)  :: ztan(ntan)     ! Height profile for FOV
  Real(Kind=jprb),    Intent(in)  :: ztan_tl(ntan)  ! 
  Real(Kind=jprb),    Intent(in)  :: radcl(nftan)   ! Radiance profile
  Real(Kind=jprb),    Intent(in)  :: radcl_tl(nftan)! 
  Logical,            Intent(in)  :: lradcl_fov(ntan)    ! Convolved radiances required?
  Real(Kind=jprb),    Intent(out) :: radcl_fov_tl(ntan)  ! Convolved radiances

  ! Local variables
  Integer(Kind=jpim) :: i, j, itan, n
  Integer(Kind=jpim) :: jlow(1)
  Integer(Kind=jpim) :: jstart(1), jend(1)
  Real(Kind=jprb)    :: fa(coef%nfov - 1)     ! Slope of linear FOV
  Real(Kind=jprb)    :: fb(coef%nfov - 1)     ! Intercept of linear FOV (rel.z)
  Real(Kind=jprb)    :: fb_tl(coef%nfov - 1)    ! 
  Real(Kind=jprb)    :: fzt(coef%nfov)          ! z relative to tan.z
  Real(Kind=jprb)    :: fzt_tl(coef%nfov)       ! 
  Real(Kind=jprb)    :: fit(nftan-1,0:coef%mfov)    ! Fitting coefficients
  Real(Kind=jprb)    :: fit_tl(nftan-1,0:coef%mfov) ! 
  Real(Kind=jprb)    :: aa(coef%mfov, coef%mfov)    ! Auxiliary matrix
  Real(Kind=jprb)    :: aa_tl(coef%mfov, coef%mfov) ! 
  Real(Kind=jprb)    :: zz(nftan,coef%mfov)         ! Auxiliary matrix
  Real(Kind=jprb)    :: zz_tl(nftan,coef%mfov)      ! 
  
  Real(Kind=jprb)    :: det_aa          ! Determinant of aa
  Real(Kind=jprb)    :: det_aa_tl       ! 
  Real(Kind=jprb)    :: zmax, zmin      ! z boundaries of integration interval
  Real(Kind=jprb)    :: zmax_tl, zmin_tl! 

  Real(Kind=jprb)    :: aa_zftan(nftan,coef%mfov, coef%mfov) ! Store aa
  Real(Kind=jprb)    :: det_aa_zftan(nftan)  ! Store det_aa 
  
  Character (len=80) :: errMessage
  Character (len=13) :: NameOfRoutine = 'rtlimb_fov_tl'

  Real(Kind=jprb)    :: zhook_handle

!--------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_FOV_TL',0,zhook_handle)

  errorstatus = errorstatus_success

  fa    = coef%fov_a

!--------------------------------------------------------
! 1  Calculate fitting coefficients 
!    Coefficients are calculated local, polynomial in z, with chosen order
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
          aa   (:,j) =   zz   (i:i+1,j) - zz   (i-1,j)
        End Do
        aa_zftan(i,:,:) = aa

        fit(i,1) = (  ( radcl(i+1) - radcl(i-1) ) * aa(1,2)  &
                    - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )&
                 / (  aa(2,1) * aa(1,2) - aa(1,1) * aa(2,2) )
        fit(i,2) = ( radcl(i) - radcl(i-1) - fit(i,1) * aa(1,1) ) / aa(1,2) 
        fit(i,0) = radcl(i-1) - SUM(fit(i,1:2)*zz(i-1,:))
      End Do
      fit(1,:)      = fit(2,:)
    Case(3)
      zz(:,1) = zftan
      zz(:,2) = zz(:,1)*zftan
      zz(:,3) = zz(:,2)*zftan
      Do i = 2, nftan-2
        Do j = 1, 3
          aa(:,j)    = zz(i:i+2,j)    - zz(i-1,j)
        End Do
        aa_zftan(i,:,:) = aa

        det_aa =    aa(1,3) * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )     &
                  + aa(1,2) * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )     &
                  + aa(1,1) * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) ) 

        det_aa_zftan(i) = det_aa

        fit(i,3) = (   ( radcl(i) - radcl(i-1) )   &
                         * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )    &
                     + ( radcl(i+1) - radcl(i-1) ) &
                         * ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )    &
                     + ( radcl(i+2) - radcl(i-1) ) &
                         * ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) ) )  &
                  / det_aa

        fit(i,2) = (   ( radcl(i) - radcl(i-1) )   &
                         * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )    &
                     + ( radcl(i+1) - radcl(i-1) ) &
                         * ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )    &
                     + ( radcl(i+2) - radcl(i-1) ) &
                         * ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) ) )  &
                  / det_aa

        fit(i,1) =  (   ( radcl(i) - radcl(i-1) )  &
                         * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )    &
                     + ( radcl(i+1) - radcl(i-1) ) &
                         * ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )    &
                     + ( radcl(i+2) - radcl(i-1) ) &
                         * ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) ) )  &
                    / det_aa

        fit(i,0)    = radcl(i-1)    - SUM(fit(i,1:3)*zz(i-1,:))
      End Do
      
      fit(1,:)      = fit(2,:)
      fit(nftan-1,:) = fit(nftan-2,:)
    Case Default
      errorstatus = errorstatus_fatal
      errMessage = "unimplemented order of FOV convolution"
      Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      If (lhook) Call dr_hook('RTLIMB_FOV_TL',1,zhook_handle)
      Return
  End Select

! Tangent linear part
!---------------------

!--------------------------------------------------------
! 1  Calculate fitting coefficients 
!    Coefficients are calculated local, polynomial in z, with chosen order
!--------------------------------------------------------

  Select Case (coef%mfov)
    Case(1) 
      fit_tl(:,1) =    (radcl_tl(2:nftan) - radcl_tl(1:nftan-1))        &
                        / (zftan(2:nftan) - zftan(1:nftan-1))           &
                     - (radcl(2:nftan) - radcl(1:nftan-1))              &
                        / (zftan(2:nftan) - zftan(1:nftan-1))**2        &
                        * (zftan_tl(2:nftan) - zftan_tl(1:nftan-1)) 
      fit_tl(:,0) = radcl_tl(1:nftan-1) - zftan_tl(1:nftan-1)*fit(:,1)  &
                  - zftan(1:nftan-1)*fit_tl(:,1) 
    Case(2)
      zz_tl(:,1) = zftan_tl(:)
      zz_tl(:,2) = 2 * zftan * zftan_tl(:)
      Do i = 2, nftan - 1

        aa(:,:) = aa_zftan(i,:,:)

        Do j = 1, 2
          aa_tl(:,j) =   zz_tl(i:i+1,j) - zz_tl(i-1,j)
        End Do
      
        fit_tl(i,1) = (   ( radcl_tl(i+1) - radcl_tl(i-1) ) * aa(1,2)     &
                        + ( radcl(i+1)    - radcl(i-1) )    * aa_tl(1,2)  &
                        - ( radcl_tl(i  ) - radcl_tl(i-1) ) * aa(2,2)     &
                        - ( radcl(i  )     - radcl(i-1) )   * aa_tl(2,2) )&
                      / (  aa(2,1) * aa(1,2) - aa(1,1) * aa(2,2) )        &
             - 2._jprb*     (  ( radcl(i+1) - radcl(i-1) ) * aa(1,2)           &
                        - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )         &
                       / (  aa(2,1) * aa(1,2) - aa(1,1) * aa(2,2) )**2    &
                       * (  aa_tl(2,1) * aa(1,2) + aa(2,1) * aa_tl(1,2)   &
                          - aa_tl(1,1) * aa(2,2) - aa(1,1) * aa_tl(2,2))
        fit_tl(i,2) = ( radcl_tl(i) - radcl_tl(i-1)                       &
                        - fit_tl(i,1) * aa(1,1) - fit(i,1) * aa_tl(1,1) ) &
                       / aa(1,2)                                          &
                - 2._jprb* ( radcl(i) - radcl(i-1) - fit(i,1) * aa(1,1) )      &
                       / aa(1,2)**2 * aa_tl(1,2)
        fit_tl(i,0) = radcl_tl(i-1) - SUM(fit_tl(i,1:2)*zz(i-1,:))        &
                                    - SUM(fit(i,1:2)*zz_tl(i-1,:))
      End Do
      fit_tl(1,:) = fit_tl(2,:)
    Case(3)
      zz_tl(:,1) = zftan_tl(:)
      zz_tl(:,2) = 2._jprb*zftan*zftan_tl(:)
      zz_tl(:,3) = 3._jprb*zz(:,2)*zftan_tl(:)

      Do i = 2, nftan-2

        aa(:,:) = aa_zftan(i,:,:)

        Do j = 1, 3
          aa_tl(:,j) = zz_tl(i:i+2,j) - zz_tl(i-1,j)
        End Do

        det_aa = det_aa_zftan(i)

        det_aa_tl = aa_tl(1,3) * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )   &
                  + aa_tl(1,2) * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )   &
                  + aa_tl(1,1) * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )   &
                  + aa_tl(2,1) * ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )   &
                  + aa_tl(2,2) * ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )   &
                  + aa_tl(2,3) * ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )   &
                  + aa_tl(3,1) * ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) )   &
                  + aa_tl(3,2) * ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) )   &
                  + aa_tl(3,3) * ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) )

        fit_tl(i,3) = &
           (   radcl_tl(i-1) * ( aa(2,1) * aa(3,2) - aa(2,2) * aa(3,1)       &
                               + aa(1,2) * aa(3,1) - aa(1,1) * aa(3,2)       &
                               + aa(1,1) * aa(2,2) - aa(1,2) * aa(2,1) )     &
             + radcl_tl(i)   * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )     &
             + radcl_tl(i+1) * ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )     &
             + radcl_tl(i+2) * ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) )     &
             + aa_tl(1,1) * (  ( radcl(i+1) - radcl(i-1) ) * aa(3,2)         &
                             - ( radcl(i+2) - radcl(i-1) ) * aa(2,2) )       &
             + aa_tl(1,2) * (  ( radcl(i+2) - radcl(i-1) ) * aa(2,1)         &
                             - ( radcl(i+1) - radcl(i-1) ) * aa(3,1) )       &
             + aa_tl(2,1) * (  ( radcl(i+2) - radcl(i-1) ) * aa(1,2)         &
                             - ( radcl(i) - radcl(i-1) )   * aa(3,2) )       &
             + aa_tl(2,2) * (  ( radcl(i) - radcl(i-1) )   * aa(3,1)         &
                             - ( radcl(i+2) - radcl(i-1) ) * aa(1,1) )       &
             + aa_tl(3,1) * (  ( radcl(i) - radcl(i-1) )   * aa(2,2)         &
                             - ( radcl(i+1) - radcl(i-1) ) * aa(1,2) )       &
             + aa_tl(3,2) * (  ( radcl(i+1) - radcl(i-1) ) * aa(1,1)         &
                             - ( radcl(i) - radcl(i-1) )   * aa(2,1) )       &
            ) / det_aa                                                       &
           -   det_aa_tl  * (                                                &
                       ( radcl(i) - radcl(i-1) )                             &
                         * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )         &
                     + ( radcl(i+1) - radcl(i-1) )                           &
                         * ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )         &
                     + ( radcl(i+2) - radcl(i-1) )                           &
                         * ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) )         &
                  ) / ( det_aa * det_aa)

        fit_tl(i,2) =  &
           (   radcl_tl(i-1) * ( aa(2,3) * aa(3,1) - aa(2,1) * aa(3,3)       &
                               + aa(1,1) * aa(3,3) - aa(1,3) * aa(3,1)       &
                               + aa(1,3) * aa(2,1) - aa(1,1) * aa(2,3) )     &
             + radcl_tl(i)   * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )     &
             + radcl_tl(i+1) * ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )     &
             + radcl_tl(i+2) * ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) )     &
             + aa_tl(1,1) * (  ( radcl(i+2) - radcl(i-1) ) * aa(2,3)         &
                             - ( radcl(i+1) - radcl(i-1) ) * aa(3,3) )       &
             + aa_tl(1,3) * (  ( radcl(i+1) - radcl(i-1) ) * aa(3,1)         &
                             - ( radcl(i+2) - radcl(i-1) ) * aa(2,1) )       &
             + aa_tl(2,1) * (  ( radcl(i) - radcl(i-1) )   * aa(3,3)         &
                             - ( radcl(i+2) - radcl(i-1) ) * aa(1,3) )       &
             + aa_tl(2,3) * (  ( radcl(i+2) - radcl(i-1) ) * aa(1,1)         &
                             - ( radcl(i) - radcl(i-1) )   * aa(3,1) )       &
             + aa_tl(3,1) * (  ( radcl(i+1) - radcl(i-1) ) * aa(1,3)         &
                             - ( radcl(i) - radcl(i-1) )   * aa(2,3) )       &
             + aa_tl(3,3) * (  ( radcl(i) - radcl(i-1) )   * aa(2,1)         &
                             - ( radcl(i+1) - radcl(i-1) ) * aa(1,1) )       &
           ) / det_aa                                                        &
           -   det_aa_tl  * (                                                &
                       ( radcl(i) - radcl(i-1) )                             &
                         * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )         &
                     + ( radcl(i+1) - radcl(i-1) )                           &
                         * ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )         &
                     + ( radcl(i+2) - radcl(i-1) )                           &
                         * ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) )         &
                  ) / ( det_aa * det_aa)

        fit_tl(i,1) =   &
           (   radcl_tl(i-1) * ( aa(2,2) * aa(3,3) - aa(2,3) * aa(3,2)       &
                               + aa(1,3) * aa(3,2) - aa(1,2) * aa(3,3)       &
                               + aa(1,2) * aa(2,3) - aa(1,3) * aa(2,2) )     &
             + radcl_tl(i)   * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )     &
             + radcl_tl(i+1) * ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )     &
             + radcl_tl(i+2) * ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) )     &
             + aa_tl(1,2) * (  ( radcl(i+1) - radcl(i-1) ) * aa(3,3)         &
                             - ( radcl(i+2) - radcl(i-1) ) * aa(2,3) )       &
             + aa_tl(1,3) * (  ( radcl(i+2) - radcl(i-1) ) * aa(2,2)         &
                             - ( radcl(i+1) - radcl(i-1) ) * aa(3,2) )       &
             + aa_tl(2,2) * (  ( radcl(i+2) - radcl(i-1) ) * aa(1,3)         &
                             - ( radcl(i) - radcl(i-1) )   * aa(3,3) )       &
             + aa_tl(2,3) * (  ( radcl(i) - radcl(i-1) )   * aa(3,2)         &
                             - ( radcl(i+2) - radcl(i-1) ) * aa(1,2) )       &
             + aa_tl(3,2) * (  ( radcl(i) - radcl(i-1) )   * aa(2,3)         &
                             - ( radcl(i+1) - radcl(i-1) ) * aa(1,3) )       &
             + aa_tl(3,3) * (  ( radcl(i+1) - radcl(i-1) ) * aa(1,2)         &
                             - ( radcl(i) - radcl(i-1) )   * aa(2,2) )       &
           ) / det_aa                                                        &
           -   det_aa_tl  * (                                                &
                       ( radcl(i) - radcl(i-1) )                             &
                         * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )         &
                     + ( radcl(i+1) - radcl(i-1) )                           &
                         * ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )         &
                     + ( radcl(i+2) - radcl(i-1) )                           &
                         * ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) )         &
                 ) / ( det_aa * det_aa) 

        fit_tl(i,0) = radcl_tl(i-1) - Sum(fit_tl(i,1:3)*zz(i-1,:))           &
                                    - Sum(fit(i,1:3)*zz_tl(i-1,:))
      End Do
      
      fit_tl(1,:)      = fit_tl(2,:)
      fit_tl(nftan-1,:) = fit_tl(nftan-2,:)
    Case Default
      errorstatus = errorstatus_fatal
      errMessage = "unimplemented order of FOV convolution"
      Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      If (lhook) Call dr_hook('RTLIMB_FOV_TL',1,zhook_handle)
      Return
  End Select

!--------------------------------------------------------
! 2 Loop through chosen tangent heights and calculate
!--------------------------------------------------------

  Do itan = 1, ntan

    If ( lradcl_fov(itan) ) Then
      radcl_fov_tl(itan) = 0.0_jprb
    Else
      Cycle
    End If

    fzt(:)    = ztan(itan)+coef%fov_z(:)    ! FOV points on z-axis
    fzt_tl(:) = ztan_tl(itan)               ! FOV points on z-axis

    fb(:) = coef%fov_y(1:coef%nfov-1) - fzt(1:coef%nfov-1)*fa ! Intercepts of FOV(z) for 3 parts
    fb_tl(:) = - fzt_tl(1:coef%nfov-1)*fa(:) 

    If ( Any(zftan<fzt(1)) )Then
      jlow    = Maxloc(zftan, MASK=zftan<fzt(1))
      jlow(1) = Min(jlow(1)+coef%mfov/2, Size(fit, Dim=1))
    Else
      jlow (1)= Min(1+coef%mfov/2, Size(fit, Dim=1))
    End If

    Do i=1, coef%nfov-1              ! Loop through FOV tabulation intervals

      If ( zftan(1) >= fzt(i) ) Then ! If fzt(i) outside zftan then extrapolate
        If ( fzt(i+1) < zftan(1) ) Then
          zmax    = fzt(i+1)
          zmax_tl = fzt_tl(i+1)
        Else
          zmax    = zftan(1)
          zmax_tl = zftan_tl(1)
        End If

        radcl_fov_tl(itan) = radcl_fov_tl(itan) &
            + fb_tl(i)*fit(1,0)     *(zmax - fzt(i))                        &
            + fit_tl(1,0) * fb(i)   *(zmax - fzt(i))                        &
            + (zmax_tl - fzt_tl(i)) * fb(i)   *fit(1,0)                     &
            + fit_tl(1,coef%mfov)*fa(i)/(coef%mfov+2)                       &
                * (zmax**(coef%mfov+2) - fzt(i)**(coef%mfov+2))             &
            + (zmax_tl*zmax**(coef%mfov+1)-fzt_tl(i)*fzt(i)**(coef%mfov+1)) &
                * fa(i)*fit(1,coef%mfov) 

        Do n = 2, coef%mfov+1

          radcl_fov_tl(itan) = radcl_fov_tl(itan)                             &
               + (fit_tl(1,n-2)*fa(i)+fb_tl(i)*fit(1,n-1)+fit_tl(1,n-1)*fb(i))&
                  / n * (zmax**n - fzt(i)**n)                                 &
               + (fa(i)*fit(1,n-2)+fb(i)*fit(1,n-1))                          &
                  * (zmax_tl*zmax**(n-1) - fzt_tl(i)*fzt(i)**(n-1))

        End Do

      End If

      If ( Any(zftan<fzt(i)) )Then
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

        If ( fzt(i+1) < zftan(j+1)) Then
          zmax    = fzt(i+1)        ! Upper end of interval to integrate over
          zmax_tl = fzt_tl(i+1)       
        Else
          zmax    = zftan(j+1)
          zmax_tl = zftan_tl(j+1)
        End If

        If ( fzt(i) > zftan(j)) Then
          zmin    = fzt(i)            ! Lower end of interval to integrate over
          zmin_tl = fzt_tl(i)
        Else
          zmin    = zftan(j)
          zmin_tl = zftan_tl(j)
        End If

        ! Integrate using fit calculated above; limit influence from
        ! below by using coefficients from MAX(j,jlow(1)) 

        radcl_fov_tl(itan) = radcl_fov_tl(itan) &
            +   fb_tl(i)                 *fit(Max(j,jlow(1)),0)*(zmax - zmin)&
            + fit_tl(Max(j,jlow(1)),0)*fb(i) *(zmax - zmin)                  &
            + (zmax_tl - zmin_tl)         *fb(i)*fit(Max(j,jlow(1)),0)       &
            + fit_tl(Max(j,jlow(1)),coef%mfov) *fa(i)/(coef%mfov+2)          &
                * (zmax**(coef%mfov+2) - zmin**(coef%mfov+2))                &
            + (zmax_tl*zmax**(coef%mfov+1) - zmin_tl*zmin**(coef%mfov+1))    &
                * fa(i)*fit(Max(j,jlow(1)),coef%mfov) 
              
        Do n = 2, coef%mfov+1

            radcl_fov_tl(itan) = radcl_fov_tl(itan)                           &
              + (  fit_tl(Max(j,jlow(1)),n-2)*fa(i)                           &
                 + fb_tl(i)*fit(Max(j,jlow(1)),n-1)                           &
                 + fb(i)*fit_tl(Max(j,jlow(1)),n-1) )                         &
                 / n*(zmax**n - zmin**n)                                      &
              + (zmax_tl*zmax**(n-1) - zmin_tl*zmin**(n-1))                   &
                 * (  fa(i)*fit(Max(j,jlow(1)),n-2)                           &
                    + fb(i)*fit(Max(j,jlow(1)),n-1) ) 

        End Do
      End Do
    End Do

    radcl_fov_tl(itan) = radcl_fov_tl(itan) / coef%fov_int
  End Do

  If (lhook) Call dr_hook('RTLIMB_FOV_TL',1,zhook_handle)

Return

End Subroutine rtlimb_fov_tl
