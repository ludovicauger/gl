!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_fov_ad(                 &
                         errorstatus,     &
                         nftan,           &
                         ntan,            &
                         coef,            &
                         zftan,           &
                         zftan_ad,        &
                         ztan,            &
                         ztan_ad,         &
                         radcl,           &
                         radcl_ad,        &
                         lradcl_fov,      &
                         radcl_fov_ad_in)
  !
  ! Description:
  ! AD routine to perform field of view convolution. Convolves the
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

  ! Arguments
  Integer(Kind=jpim), Intent(out)  :: errorstatus
  Integer(Kind=jpim), Intent(in)   :: nftan ! Number of fixed tngt levs used
  Integer(Kind=jpim), Intent(in)   :: ntan ! Number of conv. tangent levels
  Type(rtlimb_coef),  Intent(in)   :: coef        ! RT coef info.
  Real(Kind=jprb),    Intent(in)   :: zftan(nftan)! Height prof. (low->high)
  Real(Kind=jprb),    Intent(inout):: zftan_ad(nftan) ! 
  Real(Kind=jprb),    Intent(in)   :: ztan(ntan)      ! Height profile for FOV
  Real(Kind=jprb),    Intent(inout):: ztan_ad(ntan)   ! 
  Real(Kind=jprb),    Intent(in)   :: radcl(nftan)    ! Radiance profile
  Real(Kind=jprb),    Intent(inout):: radcl_ad(nftan) ! 
  Logical,            Intent(in)   :: lradcl_fov(ntan)! Convolved radiances required?
  Real(Kind=jprb),    Intent(in)   :: radcl_fov_ad_in(ntan)! Convolved radiances

  ! Local variables
  Integer(Kind=jpim) :: i, j, itan, n
  Integer(Kind=jpim) :: jlow(1)
  Integer(Kind=jpim) :: jstart(1), jend(1)

  Real(Kind=jprb)    :: fa(coef%nfov - 1)     ! Slope of linear FOV
  Real(Kind=jprb)    :: fb(coef%nfov - 1)     ! Intercept of linear FOV (rel.z)
  Real(Kind=jprb)    :: fb_ad(coef%nfov - 1)  ! 
  Real(Kind=jprb)    :: fzt(coef%nfov)      ! z relative to tan.z
  Real(Kind=jprb)    :: fzt_ad(coef%nfov)   !
  Real(Kind=jprb)    :: fit(nftan-1,0:coef%mfov)    ! Fitting coefficients
  Real(Kind=jprb)    :: fit_ad(nftan-1,0:coef%mfov) ! 
  Real(Kind=jprb)    :: aa(coef%mfov, coef%mfov)    ! Auxiliary matrix
  Real(Kind=jprb)    :: aa_ad(coef%mfov, coef%mfov) ! 
  Real(Kind=jprb)    :: zz (nftan,coef%mfov)        ! Auxiliary matrix
  Real(Kind=jprb)    :: zz_ad(nftan,coef%mfov)      ! 
  Real(Kind=jprb)    :: radcl_fov_ad(ntan)          ! Convolved radiances

  Real(Kind=jprb)    :: det_aa          ! Determinant of aa
  Real(Kind=jprb)    :: det_aa_ad       ! Determinant of aa
  Real(Kind=jprb)    :: zmax, zmin      ! z boundaries of integration interval
  Real(Kind=jprb)    :: zmax_ad, zmin_ad! z boundaries of integration interval

  Real(Kind=jprb)    :: aa_zftan(nftan,coef%mfov, coef%mfov) ! Store aa
  Real(Kind=jprb)    :: det_aa_zftan(nftan)  ! Store det_aa 
  
  Character (len=80) :: errMessage
  Character (len=13) :: NameOfRoutine = 'rtlimb_fov_ad'

  Real(Kind=jprb)    :: zhook_handle

!--------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_FOV_AD',0,zhook_handle)

  errorstatus = errorstatus_success

  fa = coef%fov_a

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
      If (lhook) Call dr_hook('RTLIMB_FOV_AD',1,zhook_handle)
      Return
  End Select

! Adjoint part
!---------------------

  fit_ad = 0.0_jprb

!--------------------------------------------------------
! AD.2 Loop through chosen tangent heights and calculate
!--------------------------------------------------------

  Do itan = ntan, 1, -1
    If ( .Not. lradcl_fov(itan) ) Cycle

    fb_ad = 0.0_jprb
    fzt_ad = 0.0_jprb
    aa_ad = 0.0_jprb
    zz_ad = 0.0_jprb
    det_aa_ad = 0.0_jprb
    zmax_ad = 0.0_jprb
    zmin_ad = 0.0_jprb

    fzt(:)    = ztan(itan)+coef%fov_z(:)            ! FOV points on z-axis
    fb(:) = coef%fov_y(1:coef%nfov-1) - fzt(1:coef%nfov-1)*fa ! Intercepts of FOV(z) for 3 parts

    radcl_fov_ad(itan) = radcl_fov_ad_in(itan) / coef%fov_int

    If ( Any(zftan<fzt(1)) ) Then
      jlow    = Maxloc(zftan, Mask = zftan<fzt(1))
      jlow(1) = Min(jlow(1)+coef%mfov/2, Size(fit, Dim=1))
    Else
      jlow(1) = Min(1+coef%mfov/2, Size(fit, Dim=1))
    End If

    Do i=coef%nfov-1, 1, -1          ! Loop through FOV tabulation intervals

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

      Do j = jend(1), jstart(1), -1

        If ( fzt(i+1) < zftan(j+1)) Then
          zmax    = fzt(i+1)        ! Upper end of interval to integrate over
        Else
          zmax    = zftan(j+1)
        End If

        If ( fzt(i) > zftan(j)) Then
          zmin    = fzt(i)            ! Lower end of interval to integrate over
        Else
          zmin    = zftan(j)
        End If

        ! Integrate using fit calculated above; limit influence from
        ! below by using coefficients from MAX(j,jlow(1)) 

        Do n = coef%mfov+1, 2, -1
            
            fit_ad(Max(j,jlow(1)),n-2) = fit_ad(Max(j,jlow(1)),n-2)          &
             &  + fa(i) / n*(zmax**n - zmin**n)       * radcl_fov_ad(itan)
            fb_ad(i) = fb_ad(i) + fit(Max(j,jlow(1)),n-1)                    &
             &          *(zmax**n - zmin**n)/n        * radcl_fov_ad(itan)
            fit_ad(Max(j,jlow(1)),n-1) = fit_ad(Max(j,jlow(1)),n-1)          &
             &  + fb(i)*(zmax**n - zmin**n)/n         * radcl_fov_ad(itan)
            zmax_ad = zmax_ad + zmax**(n-1)                                  &
             &  * ( fa(i)*fit(Max(j,jlow(1)),n-2)                            &
                  + fb(i)*fit(Max(j,jlow(1)),n-1))    * radcl_fov_ad(itan)
            zmin_ad = zmin_ad - zmin**(n-1)                                  &
             &  * ( fa(i)*fit(Max(j,jlow(1)),n-2)                            &
                  + fb(i)*fit(Max(j,jlow(1)),n-1)) &
             &                                        * radcl_fov_ad(itan)
        End Do

        fb_ad(i) = fb_ad(i) + fit(Max(j,jlow(1)),0)*(zmax - zmin)            &
             &                                        * radcl_fov_ad(itan)
        fit_ad(Max(j,jlow(1)),0) = fit_ad(Max(j,jlow(1)),0)                  &
             &   + fb(i) * (zmax - zmin)              * radcl_fov_ad(itan)
        zmax_ad = zmax_ad                                                    &
             &  + ( fb(i)*fit(Max(j,jlow(1)),0)                              &
             &    + zmax**(coef%mfov+1)                                      &
             &    * fa(i)*fit(Max(j,jlow(1)),coef%mfov))  &
             &                                        * radcl_fov_ad(itan)

        zmin_ad = zmin_ad                                                    &
             &  - ( fb(i)*fit(Max(j,jlow(1)),0)                              &
             &    + zmin**(coef%mfov+1) * fa(i)*fit(Max(j,jlow(1)),coef%mfov))&
             &                                        * radcl_fov_ad(itan)

        fit_ad(Max(j,jlow(1)),coef%mfov) = fit_ad(Max(j,jlow(1)),coef%mfov)   &
           & + fa(i)/(coef%mfov+2) * (zmax**(coef%mfov+2)-zmin**(coef%mfov+2))&
           &                                        * radcl_fov_ad(itan)

        If ( fzt(i) > zftan(j)) Then
          fzt_ad(i) = fzt_ad(i) + zmin_ad
        Else
          zftan_ad(j) = zftan_ad(j) + zmin_ad
        End If

        If ( j == nftan ) Then         ! If FOV top outside zftan, extrapolate
          fzt_ad(i+1) = fzt_ad(i+1) + zmax_ad
        Else
          If ( fzt(i+1) < zftan(j+1)) Then
            fzt_ad(i+1) = fzt_ad(i+1) + zmax_ad 
          Else
            zftan_ad(j+1) = zftan_ad(j+1) + zmax_ad
          End If
        End If

        zmax_ad = 0.0_jprb
        zmin_ad = 0.0_jprb

      End Do

      If ( zftan(1) >= fzt(i) ) Then ! If fzt(i) outside zftan then extrapolate
        If ( fzt(i+1) < zftan(1) ) Then
          zmax    = fzt(i+1)
        Else
          zmax    = zftan(1)
        End If

        Do n = coef%mfov+1, 2, -1
          
          fit_ad(1,n-2) = fit_ad(1,n-2) + fa(i)* (zmax**n - fzt(i)**n)/n      &
             &                                        * radcl_fov_ad(itan)
          fb_ad(i) = fb_ad(i) + fit(1,n-1)  * (zmax**n - fzt(i)**n)/n         &
             &                                        * radcl_fov_ad(itan)
          fit_ad(1,n-1) = fit_ad(1,n-1) + fb(i) * (zmax**n - fzt(i)**n)/n     &
             &                                        * radcl_fov_ad(itan)
          zmax_ad = zmax_ad + zmax**(n-1)*(fa(i)*fit(1,n-2)+fb(i)*fit(1,n-1)) &
             &                                        * radcl_fov_ad(itan)
          fzt_ad(i) = fzt_ad(i) - fzt(i)**(n-1)                               &
             &  * (fa(i)*fit(1,n-2)+fb(i)*fit(1,n-1)) * radcl_fov_ad(itan)

        End Do
      
        fb_ad(i) = fb_ad(i) + fit(1,0)*(zmax - fzt(i))* radcl_fov_ad(itan)
        fit_ad(1,0) = fit_ad(1,0) + fb(i) * (zmax - fzt(i))                   &
             &                                        * radcl_fov_ad(itan)
        zmax_ad = zmax_ad                                                     &
             &     + ( fb(i) * fit(1,0)                                       &
             &       + zmax**(coef%mfov+1) * fa(i)*fit(1,coef%mfov) )         &
             &                                        * radcl_fov_ad(itan)
        fzt_ad(i) = fzt_ad(i)                                                 &
             &     - ( fb(i) * fit(1,0)                                       &
             &       + fzt(i)**(coef%mfov+1) * fa(i)*fit(1,coef%mfov) )       &
             &                                        * radcl_fov_ad(itan)
        fit_ad(1,coef%mfov) = fit_ad(1,coef%mfov) + fa(i)/(coef%mfov+2)       &
             &  * (zmax**(coef%mfov+2) - fzt(i)**(coef%mfov+2))               &
             &                                        * radcl_fov_ad(itan)

        If ( fzt(i+1) < zftan(1) ) Then
          fzt_ad(i+1) = fzt_ad(i+1) + zmax_ad
        Else
          zftan_ad(1) = zftan_ad(1) + zmax_ad
        End If

        zmax_ad = 0.0_jprb

      End If

    End Do
    fzt_ad(1:coef%nfov-1) = fzt_ad(1:coef%nfov-1) - fa * fb_ad(:)
    Do j = 1, coef%nfov
      ztan_ad(itan) = ztan_ad(itan) + fzt_ad(j)
    End Do

  End Do

!--------------------------------------------------------
! AD.1  Calculate fitting coefficients 
!    Coefficients are calculated local, polynomial in z, with chosen order
!--------------------------------------------------------

  Select Case (coef%mfov)
    Case(1)    
      radcl_ad(1:nftan-1) = radcl_ad(1:nftan-1)             + fit_ad(:,0) 
      zftan_ad(1:nftan-1)  = zftan_ad(1:nftan-1) - fit(:,1) * fit_ad(:,0) 
      fit_ad(:,1) = fit_ad(:,1) - zftan(1:nftan-1)         * fit_ad(:,0) 

      radcl_ad(2:nftan) = radcl_ad(2:nftan) &
                          + fit_ad(:,1) / (zftan(2:nftan)-zftan(1:nftan-1)) 
      radcl_ad(1:nftan-1) = radcl_ad(1:nftan-1)                               &
        &                 - fit_ad(:,1) / (zftan(2:nftan)-zftan(1:nftan-1)) 
      zftan_ad(2:nftan) = zftan_ad(2:nftan)                                   &
                          -   (radcl(2:nftan) - radcl(1:nftan-1))             &
        &                   / (zftan(2:nftan) - zftan(1:nftan-1))**2          &
        &                                               * fit_ad(:,1)
      zftan_ad(1:nftan-1) = zftan_ad(1:nftan-1)                               &
        &                   +   (radcl(2:nftan) - radcl(1:nftan-1))           &
        &                     / (zftan(2:nftan) - zftan(1:nftan-1))**2        &
        &                                               * fit_ad(:,1)

    Case(2)
      fit_ad(2,:) = fit_ad(2,:) + fit_ad(1,:)

      Do i = nftan - 1, 2, -1
        aa(:,:) = aa_zftan(i,:,:)

        radcl_ad(i-1) = radcl_ad(i-1)                         + fit_ad(i,0)
        fit_ad(i,1:2) = fit_ad(i,1:2) - zz(i-1,:)             * fit_ad(i,0)
        zz_ad(i-1,:)  = zz_ad(i-1,:)  - fit(i,1:2)            * fit_ad(i,0)

        radcl_ad(i) = radcl_ad(i)                    +  fit_ad(i,2)/aa(1,2)
        radcl_ad(i-1) = radcl_ad(i-1)                - fit_ad(i,2)/aa(1,2)
        fit_ad(i,1) = fit_ad(i,1) - aa(1,1) / aa(1,2)         * fit_ad(i,2)
        aa_ad(1,1) = aa_ad(1,1)  - fit(i,1) / aa(1,2)         * fit_ad(i,2)
        aa_ad(1,2) = aa_ad(1,2)                                               &
         &  - 2._jprb*( radcl(i) - radcl(i-1) - fit(i,1) * aa(1,1) ) / aa(1,2)**2  &
         &                                                    * fit_ad(i,2)

        det_aa = aa(2,1)*aa(1,2) - aa(1,1)*aa(2,2)

        radcl_ad(i+1) = radcl_ad(i+1) + aa(1,2)/det_aa        * fit_ad(i,1)
        radcl_ad(i)   = radcl_ad(i)   - aa(2,2)/det_aa        * fit_ad(i,1)
        radcl_ad(i-1) = radcl_ad(i-1) - ( aa(1,2) - aa(2,2) )/det_aa          &
         &                                                    * fit_ad(i,1)
        aa_ad(1,1) = aa_ad(1,1)                                               &
         &     + 2._jprb * ( ( radcl(i+1) - radcl(i-1) ) * aa(1,2)                 &
         &            - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )               &
         &       / det_aa**2 * aa(2,2)                        *  fit_ad(i,1)   
        aa_ad(1,2) = aa_ad(1,2)                                               &
         & + (   ( radcl(i+1) - radcl(i-1) )/ det_aa                          &
         &     - 2._jprb * ( ( radcl(i+1) - radcl(i-1) ) * aa(1,2)                 &
         &            - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )               &
         &       / det_aa**2 * aa(2,1) )                      *  fit_ad(i,1) 
        aa_ad(2,1) = aa_ad(2,1)                                               &
         &     - 2._jprb * ( ( radcl(i+1) - radcl(i-1) ) * aa(1,2)                 &
         &            - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )               &
         &       / det_aa**2 * aa(1,2)                        *  fit_ad(i,1)  
        aa_ad(2,2) = aa_ad(2,2)                                               &
         & + (   ( radcl(i-1) - radcl(i  ) )/ det_aa                          &
         &     + 2._jprb * ( ( radcl(i+1) - radcl(i-1) ) * aa(1,2)                 &
         &            - ( radcl(i  ) - radcl(i-1) ) * aa(2,2) )               &
         &       / det_aa**2 * aa(1,1) )                      *  fit_ad(i,1) 

        Do j = 2, 1, -1
          zz_ad(i:i+1,j) = zz_ad(i:i+1,j) + aa_ad(:,j)
          zz_ad(i-1,j)   = zz_ad(i-1,j)   - aa_ad(1,j) - aa_ad(2,j)
        End Do
        aa_ad(:,:) = 0.0_jprb
      
      End Do

      zftan_ad(:) = zftan_ad(:) + 2._jprb * zftan * zz_ad(:,2)
      zftan_ad(:) = zftan_ad(:) + zz_ad(:,1)

    Case(3)

      fit_ad(nftan-2,:) = fit_ad(nftan-2,:) + fit_ad(nftan-1,:)
      fit_ad(2,:)      = fit_ad(2,:)      + fit_ad(1,:) 

      Do i = nftan-2, 2, -1

        aa(:,:) = aa_zftan(i,:,:)
        det_aa = det_aa_zftan(i)
        det_aa_ad = 0.0_jprb

        radcl_ad(i-1) = radcl_ad(i-1) +                           fit_ad(i,0)
        fit_ad(i,1:3) = fit_ad(i,1:3) - zz(i-1,:)               * fit_ad(i,0)
        zz_ad(i-1,:) = zz_ad(i-1,:) - fit(i,1:3)                * fit_ad(i,0)

        radcl_ad(i-1) = radcl_ad(i-1)                                        &
          &  + ( aa(2,2) * aa(3,3) - aa(2,3) * aa(3,2)                       &
          &    + aa(1,3) * aa(3,2) - aa(1,2) * aa(3,3)                       &
          &    + aa(1,2) * aa(2,3) - aa(1,3) * aa(2,2) )/ det_aa* fit_ad(i,1)
        radcl_ad(i) = radcl_ad(i)                                            &
          &  + ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )/ det_aa* fit_ad(i,1)
        radcl_ad(i+1) = radcl_ad(i+1)                                        &
          &  + ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )/ det_aa* fit_ad(i,1)
        radcl_ad(i+2) = radcl_ad(i+2)                                        &
          &  + ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) )/ det_aa* fit_ad(i,1)
        aa_ad(1,2) = aa_ad(1,2)                                              &
          &  + (  ( radcl(i+1) - radcl(i-1) ) * aa(3,3)                      &
          &     - ( radcl(i+2) - radcl(i-1) ) * aa(2,3) )/det_aa* fit_ad(i,1)
        aa_ad(1,3) = aa_ad(1,3)                                              &
          &  + (  ( radcl(i+2) - radcl(i-1) ) * aa(2,2)                      &
          &     - ( radcl(i+1) - radcl(i-1) ) * aa(3,2) )/det_aa* fit_ad(i,1)
        aa_ad(2,2) = aa_ad(2,2)                                              &
          &  + (  ( radcl(i+2) - radcl(i-1) ) * aa(1,3)                      &
          &     - ( radcl(i) - radcl(i-1) )   * aa(3,3) )/det_aa* fit_ad(i,1)
        aa_ad(2,3) = aa_ad(2,3)                                              &
          &  + (  ( radcl(i) - radcl(i-1) )   * aa(3,2)                      &
          &     - ( radcl(i+2) - radcl(i-1) ) * aa(1,2) )/det_aa* fit_ad(i,1)
        aa_ad(3,2) = aa_ad(3,2)                                              &
          &  + (  ( radcl(i) - radcl(i-1) )   * aa(2,3)                      &
          &     - ( radcl(i+1) - radcl(i-1) ) * aa(1,3) )/det_aa* fit_ad(i,1)
        aa_ad(3,3) = aa_ad(3,3)                                              &
          &  + (  ( radcl(i+1) - radcl(i-1) ) * aa(1,2)                      &
                - ( radcl(i) - radcl(i-1) )   * aa(2,2) )/det_aa* fit_ad(i,1)
        det_aa_ad = det_aa_ad                                                &
          &  - (  ( radcl(i) - radcl(i-1) )                                  &
          &        * ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )               &
          &     + ( radcl(i+1) - radcl(i-1) )                                &
          &         * ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )              &
          &     + ( radcl(i+2) - radcl(i-1) )                                &
          &         * ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) )              &
          &     ) / ( det_aa * det_aa)                          * fit_ad(i,1)

        radcl_ad(i-1) = radcl_ad(i-1)                                        &
          &  + ( aa(2,3) * aa(3,1) - aa(2,1) * aa(3,3)                       &
          &    + aa(1,1) * aa(3,3) - aa(1,3) * aa(3,1)                       &
          &    + aa(1,3) * aa(2,1) - aa(1,1) * aa(2,3) )/ det_aa* fit_ad(i,2)
        radcl_ad(i) = radcl_ad(i)                                            &
          &  + ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )/ det_aa* fit_ad(i,2)
        radcl_ad(i+1) = radcl_ad(i+1)                                        &
          &  + ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )/ det_aa* fit_ad(i,2)
        radcl_ad(i+2) = radcl_ad(i+2)                                        &
          &  + ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) )/ det_aa* fit_ad(i,2)
        aa_ad(1,1) = aa_ad(1,1)                                              &
          &  + (  ( radcl(i+2) - radcl(i-1) ) * aa(2,3)                      &
          &     - ( radcl(i+1) - radcl(i-1) ) * aa(3,3) )/det_aa* fit_ad(i,2)
        aa_ad(1,3) = aa_ad(1,3)                                              &
          &  + (  ( radcl(i+1) - radcl(i-1) ) * aa(3,1)                      &
          &     - ( radcl(i+2) - radcl(i-1) ) * aa(2,1) )/det_aa* fit_ad(i,2)
        aa_ad(2,1) = aa_ad(2,1)                                              &
          &  + (  ( radcl(i) - radcl(i-1) )   * aa(3,3)                      &
          &     - ( radcl(i+2) - radcl(i-1) ) * aa(1,3) )/det_aa* fit_ad(i,2)
        aa_ad(2,3) = aa_ad(2,3)                                              &
          &  + (  ( radcl(i+2) - radcl(i-1) ) * aa(1,1)                      &
          &     - ( radcl(i) - radcl(i-1) )   * aa(3,1) )/det_aa* fit_ad(i,2)
        aa_ad(3,1) = aa_ad(3,1)                                              &
          &  + (  ( radcl(i+1) - radcl(i-1) ) * aa(1,3)                      &
          &     - ( radcl(i) - radcl(i-1) )   * aa(2,3) )/det_aa* fit_ad(i,2)
        aa_ad(3,3) = aa_ad(3,3)                                              &
          &  + (  ( radcl(i) - radcl(i-1) )   * aa(2,1)                      &
          &     - ( radcl(i+1) - radcl(i-1) ) * aa(1,1) )/det_aa* fit_ad(i,2)
        det_aa_ad = det_aa_ad                                                &
          &  - (  (  radcl(i) - radcl(i-1) )                                 &
          &          * ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )             &
          &     + ( radcl(i+1) - radcl(i-1) )                                &
          &          * ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )             &
          &     + ( radcl(i+2) - radcl(i-1) )                                &
          &          * ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) )             &
          &    ) / ( det_aa * det_aa)                           * fit_ad(i,2)

        radcl_ad(i-1) = radcl_ad(i-1)                                        &
          &  + ( aa(2,1) * aa(3,2) - aa(2,2) * aa(3,1)                       &
               + aa(1,2) * aa(3,1) - aa(1,1) * aa(3,2)                       &
               + aa(1,1) * aa(2,2) - aa(1,2) * aa(2,1) )/ det_aa* fit_ad(i,3)
        radcl_ad(i) = radcl_ad(i)                                            &
          &  + ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )/ det_aa* fit_ad(i,3)
        radcl_ad(i+1) = radcl_ad(i+1)                                        &
          &  + ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )/ det_aa* fit_ad(i,3)
        radcl_ad(i+2) = radcl_ad(i+2)                                        &
          &  + ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) )/ det_aa* fit_ad(i,3)
        aa_ad(1,1) = aa_ad(1,1)                                              &
          &  + (  ( radcl(i+1) - radcl(i-1) ) * aa(3,2)                      &
          &     - ( radcl(i+2) - radcl(i-1) ) * aa(2,2) )/det_aa* fit_ad(i,3)
        aa_ad(1,2) = aa_ad(1,2)                                              &
          &  + (  ( radcl(i+2) - radcl(i-1) ) * aa(2,1)                      &
          &     - ( radcl(i+1) - radcl(i-1) ) * aa(3,1) )/det_aa* fit_ad(i,3)
        aa_ad(2,1) = aa_ad(2,1)                                              &
          &  + (  ( radcl(i+2) - radcl(i-1) ) * aa(1,2)                      &
                - ( radcl(i) - radcl(i-1) )   * aa(3,2) )/det_aa* fit_ad(i,3)
        aa_ad(2,2) = aa_ad(2,2)                                              &
          &  + (  ( radcl(i) - radcl(i-1) )   * aa(3,1)                      &
                - ( radcl(i+2) - radcl(i-1) ) * aa(1,1) )/det_aa* fit_ad(i,3)
        aa_ad(3,1) = aa_ad(3,1)                                              &
          &  + (  ( radcl(i) - radcl(i-1) )   * aa(2,2)                      &
                - ( radcl(i+1) - radcl(i-1) ) * aa(1,2) )/det_aa* fit_ad(i,3)
        aa_ad(3,2) = aa_ad(3,2)                                              &
          &  + (  ( radcl(i+1) - radcl(i-1) ) * aa(1,1)                      &
                - ( radcl(i) - radcl(i-1) )   * aa(2,1) )/det_aa* fit_ad(i,3)
        det_aa_ad = det_aa_ad                                                &
          &  - (  ( radcl(i) - radcl(i-1) )                                  &
          &         * ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )              &
          &     + ( radcl(i+1) - radcl(i-1) )                                &
          &         * ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )              &
          &     + ( radcl(i+2) - radcl(i-1) )                                &
          &         * ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) )              &
          &     ) / ( det_aa * det_aa)                          * fit_ad(i,3)

        
        aa_ad(1,3) = aa_ad(1,3) + ( aa(2,2) * aa(3,1) - aa(2,1) * aa(3,2) )  &
          &                                                     * det_aa_ad
        aa_ad(1,2) = aa_ad(1,2) + ( aa(2,1) * aa(3,3) - aa(2,3) * aa(3,1) )  &
          &                                                     * det_aa_ad
        aa_ad(1,1) = aa_ad(1,1) + ( aa(2,3) * aa(3,2) - aa(2,2) * aa(3,3) )  &
          &                                                     * det_aa_ad
        aa_ad(2,1) = aa_ad(2,1) + ( aa(1,2) * aa(3,3) - aa(1,3) * aa(3,2) )  &
          &                                                     * det_aa_ad
        aa_ad(2,2) = aa_ad(2,2) + ( aa(1,3) * aa(3,1) - aa(1,1) * aa(3,3) )  &
          &                                                     * det_aa_ad
        aa_ad(2,3) = aa_ad(2,3) + ( aa(1,1) * aa(3,2) - aa(1,2) * aa(3,1) )  &
          &                                                     * det_aa_ad
        aa_ad(3,1) = aa_ad(3,1) + ( aa(1,3) * aa(2,2) - aa(1,2) * aa(2,3) )  &
          &                                                     * det_aa_ad
        aa_ad(3,2) = aa_ad(3,2) + ( aa(1,1) * aa(2,3) - aa(1,3) * aa(2,1) )  &
          &                                                     * det_aa_ad
        aa_ad(3,3) = aa_ad(3,3) + ( aa(1,2) * aa(2,1) - aa(1,1) * aa(2,2) )  &
          &                                                     * det_aa_ad
        det_aa_ad = 0.0_jprb
 
        Do j = 3, 1, -1
          zz_ad(i:i+2,j) = zz_ad(i:i+2,j) + aa_ad(:,j)
          zz_ad(i-1,j)   = zz_ad(i-1,j) - aa_ad(1,j) - aa_ad(2,j) - aa_ad(3,j)
        End Do
        aa_ad(:,:) = 0.0_jprb

      End Do

      zftan_ad(:) = zftan_ad(:) + 3._jprb*zz(:,2)     * zz_ad(:,3)
      zftan_ad(:) = zftan_ad(:) + 2._jprb*zftan(:)     * zz_ad(:,2)
      zftan_ad(:) = zftan_ad(:) +                  zz_ad(:,1)

    Case Default
      errorstatus = errorstatus_fatal
      errMessage = "unimplemented order of FOV convolution"
      Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      If (lhook) Call dr_hook('RTLIMB_FOV_AD',1,zhook_handle)
      Return
  End Select

  If (lhook) Call dr_hook('RTLIMB_FOV_AD',1,zhook_handle)

Return

End Subroutine rtlimb_fov_ad
