SUBROUTINE rttov_scale_pccomp_inc( &
            & pccomp_inc,       &
            & factor,           &
            & opts)
  USE parkind1, ONLY : jpim, jprb
  USE rttov_types, ONLY : rttov_pccomp, rttov_options
! Description:
!   Scales pcscore, radiance or brightness temperature
!   increment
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
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
  IMPLICIT NONE
  TYPE(rttov_pccomp),  INTENT(INOUT) :: pccomp_inc
  Real(Kind=jprb)   ,  INTENT(IN)    :: factor
  TYPE(rttov_options), INTENT(IN)    :: opts
!INTF_END
  INTEGER(KIND=jpim) :: i

  If(opts%addradrec)Then
    If (opts%switchrad) Then
      pccomp_inc%bt_pccomp    = pccomp_inc%bt_pccomp  * factor
    Else
      pccomp_inc%clear_pccomp = pccomp_inc%clear_pccomp * factor
    End If
  Else
    pccomp_inc%pcscores = pccomp_inc%pcscores * factor
  End If
END SUBROUTINE 
