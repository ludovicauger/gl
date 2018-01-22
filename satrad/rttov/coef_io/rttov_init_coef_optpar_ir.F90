! Description:
!> @file
!!   Initialise a VIS/IR cloud optical properties structure.
!!   This should usually be called via rttov_init_coefs.
!
!> @brief
!!   Initialise a VIS/IR cloud optical properties structure.
!!   This should usually be called via rttov_init_coefs.
!!
!! @details
!!   This subroutine precalculates some data related to the Baran
!!   ice scheme for VIS/IR cloud scattering simulations.
!!
!! @param[out]     err      status on exit
!! @param[in]      coef     the optical depth coefficient structure
!! @param[in,out]  optp     the cloud/aerosol optical properties structure to initialise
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
!    Copyright 2015, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_init_coef_optpar_ir(err, coef, optp)
!INTF_OFF
#include "throw.h"
!INTF_ON
  USE rttov_types, ONLY : rttov_coef, rttov_optpar_ir
  USE parkind1, ONLY : jpim
!INTF_OFF
  USE mod_rttov_baran2014_icldata, ONLY : baran2014_wvn, n_baran2014_wn
  USE parkind1, ONLY : jprb
  USE rttov_const, ONLY : phangle_hires, baran_ngauss
  USE rttov_scattering_mod, ONLY : gauss_quad
!INTF_ON
  IMPLICIT NONE

  INTEGER(KIND=jpim),    INTENT(OUT)   :: err
  TYPE(rttov_coef),      INTENT(IN)    :: coef
  TYPE(rttov_optpar_ir), INTENT(INOUT) :: optp

!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_alloc_phfn_int.intfb.h"

  INTEGER(KIND=jpim) :: ichn, iwn, jwn
  REAL(KIND=jprb)    :: dx_dwn
!- End of header --------------------------------------------------------
  TRY

  ALLOCATE (optp%optpiclb, STAT=err)
  THROWM(err.NE.0, "allocation of optp%optpiclb" )

  ALLOCATE (optp%optpiclb%iwn2014(coef%fmv_chn), STAT=err)
  THROWM(err.NE.0, "allocation of optp%optpiclb%iwn2014" )

  ALLOCATE (optp%optpiclb%jwn2014(coef%fmv_chn), STAT=err)
  THROWM(err.NE.0, "allocation of optp%optpiclb%jwn2014" )

  ALLOCATE (optp%optpiclb%dx_dwn2014(coef%fmv_chn), STAT=err)
  THROWM(err.NE.0, "allocation of optp%optpiclb%dx_dwn2014" )

  DO ichn = 1, coef%fmv_chn
    IF (baran2014_wvn(1) .GE. coef%ff_cwn(ichn)) THEN
      iwn = 1_jpim
      jwn = 1_jpim
      dx_dwn  = 0.0_jprb
    ELSEIF (baran2014_wvn(n_baran2014_wn) .LE. coef%ff_cwn(ichn)) THEN
      iwn = n_baran2014_wn
      jwn = n_baran2014_wn
      dx_dwn  = 0.0_jprb
    ELSE
      iwn = 1_jpim
      DO WHILE (baran2014_wvn(iwn) .LE. coef%ff_cwn(ichn))
       iwn = iwn + 1_jpim
      ENDDO
      iwn = iwn - 1_jpim
      jwn = iwn + 1_jpim
      dx_dwn  = (coef%ff_cwn(ichn) - baran2014_wvn(iwn)) / (baran2014_wvn(jwn)  - baran2014_wvn(iwn))
    ENDIF

    optp%optpiclb%iwn2014(ichn) = iwn
    optp%optpiclb%jwn2014(ichn) = jwn
    optp%optpiclb%dx_dwn2014(ichn) = dx_dwn

    ! Interpolations will be done like this:
    ! value = value(iwn) + ( value(jwn) - value(iwn) ) * dx_dwn

  ENDDO

  CALL rttov_alloc_phfn_int(err, phangle_hires, optp%optpiclb%baran_phfn_int, 1_jpim)
  THROW(err.NE.0)

  ALLOCATE(optp%optpiclb%q(baran_ngauss), optp%optpiclb%w(baran_ngauss), STAT=err)
  THROWM(err.NE.0, "allocation of Baran Gaussian quadrature arrays")

  CALL gauss_quad(-1._jprb, 1._jprb, optp%optpiclb%q, optp%optpiclb%w)

  CATCH
END SUBROUTINE
