!---------------------------------------------------------------------------
! Different models to calculate Rough Surface Emissivity
!  1,2,4,5) Choudhury et al., 1979
!  3) Wegmueller and Maetzler, 1999
!---------------------------------------------------------------------------

SUBROUTINE RGHCHOU (cmem_var)

! Purpose :
!   Calculate Rough Surface Emissivity

! Reference:
!    Wang and Choudhury, 1981: Remote sensing of soil moisture
!     content over bare field at 1.4 GHz frequency, J.Geo.Res.
!     Vol.86, 5277-5287    
!    Choudhury et al., 1979: Effect of surface roughness on the
!     microwave emission from soils, J.Geo.Res. Vol.84, 5699-5706
! and what reference for the parameterization of h and Q?
  
!---------------------------------------------------------------------------

USE YOMCMEMPAR, ONLY : LGPRINT, ip_Q
USE YOMCMEMTYPES
!USE YOMCMEMSOIL, ONLY : r_r, r_s, Nrv,Nrh,hrmodel 
!USE YOMCMEMFIELDS, ONLY : JJ, N

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: r_r (2)
  REAL(KIND = JPRB) :: r_s (2)
  REAL(KIND = JPRB) :: Nrv
  REAL(KIND = JPRB) :: Nrh
  REAL(KIND = JPRB) :: hrmodel
  REAL(KIND = JPRB), POINTER :: fcostheta


! Define local variables:
!----------------------------
      r_r (:) = cmem_var % soils % r_r (:)
      r_s (:) = cmem_var % soils % r_s (:)
          Nrv = cmem_var % soils % Nrv
          Nrh = cmem_var % soils % Nrh
      hrmodel = cmem_var % soils % hrmodel
   fcostheta => cmem_var % fcostheta (cmem_var % JJ)

!---------------------------------------------------------------------------

r_r(1) = (ip_Q * r_s(2) + (1.-ip_Q) * r_s(1)) * exp(-hrmodel * fcostheta**Nrh)
r_r(2) = (ip_Q * r_s(1) + (1.-ip_Q) * r_s(2)) * exp(-hrmodel * fcostheta**Nrv)

! Return local value to structure-type:
!----------------------------
    cmem_var % soils % r_r (:) = r_r (:)


END SUBROUTINE RGHCHOU

!===========================================================================

SUBROUTINE RGHWEGM (cmem_var)

! Purpose :
! calculate Rough Surface Emissivity based on smooth surface reflectivity (H only)

!  Reference:
!    Wegmueller and Maetzler, 1999: Rough bare soil reflectivity model,
!    IEEE Trans. Geosci. Remote Sensing, Vol.37, No.3, 1391-1395.
!---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMCMEMTYPES
USE YOMCMEMPAR ,ONLY : LGPRINT

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: r_r (2)
  REAL(KIND = JPRB) :: r_s (2)
  INTEGER(KIND = JPIM)      :: JJ
  REAL(KIND = JPRB),POINTER :: fh (:)
  REAL(KIND = JPRB),POINTER :: ftheta
  REAL(KIND = JPRB),POINTER :: fcostheta

#include "abor_cmem.h"

!---------------------------------------------------------------------------

! Define local variables (structure type):
!----------------------------
      r_r (:) = cmem_var % soils % r_r (:)
      r_s (:) = cmem_var % soils % r_s (:)
           JJ =  cmem_var % JJ
           fh => cmem_var % fh
      ftheta => cmem_var % ftheta (cmem_var % JJ)
    fcostheta => cmem_var % fcostheta (cmem_var % JJ)


r_r(1) = r_s(1) * exp(-1.0 * fh(JJ) ** (sqrt(0.10 * fcostheta)))

IF (fh(JJ) == 0.) THEN
  r_r(2) = r_s(2) 
ELSE
  IF (ftheta <= 60.0) THEN
    r_r(2) = r_r(1) * (fcostheta ** 0.655)
  ELSEIF (ftheta <= 70.0) THEN
    r_r(2) = r_r(1) * (0.635_JPRB - 0.0014_JPRB*(ftheta-60.0_JPRB))
  ELSE
   CALL ABOR_CMEM('Incidence angle not in [0;70] degrees. not suitable for rough soil reflectivity')
  ENDIF
ENDIF

! Return local value to structure-type:
!--------------------------------------
    cmem_var % soils % r_r (:) = r_r (:)

END SUBROUTINE RGHWEGM
