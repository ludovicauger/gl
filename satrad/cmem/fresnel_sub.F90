SUBROUTINE FRESNEL (cmem_var,eps_surf)

! Purpose :
!  Fresnel Law to computes the reflectivities of flat surfaces

!  Reference:
!  Njoku and Kong, 1977: Theory for passive microwave remote sensing
!    of near-surface soil moisture.
!    Journal of Geophysical Research, Vol. 82, No. 20, 3108-3118.

! eps_surf : dielectric constant of the surface
!
!  Feb. 2010 : Joaquin Munoz Sabater --> Adapted to be used in IFS
!---------------------------------------------------------------------------

USE YOMCMEMPAR ,ONLY : LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMSOIL, ONLY : r_s

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND = JPRB) :: r_s (2)
REAL(KIND = JPRB), POINTER :: fcostheta  
REAL(KIND = JPRB), POINTER :: fsintheta
COMPLEX(KIND = JPRB) :: g
COMPLEX(KIND = JPRB) :: eps_surf
!---------------------------------------------------------------------------

! Define local variables:
!----------------------------
  r_s (:) =  cmem_var % soils % r_s (:)
fcostheta => cmem_var % fcostheta (cmem_var % JJ)
fsintheta => cmem_var % fsintheta (cmem_var % JJ)

g = sqrt( eps_surf - fsintheta*fsintheta )

r_s(1) = abs((fcostheta-g)/(fcostheta+g)) ** 2.
r_s(2) = abs((fcostheta*eps_surf-g)/(fcostheta*eps_surf+g)) ** 2.

! Return local value to structure-type:
!----------------------------
cmem_var % soils % r_s (:) = r_s (:)

END SUBROUTINE FRESNEL
