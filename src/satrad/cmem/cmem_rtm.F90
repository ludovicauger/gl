SUBROUTINE CMEM_RTM (cmem_var)

! Purpose :
! -------
!   Compute top-of-vegetation brightness temperatures

! Author :
! ------
!     T. Holmes   ECMWF     2/10/06
!     J. Munoz    ECMWF     Feb 2010  --> IFS structure
!------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM
USE YOMLUN   , ONLY : NULOUT
USE YOMCMEMTYPES
!USE YOMCMEMSOIL, ONLY : r_r, tb_soil
!USE YOMCMEMVEG, ONLY : tb_veg, tau_veg 
!USE YOMCMEMATM, ONLY : tb_ad, tb_tov
USE YOMCMEMPAR ,ONLY : LGPRINT

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

INTEGER(KIND=JPIM) :: i

! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: r_r (2)
  REAL(KIND = JPRB) :: tb_soil (2)
  REAL(KIND = JPRB) :: tb_veg (2)
  REAL(KIND = JPRB) :: tau_veg (2)
  REAL(KIND = JPRB) :: tb_ad
  REAL(KIND = JPRB) :: tb_tov (2)

! 0.0 Define local variables:
!----------------------------
      r_r (:) = cmem_var % soils % r_r (:)
  tb_soil (:) = cmem_var % soils % tb_soil (:)
   tb_veg (:) = cmem_var % veget % tb_veg (:)
  tau_veg (:) = cmem_var % veget % tau_veg (:)
        tb_ad = cmem_var % atmos % tb_ad
   tb_tov (:) = cmem_var % atmos % tb_tov (:)

!------------------------------------------------------------------------------

DO i = 1,2    ! h- and v-polarization
  tb_tov(i) =  tb_soil(i) * exp(-tau_veg(i))           &
             + tb_ad * r_r(i) * exp(-2.*tau_veg(i))    &
             + tb_veg(i)                               &
             + tb_veg(i) * r_r(i) * exp(-tau_veg(i)) 
ENDDO

IF (LGPRINT) WRITE(NULOUT,*) '--- Veg TBH:',tb_veg(1)+tb_veg(1) * r_r(1) * exp(-tau_veg(1))

IF (LGPRINT) WRITE(NULOUT,*) '--- TB tov:',tb_tov

  ! Store value in structure
  cmem_var % atmos % tb_tov (:) = tb_tov (:)


END SUBROUTINE CMEM_RTM
