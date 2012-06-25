SUBROUTINE CMEM_VEG (cmem_var)

! Purpose :
! -------
!  Vegetation model

! Author :
! ------
!   23-Aug-2006 Thomas Holmes   *ECMWF*

! External :
!   dielsal_sub.F90
!   veg_sub.F90
!---------------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN   , ONLY : NULOUT
USE YOMCMEMPAR, ONLY : CIVEG, tfreeze,LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMVEG, ONLY : t_veg, tau_veg, tb_veg, sal_vw, eps_vw, w_eff

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

INTEGER(KIND=JPIM) :: i
INTEGER(KIND=JPIM) :: medium, isal
! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: t_veg
   REAL(KIND = JPRB) :: tau_veg (2)
   REAL(KIND = JPRB) :: tb_veg (2)
   REAL(KIND = JPRB) :: sal_vw
   COMPLEX(KIND = JPRB) :: eps_vw
   REAL(KIND = JPRB) :: w_eff (2)

#include "dielwat_sub.h"
#include "veg_sub.h"

! Define local variables:
!----------------------------
        t_veg = cmem_var % veget % t_veg
   tb_veg (:) = cmem_var % veget % tb_veg (:)
       sal_vw = cmem_var % veget % sal_vw
    w_eff (:) = cmem_var % veget % w_eff (:)

!---------------------------------------------------------------------------

VEG: SELECT CASE (CIVEG)

  CASE ( 'No' )
    tau_veg (:) = cmem_var % veget % tau_veg (:)
    tau_veg (:) = (/0.,0./)
     tb_veg (:) = (/0.,0./)
    
  CASE ('Kirdyashev','Wegmueller','Wigneron','Jackson' ) 
    
    ! 2. Calculate vegetation opacity (tau_veg)
    !    -------------------------------------
    medium = 0
    isal = 0
    SELECT CASE (CIVEG)
    CASE ( 'Kirdyashev' )
      CALL DIEL_WAT (cmem_var, medium, isal,(t_veg-tfreeze), sal_vw, eps_vw)
      cmem_var % veget % eps_vw = eps_vw
      CALL vegkird (cmem_var) 
      tau_veg (:) = cmem_var % veget % tau_veg (:)

    CASE ( 'Wegmueller' )
   
      CALL DIEL_WAT ( cmem_var, medium, isal, (t_veg-tfreeze), sal_vw, eps_vw)
      cmem_var % veget % eps_vw = eps_vw
      CALL vegwegm (cmem_var)
      tau_veg (:) = cmem_var % veget % tau_veg (:)

    CASE ( 'Wigneron' )
      CALL vegwign (cmem_var)
      tau_veg (:) = cmem_var % veget % tau_veg (:)

    CASE ( 'Jackson' )
      CALL vegjack (cmem_var)
      tau_veg (:) = cmem_var % veget % tau_veg (:)

    ENDSELECT
    IF (LGPRINT) WRITE(NULOUT,*) 'Tau veg is:' ,tau_veg

    ! 3. Calculate microwave emission from vegetation (tb_veg)
    !    -----------------------------------------------------
    DO i = 1, 2
      tb_veg(i) = (1. - w_eff(i)) * (1. - exp(-tau_veg(i))) * t_veg
    ENDDO
!    IF (LGPRINT) WRITE(NULOUT,*) '--- T veg :' ,t_veg
    WRITE(NULOUT,*) '--- T veg :' ,t_veg

ENDSELECT VEG

 ! Store tau_veg in structure
   cmem_var % veget % tau_veg (:) = tau_veg (:)
    cmem_var % veget % tb_veg (:) = tb_veg (:)

END SUBROUTINE CMEM_VEG
