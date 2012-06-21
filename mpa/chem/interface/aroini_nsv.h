INTERFACE
SUBROUTINE AROINI_NSV(KSV_CHEMBEG, KSV_CHEMEND, KSV_AERBEG, KSV_AEREND, &
                            KSV_DSTBEG, KSV_DSTEND)
!!
!!*** *AROINI_MNHC*
!!
!!    PURPOSE
!!    -------
!        initialize nsv
!!
!!
!!    AUTHOR
!!    ------
!!    P. Tulet  *CNRM / GMEI* 
!!
!!    MODIFICATIONS
!!    -------------
!!    Original 02/04/05
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
USE MODD_NSV
USE MODD_CH_AEROSOL, ONLY : LORILAM, CAERONAMES
USE MODD_CH_MNHC_n,  ONLY : LUSECHEM
USE MODD_CH_M9,      ONLY : CNAMES
USE MODD_DUST
USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE 
!
!*       0.   Declarations of arguments
!
INTEGER(KIND=JPIM), INTENT(IN)::KSV_CHEMBEG, KSV_CHEMEND, KSV_AERBEG,&
                              & KSV_AEREND , KSV_DSTBEG , KSV_DSTEND


END SUBROUTINE AROINI_NSV
END INTERFACE
