INTERFACE
SUBROUTINE AROINI_NSV0(OUSECHEM,OORILAM,ODUST,KGFL,KGFL_EXT,&
                      KSV_CHEMBEG, KSV_CHEMEND, KSV_DSTBEG, KSV_DSTEND, &
                      KSV_AERBEG, KSV_AEREND, CLNAME)

! MesoNH-C modules 
USE MODD_CH_M9 ,       ONLY : NEQ, CNAMES
USE MODD_CH_M9_SCHEME, ONLY : I_NEQ=>NEQ, I_CNAMES=>CNAMES
USE MODD_CH_AEROSOL
USE MODD_DUST,         ONLY : LVARSIG, JPMODE_DST, CDUSTNAMES, CDUSTNAMES_INI,&
                              JDUSTORDER
USE MODI_CH_INIT_CCS
USE PARKIND1  ,ONLY : JPIM

!**** *SUINI_NSV * - Setting up the boundaries of the scalar vector GFL_EXT

!     Purpose.
!     --------
!           Initialization of YOMNSV variables
!**   Interface.
!     ----------
!        *CALL* *AROINI_NSV0*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!           Common MODD_CH_M9
!           Common MODD_CH_AEROSOL

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        

!     Author.
!     -------
!        P. Tulet  *CNRM*

!     Modifications.
!     --------------

IMPLICIT NONE

LOGICAL,INTENT(IN):: OORILAM
LOGICAL,INTENT(IN):: ODUST
LOGICAL,INTENT(IN):: OUSECHEM
INTEGER(KIND=JPIM),INTENT(IN) ::KGFL 
INTEGER(KIND=JPIM),INTENT(INOUT) ::KGFL_EXT 
INTEGER(KIND=JPIM),INTENT(INOUT) ::KSV_CHEMBEG
INTEGER(KIND=JPIM),INTENT(INOUT) ::KSV_CHEMEND
INTEGER(KIND=JPIM),INTENT(INOUT) ::KSV_DSTBEG
INTEGER(KIND=JPIM),INTENT(INOUT) ::KSV_DSTEND
INTEGER(KIND=JPIM),INTENT(INOUT) ::KSV_AERBEG
INTEGER(KIND=JPIM),INTENT(INOUT) ::KSV_AEREND
CHARACTER(LEN=15), DIMENSION(KGFL),  INTENT(INOUT) :: CLNAME

END SUBROUTINE AROINI_NSV0
END INTERFACE
