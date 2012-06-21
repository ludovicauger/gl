MODULE QACTEX
!--------------------------------------------------------------------
!  QACTEX : Contient les variables logiques controlant les
!  ------   differentes phases de CANARI
!--------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

LOGICAL :: LAEINC
LOGICAL :: LAEOMF
LOGICAL :: LAEOMN
LOGICAL :: LAECHK
LOGICAL :: LAEPDS
LOGICAL :: LAEUVT
LOGICAL :: LAEHUM
LOGICAL :: LAET2M
LOGICAL :: LAEH2M
LOGICAL :: LAEV1M
LOGICAL :: LAESNM
LOGICAL :: LAESST
LOGICAL :: LAEICS
LOGICAL :: LAECDS
LOGICAL :: LAESTU
LOGICAL :: LAESTA
LOGICAL :: LAEWIO
LOGICAL :: LAERFO
LOGICAL :: LAEUPFLG
LOGICAL :: LVERAL
INTEGER(KIND=JPIM) :: NAEINC
REAL(KIND=JPRB) :: RCLIMCA
REAL(KIND=JPRB) :: RCLISST
INTEGER(KIND=JPIM) :: NSSTLIS
INTEGER(KIND=JPIM) :: NSEAICE

!--------------------------------------------------------------------
END MODULE QACTEX
