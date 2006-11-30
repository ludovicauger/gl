MODULE YOMOBSET_THSAFE

!-- Thread safe/specific YOMOBSET (by Sami Saarinen, 15-Dec-2004)
!   For explanazionez of items, see yomobset.F90

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
PUBLIC
SAVE

TYPE yomobset_thsafe_t
INTEGER(KIND=JPIM),POINTER:: MTYPOB(:)
INTEGER(KIND=JPIM),POINTER:: MLNSET(:)
INTEGER(KIND=JPIM),POINTER:: MMXBDY(:)
INTEGER(KIND=JPIM),POINTER:: MTSLSET(:)
INTEGER(KIND=JPIM) :: NSETOT
END TYPE yomobset_thsafe_t

TYPE(yomobset_thsafe_t), allocatable :: obset(:) ! Allocated per thread

!     ------------------------------------------------------------------

END MODULE YOMOBSET_THSAFE
