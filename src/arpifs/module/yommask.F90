MODULE YOMMASK

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------

! Module for On demand Semi-Lagrangian Masks

! * NFIXSFLD: description of fixed fields (fields not sent/received)
!   in on-demand communications.
INTEGER(KIND=JPIM) :: NFIXSFLD(2) 

! * MFIELD_TYPE1: field type in on-demand SL communications
!   (1 for 32 pt stencil, 2 for 8 pt stencil)
! * MFIELD_TYPE15: trajectory version of MFIELD_TYPE1 for TL and AD.
INTEGER(KIND=JPIM),ALLOCATABLE :: MFIELD_TYPE1(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: MFIELD_TYPE15(:)

! ----------------------------------------------------------------------

END MODULE YOMMASK

