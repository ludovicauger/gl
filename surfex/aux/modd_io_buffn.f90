!     ##################
      MODULE MODD_IO_BUFF_n
!     ##################
!
!!****  *MODD_IO_IO_BUFF - 
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	V. Masson    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!    
!
!*       0.   DECLARATIONS
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
!!      
IMPLICIT NONE

TYPE IO_BUFF_t

CHARACTER(LEN=16), DIMENSION(3000) :: CREC   ! list of records already read/written
INTEGER                            :: NREC   ! number of records read/written

END TYPE IO_BUFF_t
!
TYPE(IO_BUFF_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: IO_BUFF_MODEL
CHARACTER(LEN=16), DIMENSION(:),    POINTER :: CREC=> NULL()
INTEGER,                            POINTER :: NREC=> NULL()
!
CONTAINS
SUBROUTINE IO_BUFF_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
CREC=>IO_BUFF_MODEL(KTO)%CREC
NREC=>IO_BUFF_MODEL(KTO)%NREC
!
END SUBROUTINE IO_BUFF_GOTO_MODEL
!
END MODULE MODD_IO_BUFF_n
