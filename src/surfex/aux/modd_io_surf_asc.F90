!     ##################
      MODULE MODD_IO_SURF_ASC
!     ##################
!
!!****  *MODD_IO_SURF_ASC - 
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
!!     P. LeMoigne 04/2004 : distinguish in and out file name
!
!*       0.   DECLARATIONS
!
IMPLICIT NONE
CHARACTER(LEN=28),SAVE :: CFILEIN ='SURFIN.txt' ! Name of the input
CHARACTER(LEN=28),SAVE :: CFILEOUT='SURFOUT.txt'! Name of the output
INTEGER                :: NUNIT       ! logical unit of surface file
INTEGER                :: NLUOUT      ! logical unit of output file
INTEGER, DIMENSION(:), POINTER :: NMASK ! 1D mask to read only interesting
CHARACTER(LEN=6)               :: CMASK ! surface mask type
INTEGER                        :: NFULL ! total number fo points of surface
!
END MODULE MODD_IO_SURF_ASC
