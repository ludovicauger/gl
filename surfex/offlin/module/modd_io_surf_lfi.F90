!     ##################
      MODULE MODD_IO_SURF_LFI
!     ##################
!
!!****  *MODD_IO_SURF_LFI - 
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
IMPLICIT NONE
CHARACTER(LEN=28),SAVE :: CLUOUT_LFI                  ! Name of the listing
CHARACTER(LEN=28),SAVE :: CFILE_LFI                   ! Name of the current file
CHARACTER(LEN=28),SAVE :: CFILEIN_LFI                 ! Name of the input
CHARACTER(LEN=28),SAVE :: CFILEOUT_LFI                ! Name of the output
CHARACTER(LEN=28),SAVE :: CFILEDIAG_LFI               ! Name of the output
INTEGER                :: NUNIT_LFI      ! logical unit of surface file (LFI part)
INTEGER                :: NLUOUT         ! logical unit of output file
!
INTEGER, DIMENSION(:), POINTER :: NMASK ! 1D mask to read only interesting
CHARACTER(LEN=6)               :: CMASK ! surface mask type
INTEGER                        :: NFULL ! total number fo points of surface
!
!* variables to insure compatibility with MesoNH and AROME files
!
LOGICAL :: LMNH_COMPATIBLE = .FALSE.    ! true if grid is compatible with MesoNH
LOGICAL :: LCARTESIAN                   ! flag for cartesian grid
INTEGER :: NIU, NIB, NIE, NJU, NJB, NJE ! horizontal indexes of the grid
!
END MODULE MODD_IO_SURF_LFI
