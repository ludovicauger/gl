!     ##################
      MODULE MODD_IO_SURF_FA
!     ##################
!
!!****  *MODD_IO_SURF_FA - 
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
CHARACTER(LEN=28),SAVE  :: CFILEIN_TXT ='SURFIN.txt' ! Name of the input
CHARACTER(LEN=28),SAVE  :: CFILEIN_FA  ='SURFIN.fa'  ! Name of the input
CHARACTER(LEN=28),SAVE  :: CFILEOUT_TXT ='SURFOUT.txt' ! Name of the input
CHARACTER(LEN=28),SAVE  :: CFILEOUT_FA  ='SURFOUT.fa'  ! Name of the input
INTEGER                 :: NUNIT_TXT=18   ! logical unit of surface file (txt part)
INTEGER                 :: NUNIT_FA =19   ! logical unit of surface file (FA part)
INTEGER                 :: NLUOUT         ! logical unit of output file
INTEGER                 :: IVERBFA=0      ! amount of message from FA lib 
!
LOGICAL, SAVE           :: LNOCOMPRESS=.TRUE.      
!      
INTEGER, DIMENSION(:), POINTER :: NMASK ! 1D mask to read only interesting
CHARACTER(LEN=6)               :: CMASK ! surface mask type
INTEGER                        :: NFULL ! total number fo points of surface
!
LOGICAL                 :: LOPEN   ! flag to know if the file has been openned during the surface call
CHARACTER(LEN=6), SAVE  :: CDNOMC ='header'     ! Name of the header
!
END MODULE MODD_IO_SURF_FA
