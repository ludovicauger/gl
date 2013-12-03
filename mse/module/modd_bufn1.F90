!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/modd_bufx1.f90,v $ $Revision: 1.1 $ $Date: 2005/03/31 13:53:43 $
!-----------------------------------------------------------------
!     ################
      MODULE MODD_BUFN1
!     ################
!
!!****  *MODD_BUFN1 - BUFFER for 1D integer array
!!
!!    PURPOSE
!!    -------
!     Storage of fields in buffer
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
!!      S.Malardel    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       03/2005
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE
!
INTEGER,              PARAMETER       :: JPDIMBUFN1 = 30  ! max number of fields
!
REAL,              DIMENSION(:,:), ALLOCATABLE :: NBUFN1   ! buffer
CHARACTER(LEN=6),  DIMENSION(:),   ALLOCATABLE :: CN1NAME  ! name of fields
INTEGER                                        :: NWN1     ! index of field position in buffer
!
END MODULE MODD_BUFN1
