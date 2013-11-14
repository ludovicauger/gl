!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/modd_bufn0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:06:06 $
!-----------------------------------------------------------------
!     ################
      MODULE MODD_BUFN0
!     ################
!
!!****  *MODD_BUFN0 - BUFFER for 0D integer array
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
INTEGER,              PARAMETER       :: JPDIMBUFN0 = 30  ! max number of fields
!
INTEGER,           DIMENSION(:),   ALLOCATABLE :: NBUFN0   ! buffer
CHARACTER(LEN=6),  DIMENSION(:),   ALLOCATABLE :: CN0NAME  ! name of fields
INTEGER                                        :: NWN0     ! index of field position in buffer
!
END MODULE MODD_BUFN0
