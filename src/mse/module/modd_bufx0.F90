!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/modd_bufx0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:06:45 $
!-----------------------------------------------------------------
!     ################
      MODULE MODD_BUFX0
!     ################
!
!!****  *MODD_BUFX0 - BUFFER for 0D real array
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
INTEGER,              PARAMETER       :: JPDIMBUFX0 = 30  ! max number of fields
!
REAL,              DIMENSION(:),   ALLOCATABLE :: XBUFX0   ! buffer
CHARACTER(LEN=6),  DIMENSION(:),   ALLOCATABLE :: CX0NAME  ! name of fields
INTEGER                                        :: NWX0     ! index of field position in buffer
!
END MODULE MODD_BUFX0
