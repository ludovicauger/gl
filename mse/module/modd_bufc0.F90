!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/modd_bufc0.f90,v $ $Revision: 1.1 $ $Date: 2005/03/31 13:53:43 $
!-----------------------------------------------------------------
!     ################
      MODULE MODD_BUFC0
!     ################
!
!!****  *MODD_BUFC0 - BUFFER for 0D character (LENGHT=6) array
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
INTEGER,               PARAMETER       :: JPDIMBUFC0 = 30  ! max number of fields
CHARACTER(LEN=6),  DIMENSION(:),   ALLOCATABLE :: CBUFC0   ! buffer
CHARACTER(LEN=6),  DIMENSION(:),   ALLOCATABLE :: CC0NAME  ! name of fields
INTEGER                                        :: NWC0     ! index of field position in buffer
!
END MODULE MODD_BUFC0
