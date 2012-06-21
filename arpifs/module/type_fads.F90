MODULE TYPE_FADS

! Purpose :
! -------
!    To define the Field Arpege Descriptors :
!     - %CLNAME : ARPEGE field name
!     - %LLPACK : .TRUE. if the field should be packed in Arpege/Aladin file
         
! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------

! Reference :
! ---------
!    Arpege Aladin Files package

! Author :
! ------
!    Ryad El Khatib *METEO-FRANCE*

! Modifications :
! -------------
! Original : 2003-08-19
!-----------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC FAD, YSUFAD

TYPE FAD
  CHARACTER(LEN=16) :: CLNAME
  LOGICAL           :: LLPACK
END TYPE FAD

CONTAINS

!-----------------------------------------------------------------------------

  TYPE(FAD) FUNCTION YSUFAD(CDNAME,LDPACK)

! Purpose :
! -------
!    To set default values to the type

    CHARACTER(LEN=*), INTENT(IN) :: CDNAME
    LOGICAL,          INTENT(IN) :: LDPACK

    YSUFAD%LLPACK=LDPACK
    YSUFAD%CLNAME=CDNAME

  END FUNCTION YSUFAD

END MODULE TYPE_FADS
