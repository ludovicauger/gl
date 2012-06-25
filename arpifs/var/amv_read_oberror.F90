SUBROUTINE AMV_READ_OBERROR

!**** *AMV_READ_OBERROR - Read the files to specify observation errors for AMVs

!     Kirsti Salonen and Niels Bormann    ECMWF     03/02/2011

!     PURPOSE
!     -------
!     Read the files to specify observation errors for AMVs

!**   ARGUMENTS/INTERFACE
!     -------------------
!     amv_read_oberror is called by suamv.

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOM_AMV_OBERROR, ONLY : AMV_ERROR_TABLE

IMPLICIT NONE


! Local parameters
CHARACTER(LEN=24), PARAMETER   :: CLAMV_ERROR_FILE='amv_p_and_tracking_error'
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77

! Local variables
CHARACTER(LEN=128) :: CLHEADER
INTEGER(KIND=JPIM) :: I
INTEGER(KIND=JPIM) :: IENTRIES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!====================================================

IF (LHOOK) CALL DR_HOOK('AMV_READ_OBERROR',0,ZHOOK_HANDLE)

WRITE(NULOUT, *) 'Reading pressure and tracking error file for AMVs'

OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CLAMV_ERROR_FILE))  

READ(IUTMP,*) CLHEADER
WRITE(NULOUT, *) CLHEADER

READ(IUTMP,*) IENTRIES

ALLOCATE(AMV_ERROR_TABLE(IENTRIES))

DO I = 1, IENTRIES
  READ(IUTMP, *)   AMV_ERROR_TABLE(I)%satellite_identifier,  &
   &               AMV_ERROR_TABLE(I)%comp_method,           &
   &               AMV_ERROR_TABLE(I)%height_assignment_method,&
   &               AMV_ERROR_TABLE(I)%upper_p,               &
   &               AMV_ERROR_TABLE(I)%lower_p,               &
   &               AMV_ERROR_TABLE(I)%p_error,               &
   &               AMV_ERROR_TABLE(I)%tracking_error
ENDDO

CLOSE(IUTMP)

IF (LHOOK) CALL DR_HOOK('AMV_READ_OBERROR',1,ZHOOK_HANDLE)

END SUBROUTINE AMV_READ_OBERROR
