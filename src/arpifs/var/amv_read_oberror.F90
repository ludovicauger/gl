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
USE YOMMP0    ,ONLY : MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST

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

IF(MYPROC == 1) THEN

  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(CLAMV_ERROR_FILE))  

  READ(IUTMP,*) CLHEADER
  WRITE(NULOUT, *) CLHEADER

 READ(IUTMP,*) IENTRIES

ENDIF

CALL MPL_BROADCAST(IENTRIES,KTAG=34572,CDSTRING="AMV_READ_OBERROR:IENTRIES")

ALLOCATE(AMV_ERROR_TABLE(IENTRIES))

IF(MYPROC == 1) THEN

  DO I = 1, IENTRIES
    READ(IUTMP, *)   AMV_ERROR_TABLE(I)%SATELLITE_IDENTIFIER,  &
     &               AMV_ERROR_TABLE(I)%COMP_METHOD,           &
     &               AMV_ERROR_TABLE(I)%HEIGHT_ASSIGNMENT_METHOD,&
     &               AMV_ERROR_TABLE(I)%UPPER_P,               &
     &               AMV_ERROR_TABLE(I)%LOWER_P,               &
     &               AMV_ERROR_TABLE(I)%P_ERROR,               &
     &               AMV_ERROR_TABLE(I)%TRACKING_ERROR
  ENDDO

  CLOSE(IUTMP)

ENDIF

CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%SATELLITE_IDENTIFIER,     &   
                   & KTAG=34573,CDSTRING="AMV_READ_OBERROR:satellite_identifier")
CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%COMP_METHOD,              &
                   & KTAG=34574,CDSTRING="AMV_READ_OBERROR:comp_method")
CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%HEIGHT_ASSIGNMENT_METHOD, &
                   & KTAG=34575,CDSTRING="AMV_READ_OBERROR:height_assignment_method")
CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%UPPER_P,                  &
                   & KTAG=34576,CDSTRING="AMV_READ_OBERROR:upper_p")
CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%LOWER_P,                  &
                   & KTAG=34577,CDSTRING="AMV_READ_OBERROR:lower_p")
CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%P_ERROR,                  &
                   & KTAG=34578,CDSTRING="AMV_READ_OBERROR:p_error")
CALL MPL_BROADCAST(AMV_ERROR_TABLE(:)%TRACKING_ERROR,           &
                   & KTAG=34579,CDSTRING="AMV_READ_OBERROR:tracking_error")

IF (LHOOK) CALL DR_HOOK('AMV_READ_OBERROR',1,ZHOOK_HANDLE)

END SUBROUTINE AMV_READ_OBERROR
