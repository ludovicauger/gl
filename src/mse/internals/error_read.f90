!     ######spl
      SUBROUTINE ERROR_READ(KLUOUT,HREC,KRESP)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *ERROR_READ* - routine to print error diagnostic when reading in a surface file
!!
!!    PURPOSE
!!    -------
!
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      V. Masson       *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     dec 2005
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
INTEGER,             INTENT(IN) :: KLUOUT   ! output listing logical unit
CHARACTER(LEN=16),   INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN) :: KRESP    ! KRESP  : return-code if a problem appears
!
!*      0.2   Declarations of local variables
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ERROR_READ',0,ZHOOK_HANDLE)
IF (KRESP==0)  THEN 
  IF (LHOOK) CALL DR_HOOK('ERROR_READ',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
WRITE(KLUOUT,*) ' '
WRITE(KLUOUT,*) 'WARNING'
WRITE(KLUOUT,*) '-------'
WRITE(KLUOUT,*) ' '
WRITE(KLUOUT,*) 'error when reading article', HREC,'KRESP=',KRESP
WRITE(KLUOUT,*) 'default value may be used, who knows???'
WRITE(KLUOUT,*) ' '
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ERROR_READ',1,ZHOOK_HANDLE)
END SUBROUTINE ERROR_READ
