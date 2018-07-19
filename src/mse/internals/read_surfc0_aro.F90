!     ################################
MODULE MODI_READ_SURFC0_ARO
!     ################################
INTERFACE
SUBROUTINE READ_SURFC0_ARO(HREC,HFIELD,KRESP,HCOMMENT)

CHARACTER(LEN=*),   INTENT(IN)  :: HREC      ! name of the article to be read
CHARACTER(LEN=40),  INTENT(OUT) :: HFIELD    ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP     ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT  ! comment

END SUBROUTINE READ_SURFC0_ARO
END INTERFACE
END MODULE MODI_READ_SURFC0_ARO

!     #############################################################
SUBROUTINE READ_SURFC0_ARO(HREC,HFIELD,KRESP,HCOMMENT)
USE PARKIND1,   ONLY : JPRB
USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READC0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READC0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!      original                                                     01/08/03
!!      A.Alias      05/2008 add reading FA file (ARPEGE)
!!      P.Marguinaud 07/2010 cache data + cleaning
!!      P.Marguinaud 09/2010 Broadcast small parameters
!!      A.ALias  02/2011 Moved call to error_read
!!      P.Marguinaud 07/2011 Use YSURFEX_CACHE_IN + cleaning
!!      P.Marguinaud 09/2012 Fix bug
!----------------------------------------------------------------------------
!
USE MODD_IO_SURF_ARO,     ONLY : SURFEX_FIELD_BUF_GET, YSURFEX_CACHE_IN

IMPLICIT NONE

CHARACTER(LEN=*),   INTENT(IN)  :: HREC      ! name of the article to be read
CHARACTER(LEN=40),  INTENT(OUT) :: HFIELD    ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP     ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT  ! comment

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',0,ZHOOK_HANDLE)

CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,HFIELD,HREC)

KRESP = 0

IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFC0_ARO

