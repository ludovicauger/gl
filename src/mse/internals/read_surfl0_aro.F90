MODULE MODI_READ_SURFL0_ARO
!     ################################
INTERFACE
SUBROUTINE READ_SURFL0_ARO(HREC,OFIELD,KRESP,HCOMMENT)

CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be read
LOGICAL,            INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment

END SUBROUTINE READ_SURFL0_ARO
END INTERFACE
END MODULE MODI_READ_SURFL0_ARO

!     #############################################################

SUBROUTINE READ_SURFL0_ARO(HREC,OFIELD,KRESP,HCOMMENT)
USE PARKIND1,   ONLY : JPRB
USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL0* - routine to read a logical
!!
!!    PURPOSE
!!    -------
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
!!      P.Marguinaud 07/2010 use cache + cleaning
!!      P.Marguinaud 09/2010 Broadcast small parameters
!!      A.ALias  02/2011 Moved call to error_read                                  
!!      P.Marguinaud 07/2011 Use YSURFEX_CACHE_IN + cleaning
!!      P.Marguinaud 09/2012 Fix bug
!----------------------------------------------------------------------------
!
USE MODD_IO_SURF_ARO,     ONLY : SURFEX_FIELD_BUF_GET, YSURFEX_CACHE_IN

IMPLICIT NONE

CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be read
LOGICAL,            INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',0,ZHOOK_HANDLE)

CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,OFIELD,HREC)
KRESP = 0

IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFL0_ARO
