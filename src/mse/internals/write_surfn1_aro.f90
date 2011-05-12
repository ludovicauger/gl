!     ######spl
      SUBROUTINE WRITE_SURFN1_ARO(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READN0 is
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
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      A.Alias  12/2008 add writing FA file (ARPEGE)
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
!
USE MODD_PARAMETERS,     ONLY : NUNDEF
!
USE MODD_IO_SURF_ARO, ONLY :COUT, COUTFILE , NLUOUT, NMASK, CMASK, CSTORAGE_TYPE, &
                            NIU, NJU, NIB, NJB, NIE, NJE, MYPROC, LWRITE, CFILETYPE
!
!
USE MODI_UNPACK_1D_2D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(IN)  :: KFIELD   ! the integer to be read
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),       INTENT(IN)  :: HDIR     ! type of field :
!                                               ! 'H' : field with
!                                               !       horizontal spatial dim.
!                                               ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
INTEGER           :: ILEN
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_ARO',0,ZHOOK_HANDLE)
IF (.NOT. LWRITE)  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!-------------------------------------------------------------------------------

IF (HDIR=='-') THEN
!
     IF (MYPROC==1) THEN
       IF (CFILETYPE=='LFI') THEN
         CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,KFIELD,0,LEN(HCOMMENT),HCOMMENT,KRESP)
       ELSEIF (CFILETYPE=='FA') THEN
         CALL WRITE_SURFN1_FA(HREC,size(KFIELD),KFIELD,KRESP,HCOMMENT,HDIR)
       END IF
!
       CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
     END IF

ELSE IF (HDIR=='H') THEN
!
    CALL ABOR1_SFX('WRITE_SURFN1_ARO: NOT ABLE TO WRITE AN INTEGER FIELD IN MULTIPROC ')
!
END IF

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFN1_ARO
