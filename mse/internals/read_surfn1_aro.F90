!     ######spl
      SUBROUTINE READ_SURFN1_ARO(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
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
!!      A.Alias  05/2008 add reading FA file (ARPEGE)
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , NLUOUT, NMASK, &
                                 NIU, NJU, NIB, NJB, NIE, NJE,&
                                 CFILETYPE
!
USE MODI_PACK_2D_1D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(OUT) :: KFIELD   ! the integer to be read
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),       INTENT(IN)  :: HDIR     ! type of field :
!                                               ! 'H' : field with
!                                               !       horizontal spatial dim.
!                                               ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
!
INTEGER, DIMENSION(:,:), ALLOCATABLE :: IWORK  ! work array read in the file
!---------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ARO',0,ZHOOK_HANDLE)
IF (HDIR=='-') THEN
!
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,KFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURFN1_FA(HREC,size(KFIELD),KFIELD,KRESP,HCOMMENT,HDIR)
  END IF
!
  CALL ERROR_READ(NLUOUT,HREC,KRESP)
!
!-------------------------------------------------------------------------------
ELSE IF(HDIR=='H') THEN
  WRITE(NLUOUT,*) 'STOP, PAS POSSIBLE DE LIRE UN CHAMP D ENTIERS'
  WRITE(NLUOUT,*) 'PAS DE ROUTINE DE MULTIPROC DISPO EN ENTIER'
  STOP
!  
ENDIF
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFN1_ARO
