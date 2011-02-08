!     ######spl
      SUBROUTINE READ_SURFL1_ARO(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL1* - routine to read a logical array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READL1 is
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
!!     05/2008 A.Alias  Adding read for a FA file
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, CFILE, NLUOUT, CFILETYPE
USE MODD_DATA_COVER_PAR,     ONLY : JPCOVER
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
LOGICAL, DIMENSION(KL), INTENT(OUT) :: OFIELD   ! array containing the data field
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
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ARO',0,ZHOOK_HANDLE)
IF (HDIR=='-') THEN
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,OFIELD(:),IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURFL1_FA(HREC,JPCOVER,OFIELD(:),KRESP,HCOMMENT,HDIR)
  END IF

  CALL ERROR_READ(NLUOUT,HREC,KRESP)

!
!-------------------------------------------------------------------------------
ELSE IF (HDIR=='H') THEN
  WRITE(NLUOUT,*) 'STOP, PAS POSSIBLE DE LIRE UN CHAMP DE CHARACTERS'
  WRITE(NLUOUT,*) 'PAS DE ROUTINE DE MULTIPROC DISPO EN CHARACTER'
  STOP
ENDIF
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFL1_ARO
