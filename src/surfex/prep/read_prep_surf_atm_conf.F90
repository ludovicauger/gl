!     #############################
      MODULE MODI_READ_PREP_SURF_ATM_CONF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_PREP_SURF_ATM_CONF(HPROGRAM,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling ISBA
CHARACTER(LEN=28), INTENT(OUT) :: HFILE       ! file name
CHARACTER(LEN=6),  INTENT(OUT) :: HFILETYPE   ! file type
CHARACTER(LEN=28), INTENT(IN)  :: HATMFILE    ! atmospheric file name
CHARACTER(LEN=6),  INTENT(IN)  :: HATMFILETYPE! atmospheric file type
INTEGER,           INTENT(IN)  :: KLUOUT      ! logical unit of output listing
!
END SUBROUTINE READ_PREP_SURF_ATM_CONF
!
END INTERFACE
END MODULE MODI_READ_PREP_SURF_ATM_CONF
!
!     #######################################################
      SUBROUTINE READ_PREP_SURF_ATM_CONF(HPROGRAM,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *READ_PREP_SURF_ATM_CONF* - routine to read the configuration for
!!                                  the surface
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004 
!!      P. Le Moigne 10/2005, Phasage Arome
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODE_POS_SURF
USE MODI_TEST_NAM_VAR_SURF
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODN_PREP_SURF_ATM
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling ISBA
CHARACTER(LEN=28), INTENT(OUT) :: HFILE       ! file name
CHARACTER(LEN=6),  INTENT(OUT) :: HFILETYPE   ! file type
CHARACTER(LEN=28), INTENT(IN)  :: HATMFILE    ! atmospheric file name
CHARACTER(LEN=6),  INTENT(IN)  :: HATMFILETYPE! atmospheric file type
INTEGER,           INTENT(IN)  :: KLUOUT      ! logical unit of output listing



!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears 
                                    ! at the open of the file in LFI  routines 
INTEGER           :: ILUNAM         ! Logical unit of namelist file
!
CHARACTER(LEN=28) :: YNAMELIST      ! namelist file
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_PREP_SURF_ATM_CONF',0,ZHOOK_HANDLE)
CFILE     = '                         '
CFILETYPE = '      '
!
!-------------------------------------------------------------------------------
!
!* reading of namelist
!  -------------------
!
CALL OPEN_NAMELIST(HPROGRAM,'SURF  ',ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_PREP_SURF_ATM',GFOUND,KLUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_SURF_ATM)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
CALL TEST_NAM_VAR_SURF(KLUOUT,'CFILETYPE',   CFILETYPE,   '      ','GRIB  ','MESONH','ASCII ')
!
HFILE     = CFILE
HFILETYPE = CFILETYPE
!
IF (LEN_TRIM(HFILE)==0 .AND. LEN_TRIM(HATMFILE)>0 ) THEN
   HFILE     = HATMFILE
ENDIF
!
IF (LEN_TRIM(HFILETYPE)==0 .AND. LEN_TRIM(HATMFILETYPE)>0 ) THEN
   HFILETYPE = HATMFILETYPE 
ENDIF

!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_PREP_SURF_ATM_CONF',1,ZHOOK_HANDLE)
END SUBROUTINE READ_PREP_SURF_ATM_CONF
