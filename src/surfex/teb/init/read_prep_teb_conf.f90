!     #############################
      MODULE MODI_READ_PREP_TEB_CONF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_PREP_TEB_CONF(HPROGRAM,HVAR,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT,OUNIF)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
CHARACTER(LEN=7),  INTENT(IN)  :: HVAR     ! variable treated
CHARACTER(LEN=28), INTENT(OUT) :: HFILE    ! file name
CHARACTER(LEN=6),  INTENT(OUT) :: HFILETYPE! file type
CHARACTER(LEN=28), INTENT(IN)  :: HATMFILE    ! atmospheric file name
CHARACTER(LEN=6),  INTENT(IN)  :: HATMFILETYPE! atmospheric file type
INTEGER,           INTENT(IN)  :: KLUOUT   ! logical unit of output listing
LOGICAL,           INTENT(OUT) :: OUNIF    ! flag for prescribed uniform field
!
END SUBROUTINE READ_PREP_TEB_CONF
!
END INTERFACE
END MODULE MODI_READ_PREP_TEB_CONF
!
!     #######################################################
      SUBROUTINE READ_PREP_TEB_CONF(HPROGRAM,HVAR,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT,OUNIF)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *READ_PREP_TEB_CONF* - routine to read the configuration for TEB
!!                             fields preparation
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
!!	V. Masson   *Meteo France*	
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
USE MODI_READ_PREP_SURF_ATM_CONF
!
USE MODN_PREP_TEB
USE MODD_PREP_TEB, ONLY : CFILE_TEB, CTYPE, CFILE_WS, CTYPE_WS, XWS_ROOF, XWS_ROAD, &
                          XTS_ROOF, XTS_ROAD, XTS_WALL, XTI_BLD, XTI_ROAD,          &
                          XT_CAN, XQ_CAN, XWS_ROOF_DEF, XWS_ROAD_DEF, XTI_BLD_DEF
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
CHARACTER(LEN=7),  INTENT(IN)  :: HVAR     ! variable treated
CHARACTER(LEN=28), INTENT(OUT) :: HFILE    ! file name
CHARACTER(LEN=6),  INTENT(OUT) :: HFILETYPE! file type
CHARACTER(LEN=28), INTENT(IN)  :: HATMFILE    ! atmospheric file name
CHARACTER(LEN=6),  INTENT(IN)  :: HATMFILETYPE! atmospheric file type
INTEGER,           INTENT(IN)  :: KLUOUT   ! logical unit of output listing
LOGICAL,           INTENT(OUT) :: OUNIF    ! flag for prescribed uniform field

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
IF (LHOOK) CALL DR_HOOK('READ_PREP_TEB_CONF',0,ZHOOK_HANDLE)
HFILE = '                            '
HFILETYPE = '      '
!
OUNIF     = .FALSE.
!
XTI_BLD   = XUNDEF
XTI_ROAD  = XUNDEF
XWS_ROOF  = XUNDEF
XWS_ROAD  = XUNDEF
!
!-------------------------------------------------------------------------------
!
!* reading of namelist
!  -------------------
!
CALL OPEN_NAMELIST(HPROGRAM,'TEB   ',ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_PREP_TEB',GFOUND,KLUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_TEB)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
CALL TEST_NAM_VAR_SURF(KLUOUT,'CTYPE',   CTYPE,   '      ','GRIB  ','MESONH','ASCII ')
CALL TEST_NAM_VAR_SURF(KLUOUT,'CTYPE_WS',CTYPE_WS,'      ','GRIB  ','MESONH','ASCII ')
CALL TEST_NAM_VAR_SURF(KLUOUT,'CTYPE_TS',CTYPE_TS,'      ','GRIB  ','MESONH','ASCII ')
!-------------------------------------------------------------------------------
!
!* choice of input file
!  --------------------
!
SELECT CASE (HVAR)
  CASE ('WS_ROOF','WS_ROAD')
    IF (LEN_TRIM(CFILE_WS)>0 .AND. LEN_TRIM(CTYPE_WS)>0 ) THEN
      HFILE     = CFILE_WS
      HFILETYPE = CTYPE_WS
    END IF
  CASE ('T_ROOF ','T_ROAD ','T_WALL ')
    IF (LEN_TRIM(CFILE_TS)>0 .AND. LEN_TRIM(CTYPE_TS)>0 ) THEN
      HFILE     = CFILE_TS
      HFILETYPE = CTYPE_TS
    END IF
END SELECT
!
IF (LEN_TRIM(HFILE)==0 .AND. LEN_TRIM(CFILE_TEB)>0 .AND. LEN_TRIM(CTYPE)>0) THEN
  HFILE     = CFILE_TEB
  HFILETYPE = CTYPE
END IF
!
!! If no file name in the scheme namelist,
!! try to find a name in NAM_SURF_ATM
!
IF (LEN_TRIM(HFILE)==0) THEN
!
CALL READ_PREP_SURF_ATM_CONF(HPROGRAM,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT)
!
END IF
!-------------------------------------------------------------------------------
!
!* Is an uniform field prescribed?
!  ------------------------------
!
SELECT CASE (HVAR)
  CASE ('WS_ROOF')
    OUNIF = (XWS_ROOF/=XUNDEF) 
  CASE ('WS_ROAD')
    OUNIF = (XWS_ROAD/=XUNDEF) 
  CASE ('T_ROAD ')
    OUNIF = (XTS_ROAD/=XUNDEF) 
  CASE ('T_ROOF ')
    OUNIF = (XTS_ROOF/=XUNDEF) 
  CASE ('T_WALL ')
    OUNIF = (XTS_WALL/=XUNDEF) 
  CASE ('TI_BLD ')
    OUNIF = (XTI_BLD /=XUNDEF) 
  CASE ('TI_ROAD')
    OUNIF = (XTI_ROAD/=XUNDEF) 
END SELECT
!
!-------------------------------------------------------------------------------
!
!* building temperature available for temperature profiles when file is present
!  ----------------------------------------------------------------------------
!
IF (LEN_TRIM(HFILETYPE)>0 .AND. .NOT. OUNIF) THEN
  IF (HVAR=='T_ROOF ' .OR. HVAR=='T_WALL' .OR. HVAR=='TI_BLD' .AND. XTI_BLD==XUNDEF) XTI_BLD=XTI_BLD_DEF
END IF
!
!-------------------------------------------------------------------------------
!
!* If no file and no uniform field is prescribed: default values used
!  ---------------------------------------------
!
IF (LEN_TRIM(HFILETYPE)==0 .AND. .NOT. OUNIF) THEN
  SELECT CASE (HVAR)
    CASE ('ZS     ')
      OUNIF = .TRUE.
    CASE ('WS_ROOF')
      XWS_ROOF = XWS_ROOF_DEF
      OUNIF = .TRUE.
    CASE ('WS_ROAD')
      XWS_ROAD = XWS_ROAD_DEF
      OUNIF = .TRUE.
    CASE ('TI_BLD ')
      XTI_BLD  = XTI_BLD_DEF
      OUNIF = .TRUE.
    CASE ('Q_CAN  ')
      XQ_CAN  = 0.
      OUNIF = .TRUE.
    CASE ('T_CAN  ')
      IF (XTS_ROAD/=XUNDEF) THEN
        XT_CAN = XTS_ROAD
      ELSE IF (XTS_WALL/=XUNDEF) THEN
        XT_CAN = XTS_WALL
      ELSE IF (XTS_ROOF/=XUNDEF) THEN
        XT_CAN = XTS_ROOF
      ELSE
        CALL ABOR1_SFX('READ_PREP_TEB_CONF: AN INPUT VALUE IS REQUIRED FOR '//HVAR)
      END IF
    CASE ('DATE   ')
      IF (LHOOK) CALL DR_HOOK('READ_PREP_TEB_CONF',1,ZHOOK_HANDLE)
      RETURN
    CASE ('SN_ROOF','SN_ROAD')
      OUNIF = .TRUE.
    CASE DEFAULT
      CALL ABOR1_SFX('READ_PREP_TEB_CONF: AN INPUT FILE OR A UNIFORM VALUE IS REQUIRED FOR '//HVAR)
   END SELECT
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_PREP_TEB_CONF',1,ZHOOK_HANDLE)
END SUBROUTINE READ_PREP_TEB_CONF
