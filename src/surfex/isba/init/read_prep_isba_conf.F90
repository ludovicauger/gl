!     #############################
      MODULE MODI_READ_PREP_ISBA_CONF
!     #############################
INTERFACE
      SUBROUTINE READ_PREP_ISBA_CONF(HPROGRAM,HVAR,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT,OUNIF)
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
END SUBROUTINE READ_PREP_ISBA_CONF
!
END INTERFACE
END MODULE MODI_READ_PREP_ISBA_CONF
!
!     #######################################################
      SUBROUTINE READ_PREP_ISBA_CONF(HPROGRAM,HVAR,HFILE,HFILETYPE,HATMFILE,HATMFILETYPE,KLUOUT,OUNIF)
!     #######################################################
!
!!****  *READ_PREP_ISBA_CONF* - routine to read the configuration for ISBA
!!                              fields preparation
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
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODI_READ_PREP_SURF_ATM_CONF
!
USE MODN_PREP_ISBA
USE MODD_PREP_ISBA,  ONLY : CFILE_ISBA, CTYPE, CFILE_HUG, CTYPE_HUG,            &
                             CFILE_HUG_SURF, CFILE_HUG_ROOT, CFILE_HUG_DEEP,    &
                             XHUG_SURF, XHUG_ROOT, XHUG_DEEP,                   &
                             XHUGI_SURF, XHUGI_ROOT, XHUGI_DEEP,                &
                             CFILE_TG, CTYPE_TG,                                &
                             CFILE_TG_SURF, CFILE_TG_ROOT, CFILE_TG_DEEP,       &
                             XTG_SURF, XTG_ROOT, XTG_DEEP 
USE MODD_PREP_SNOW,  ONLY : XWSNOW, XTSNOW, XRSNOW, XASNOW
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling ISBA
CHARACTER(LEN=7),  INTENT(IN)  :: HVAR        ! variable treated
CHARACTER(LEN=28), INTENT(OUT) :: HFILE       ! file name
CHARACTER(LEN=6),  INTENT(OUT) :: HFILETYPE   ! file type
CHARACTER(LEN=28), INTENT(IN)  :: HATMFILE    ! atmospheric file name
CHARACTER(LEN=6),  INTENT(IN)  :: HATMFILETYPE! atmospheric file type
INTEGER,           INTENT(IN)  :: KLUOUT      ! logical unit of output listing
LOGICAL,           INTENT(OUT) :: OUNIF       ! flag for prescribed uniform field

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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_ISBA_CONF:READ_PREP_ISBA_CONF',0,ZHOOK_HANDLE)
HFILE    = '                         '
HFILETYPE    = '      '
!
OUNIF    = .FALSE.
!
!-------------------------------------------------------------------------------
!
!* choice of input file
!  --------------------
!
SELECT CASE (HVAR)
  CASE ('WG     ','WGI    ')
    IF (LEN_TRIM(CFILE_HUG)>0 .AND. LEN_TRIM(CTYPE_HUG)>0 ) THEN
      HFILE     = CFILE_HUG
      HFILETYPE = CTYPE_HUG
    END IF
  CASE ('TG     ')
    IF (LEN_TRIM(CFILE_TG)>0 .AND. LEN_TRIM(CTYPE_TG)>0 ) THEN
      HFILE     = CFILE_TG
      HFILETYPE = CTYPE_TG
    END IF
END SELECT
!
IF (LEN_TRIM(HFILE)==0 .AND. LEN_TRIM(CFILE_ISBA)>0 .AND. LEN_TRIM(CTYPE)>0) THEN
  HFILE     = CFILE_ISBA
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
!
!! If no file name in the scheme namelist,
!! nor in NAM_SURF_ATM, look if ascii input files are present
!
SELECT CASE (HVAR)
  CASE ('WG     ','WGI    ')
    IF ( LEN_TRIM(CTYPE_HUG )>0       .AND. &
          LEN_TRIM(CFILE_HUG_SURF)>0   .AND. &
          LEN_TRIM(CFILE_HUG_ROOT)>0   .AND. &
          LEN_TRIM(CFILE_HUG_DEEP)>0         ) THEN 
       HFILETYPE = CTYPE_HUG 
    END IF
    IF (HVAR=='WGI    ' .AND. HFILETYPE=='ASCLLV') THEN
       OUNIF = .TRUE.
       IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_ISBA_CONF:READ_PREP_ISBA_CONF',1,ZHOOK_HANDLE)
       RETURN
    ENDIF
  CASE ('TG     ')
    IF ( LEN_TRIM(CTYPE_TG )>0       .AND. &
          LEN_TRIM(CFILE_TG_SURF)>0   .AND. &
          LEN_TRIM(CFILE_TG_ROOT)>0   .AND. &
          LEN_TRIM(CFILE_TG_DEEP)>0         ) THEN 
       HFILETYPE = CTYPE_TG 
    END IF
END SELECT
!
!-------------------------------------------------------------------------------
!
!* Is an uniform field prescribed?
!  ------------------------------
!
SELECT CASE (HVAR)
  CASE ('WG     ')
    OUNIF = (XHUG_SURF/=XUNDEF) .OR. (XHUG_ROOT/=XUNDEF) .OR. (XHUG_DEEP/=XUNDEF)
    IF (OUNIF .AND. (XHUG_SURF==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XHUG_SURF, XHUG_ROOT OR XHUG_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XHUG_SURF MUST BE SET')
    END IF
    IF (OUNIF .AND. (XHUG_ROOT==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XHUG_SURF, XHUG_ROOT OR XHUG_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XHUG_ROOT MUST BE SET')
    END IF
    IF (OUNIF .AND. (XHUG_DEEP==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XHUG_SURF, XHUG_ROOT OR XHUG_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XHUG_DEEP MUST BE SET')
    END IF
    !
      CASE ('WGI    ')
    OUNIF = (XHUGI_SURF/=XUNDEF) .OR. (XHUGI_ROOT/=XUNDEF) .OR. (XHUGI_DEEP/=XUNDEF)
    IF (OUNIF .AND. (XHUGI_SURF==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XHUGI_SURF, XHUGI_ROOT OR XHUGI_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XHUGI_SURF MUST BE SET')
    END IF
    IF (OUNIF .AND. (XHUGI_ROOT==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XHUGI_SURF, XHUGI_ROOT OR XHUGI_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XHUGI_ROOT MUST BE SET')
    END IF
    IF (OUNIF .AND. (XHUGI_DEEP==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XHUGI_SURF, XHUGI_ROOT OR XHUGI_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XHUGI_DEEP MUST BE SET')
    END IF
   !
  CASE ('TG     ')
    OUNIF = (XTG_SURF/=XUNDEF)  .OR. (XTG_ROOT/=XUNDEF)  .OR. (XTG_DEEP/=XUNDEF)
    IF (OUNIF .AND. (XTG_SURF==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XTG_SURF, XTG_ROOT OR XTG_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XTG_SURF MUST BE SET')
    END IF
    IF (OUNIF .AND. (XTG_ROOT==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XTG_SURF, XTG_ROOT OR XTG_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XTG_ROOT MUST BE SET')
    END IF
    IF (OUNIF .AND. (XTG_DEEP==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XTG_SURF, XTG_ROOT OR XTG_DEEP IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XTG_DEEP MUST BE SET')
    END IF
    !
  CASE ('SN_VEG ')
    OUNIF = (XWSNOW/=XUNDEF) .OR. (XTSNOW/=XUNDEF) .OR. (XRSNOW/=XUNDEF) .OR. (XASNOW/=XUNDEF)
    IF (OUNIF .AND. (XWSNOW==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XWSNOW, XTSNOW, XRSNOW OR XASNOW IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XWSNOW MUST BE SET')
    END IF
    IF (OUNIF .AND. (XTSNOW==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XWSNOW, XTSNOW, XRSNOW OR XASNOW IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XTSNOW MUST BE SET')
    END IF
    IF (OUNIF .AND. (XRSNOW==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XWSNOW, XTSNOW, XRSNOW OR XASNOW IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XRSNOW MUST BE SET')
    END IF
    IF (OUNIF .AND. (XASNOW==XUNDEF)) THEN
       WRITE(KLUOUT,*)'ONE OF XWSNOW, XTSNOW, XRSNOW OR XASNOW IS GIVEN'
       CALL ABOR1_SFX('READ_PREP_ISBA_CONF: XASNOW MUST BE SET')
    END IF
    !
END SELECT
IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_ISBA_CONF:READ_PREP_ISBA_CONF',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_PREP_ISBA_CONF
