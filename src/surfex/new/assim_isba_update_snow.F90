!depfile:assim_isba_update_snow.F90
MODULE MODI_ASSIM_ISBA_UPDATE_SNOW
INTERFACE
SUBROUTINE ASSIM_ISBA_UPDATE_SNOW(YPROGRAM, KI, PSWE, PSWE_ORIG, LINITSNOW, LINC, HTEST )
 CHARACTER(LEN=6),    INTENT(IN)    :: YPROGRAM  ! program calling surf. schemes
 INTEGER,             INTENT(IN)    :: KI
 REAL, DIMENSION(KI), INTENT(IN)    :: PSWE
 REAL, DIMENSION(KI), INTENT(INOUT) :: PSWE_ORIG
 LOGICAL,             INTENT(IN)    :: LINITSNOW
 LOGICAL,             INTENT(IN)    :: LINC
 CHARACTER(LEN=2),    INTENT(IN)    :: HTEST ! must be equal to 'OK'
 END SUBROUTINE ASSIM_ISBA_UPDATE_SNOW
END INTERFACE
END MODULE MODI_ASSIM_ISBA_UPDATE_SNOW
SUBROUTINE ASSIM_ISBA_UPDATE_SNOW(YPROGRAM, KI, PSWE, PSWE_ORIG, LINITSNOW, LINC, HTEST )

! ------------------------------------------------------------------------------------------
!  *****************************************************************************************
!
!  Routine to update snow field for ISBA
!
!
! ******************************************************************************************
! ------------------------------------------------------------------------------------------
#ifdef LFI
 USE MODD_IO_SURF_LFI, ONLY : CFILEIN_LFI,CFILEOUT_LFI
#endif
 USE MODN_IO_OFFLINE,  ONLY : CPREPFILE
 USE YOMHOOK,          ONLY : LHOOK,DR_HOOK
 USE PARKIND1,         ONLY : JPRB
!TA  USE MODD_CSTS,        ONLY : XTT
!TA  USE MODD_SURF_PAR,    ONLY : XUNDEF
!
! USE MODI_ABOR1_SFX
 USE MODI_INIT_IO_SURF_n 
 USE MODI_READ_SURF 
 USE MODI_END_IO_SURF_n
! USE MODI_IO_BUFF_CLEAN_n
 USE MODI_FLAG_UPDATE
 USE MODI_WRITE_SURF

!
 IMPLICIT NONE
 CHARACTER(LEN=6),    INTENT(IN)    :: YPROGRAM  ! program calling surf. schemes
 INTEGER,             INTENT(IN)    :: KI
 REAL, DIMENSION(KI), INTENT(IN)    :: PSWE
 REAL, DIMENSION(KI), INTENT(INOUT) :: PSWE_ORIG
 LOGICAL,             INTENT(IN)    :: LINITSNOW
 LOGICAL,             INTENT(IN)    :: LINC
 CHARACTER(LEN=2),    INTENT(IN)    :: HTEST     ! must be equal to 'OK'
!
!    Declarations of local variables
!
 REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
 CHARACTER(LEN=10)                 :: YVAR    ! Name of the prognostic variable (in LFI file)
 CHARACTER(LEN=100)                :: YPREFIX ! Prefix of the prognostic variable  (in LFI file)
 INTEGER                           :: IRESP
 REAL, DIMENSION(KI)               :: ZSWE     ! Snow before update
 REAL, DIMENSION(KI)               :: ZSWEINC
!TA  REAL, DIMENSION(KI)               :: PTS
!
!
! ----------------------------------------------------------------------------------
!
 IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_UPDATE_SNOW',0,ZHOOK_HANDLE)
 
 IF (HTEST/='OK') THEN
   CALL ABOR1_SFX('ASSIM_ISBA_n: FATAL ERROR DURING ARGUMENT TRANSFER')
 END IF

 IF ( LINITSNOW ) THEN
   !   read initial snow before update
#ifdef LFI
   CFILEIN_LFI = CPREPFILE        ! input PREP file (surface fields)
#endif
   CALL INIT_IO_SURF_n(YPROGRAM,'NATURE','SURF  ','READ ')
   CALL READ_SURF(YPROGRAM,'WSNOW_VEG1',ZSWE,  IRESP)
!TA   CALL READ_SURF(YPROGRAM,'TG1',       PTS,   IRESP)
   CALL END_IO_SURF_n(YPROGRAM)
   CALL IO_BUFF_CLEAN_n

   PSWE_ORIG=ZSWE

   ZSWE=PSWE
!TA   ! Set snow=0 where 1. guess = 0 and Ts>0, to avoid that the snow analysis introduce snow where it is no snow.
!TA   WHERE ( PSWE(:)/=XUNDEF .AND. PSWE(:)<1.0E-10 .AND. PTS(:)>XTT )
!TA      ZSWE(:)   = 0.0
!TA   END WHERE
 ENDIF


 ! Update snow
 IF ( LINC ) THEN

   ! If we only do second step, we must set working SWE as input SWE
   IF ( .NOT. LINITSNOW ) THEN
     ZSWE=PSWE
   ENDIF
 
   ! Calculate increments
   ZSWEINC(:) = ZSWE(:) - PSWE_ORIG(:)
   WRITE(*,'("  SURFRESERV.NEIGE - min, mean, max: ",3E13.4)') MINVAL(ZSWE),MAXVAL(ZSWE),SUM(ZSWE)/KI
   WRITE(*,*) 'Mean SN increments over NATURE ',SUM(ZSWEINC)/KI
 ENDIF

 ! Write updated snow
 !
#ifdef LFI
 CFILEOUT_LFI=CPREPFILE
#endif
 CALL FLAG_UPDATE(.FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.)
 CALL INIT_IO_SURF_n(YPROGRAM,'NATURE','SURF  ','WRITE')

 YVAR='WSNOW_VEG1'
 YPREFIX='X_Y_WSNOW_VEG1 (kg/m2)                            '
 CALL WRITE_SURF(YPROGRAM,YVAR,ZSWE,IRESP,HCOMMENT=YPREFIX)

 CALL END_IO_SURF_n(YPROGRAM)
 CALL IO_BUFF_CLEAN_n

!
! -------------------------------------------------------------------------------------
 IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_UPDATE_SNOW',1,ZHOOK_HANDLE)
 END SUBROUTINE ASSIM_ISBA_UPDATE_SNOW
