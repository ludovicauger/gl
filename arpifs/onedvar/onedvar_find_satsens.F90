SUBROUTINE ONEDVAR_FIND_SATSENS( KBUFR_ID, KSATSENS_ID, KSTREAM1D)

!**** 1D-Var in clouds/precipitation for SSM/I radiances

! Given a satellite BUFR ID, retrieve information from the onedvar
! satellite lookup table. 

!   KSATSENSID  - The index of this satellite in the table (0 = not found)
!   KSTREAM1D   - The 1DVar stream assigned to this satellite

! 01-Mar-2007  A.Geer      : First implementation
! 06-Nov-2007  S.Saarinen  : Exit search loop when the 1st occurence found

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK, ONLY: LHOOK, DR_HOOK
USE YOMONEDVAR, ONLY: ONEDVAR_ID, N_SATSENS

IMPLICIT NONE                         

INTEGER (KIND=JPIM), INTENT (IN) :: KBUFR_ID     ! BUFR ID
INTEGER (KIND=JPIM), INTENT (OUT) :: KSATSENS_ID ! Index to onedvar table
INTEGER (KIND=JPIM), INTENT (OUT), OPTIONAL :: KSTREAM1D ! 1DVar Stream

INTEGER (KIND=JPIM) :: JSAT
REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_FIND_SATSENS',0,ZHOOK_HANDLE)
      
KSATSENS_ID=0
LOOP: DO JSAT= 1, N_SATSENS
  IF (ONEDVAR_ID(JSAT)%BUFR_ID == KBUFR_ID) THEN
    KSATSENS_ID=JSAT
    IF (PRESENT(KSTREAM1D)) THEN 
      KSTREAM1D = ONEDVAR_ID(KSATSENS_ID)%STREAM1D
    ENDIF
    EXIT LOOP
  ENDIF
ENDDO LOOP

IF (LHOOK) CALL DR_HOOK('ONEDVAR_FIND_SATSENS',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_FIND_SATSENS
