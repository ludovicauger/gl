SUBROUTINE get_extra_top_levels(KSAT,NLEVELS,NPROFILES,LTRACER,&
 &                              KEXTRA_LEV,PPRES,PPROF)

!    *GET_EXTRA_TOP_LEVELS* - FILL PROFILE VALUES ABOVE THE IFS MODEL TOP
!     PURPOSE.
!     --------
!     FILLS THE TOP KEXTRA_LEV PROFILE LEVELS WITH VALUES TAKEN FROM
!     THE RTTOV REFERENCE PROFILE.
!
!     AUTHOR
!     ------
!        Niels Bormann, 21 Feb 2011
!
!=====================================================================

USE PARKIND1, ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MOD_CPARAM, ONLY : &
  & COEF     ,   &
  & NJPNAV

USE rttov_const, ONLY :  &
     & q_mixratio_to_ppmv  ,&
     & o3_mixratio_to_ppmv ,&
     & co2_mixratio_to_ppmv,&
     & n2o_mixratio_to_ppmv,&
     & ch4_mixratio_to_ppmv,&
     & gas_id_mixed,        &
     & gas_id_watervapour,  &
     & gas_id_ozone,        &
     & gas_id_co2,          &
     & gas_id_n2o,          &
     & gas_id_ch4

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSAT        ! Index of RTTOV coefs
INTEGER(KIND=JPIM), INTENT(IN) :: NLEVELS     ! Number of levels for PPROF
INTEGER(KIND=JPIM), INTENT(IN) :: NPROFILES   ! Number of profiles for PPROF
LOGICAL           , INTENT(IN) :: LTRACER(4)  ! Switches for gases
INTEGER(KIND=JPIM), INTENT(IN) :: KEXTRA_LEV  ! Number of extra levels required
REAL(KIND=JPRB), INTENT(OUT)   :: PPRES(nlevels,nprofiles) ! Pressures [hPa]
REAL(KIND=JPRB), INTENT(OUT)   :: PPROF(nlevels,njpnav+2,nprofiles) ! Profiles


INTEGER(KIND=JPIM) :: IPROF, ID

REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('GET_EXTRA_TOP_LEVELS',0,ZHOOK_HANDLE)

DO IPROF = 1, NPROFILES
  ! Pressure
  PPRES(1:KEXTRA_LEV,IPROF) = COEF(KSAT) % COEF % ref_prfl_p(1:KEXTRA_LEV)

  ! Temperature
  ID = COEF(KSAT) % COEF % fmv_gas_pos(gas_id_mixed)
  PPROF(1:KEXTRA_LEV,1,IPROF) = COEF(KSAT) % COEF % ref_prfl_t(1:KEXTRA_LEV,ID)

  ! Humidity
  ID = COEF(KSAT) % COEF % fmv_gas_pos(gas_id_watervapour)
  PPROF(1:KEXTRA_LEV,2,IPROF) = &
   &  COEF(KSAT) % COEF % ref_prfl_mr(1:KEXTRA_LEV,ID) / q_mixratio_to_ppmv

  ! Ozone
  IF( COEF(KSAT) % COEF % nozone > 0)THEN
    ID = COEF(KSAT) % COEF % fmv_gas_pos(gas_id_ozone)
    PPROF(1:KEXTRA_LEV,3,IPROF) = &
     &  COEF(KSAT) % COEF % ref_prfl_mr(1:KEXTRA_LEV,ID) / o3_mixratio_to_ppmv
  ENDIF

  ! Cloud variables
  PPROF(1:KEXTRA_LEV,4:6,IPROF) = 0.0_JPRB

  ! CO2
  IF( COEF(KSAT) % COEF % nco2 > 0 .and. LTRACER(1) )THEN
    ID = COEF(KSAT) % COEF % fmv_gas_pos(gas_id_co2)
    PPROF(1:KEXTRA_LEV,7,IPROF) = &
     &  COEF(KSAT) % COEF % ref_prfl_mr(1:KEXTRA_LEV,ID) / co2_mixratio_to_ppmv
  ENDIF

  ! N2O
  IF( COEF(KSAT) % COEF % nn2o > 0 .and. LTRACER(2))THEN
    ID = COEF(KSAT) % COEF % fmv_gas_pos(gas_id_n2o)
    PPROF(1:KEXTRA_LEV,8,IPROF) = &
     &  COEF(KSAT) % COEF % ref_prfl_mr(1:KEXTRA_LEV,ID) / n2o_mixratio_to_ppmv
  ENDIF

  ! CH4
  IF( COEF(KSAT) % COEF % nch4 > 0 .and. LTRACER(3))THEN
    ID = COEF(KSAT) % COEF % fmv_gas_pos(gas_id_ch4)
    PPROF(1:KEXTRA_LEV,9,IPROF) = &
     &  COEF(KSAT) % COEF % ref_prfl_mr(1:KEXTRA_LEV,ID) / ch4_mixratio_to_ppmv
  ENDIF

ENDDO


IF (LHOOK) CALL DR_HOOK('GET_EXTRA_TOP_LEVELS',1,ZHOOK_HANDLE)

END SUBROUTINE get_extra_top_levels
