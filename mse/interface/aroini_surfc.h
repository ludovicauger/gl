INTERFACE
SUBROUTINE AROINI_SURFC (KSV, KSWB, PCO2, PMU0, PDIR_ALB, PSCA_ALB, PEMIS, &
                       & PTSRAD, PSW_BANDS, OMCC03, PITM, LDOUT, CDINIT)
USE PARKIND1, ONLY : JPRB, JPIM
IMPLICIT NONE
INTEGER(KIND=JPIM),  INTENT(IN),  OPTIONAL         :: KSV                               ! number of passiv scalars for chemical scheme
INTEGER(KIND=JPIM),  INTENT(IN),  OPTIONAL         :: KSWB                              ! number of SW bands
REAL(KIND=JPRB),     INTENT(IN),  OPTIONAL         :: PCO2                              ! CO2 concentration (kg/kg)
REAL(KIND=JPRB),     INTENT(IN),  OPTIONAL, TARGET :: PMU0      (:)   !   (NGPTOT)      ! cos of zenithal angle at t  +dt
REAL(KIND=JPRB),     INTENT(OUT), OPTIONAL         :: PDIR_ALB  (:,:) !   (NGPTOT,KSWB) ! direct albedo for each band
REAL(KIND=JPRB),     INTENT(OUT), OPTIONAL         :: PSCA_ALB  (:,:) !   (NGPTOT,KSWB) ! diffuse albedo for each band
REAL(KIND=JPRB),     INTENT(OUT), OPTIONAL         :: PEMIS     (:)   !   (NGPTOT)      ! emissivity
REAL(KIND=JPRB),     INTENT(OUT), OPTIONAL         :: PTSRAD    (:)   !   (NGPTOT)      ! radiative temperature
REAL(KIND=JPRB),     INTENT(IN),  OPTIONAL, TARGET :: PSW_BANDS (:)   !   (KSWB)        ! centers of spectral bands
REAL(KIND=JPRB),     INTENT(OUT), OPTIONAL         :: PITM      (:)   !   (NGPTOT)      ! land-sea mask
LOGICAL,             INTENT(IN),  OPTIONAL         :: OMCC03                            ! Oceanic variables are given by the coupler
LOGICAL,             INTENT(IN),  OPTIONAL         :: LDOUT
CHARACTER (LEN=*),   INTENT(IN),  OPTIONAL         :: CDINIT
END SUBROUTINE
END INTERFACE
