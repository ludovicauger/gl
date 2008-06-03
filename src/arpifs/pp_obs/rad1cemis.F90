SUBROUTINE RAD1CEMIS(KOBS,K_ISERIES,K_ISATID,K_ISENSOR,PANGL,P_ZANGL,&
 & P_ZUF5,P_ZVF5,P_ZLS5,P_ZTS5,P_ZCI5,P_ZSN5,P_ZWS5,&
 & P_ZLAT,P_ZLON,K_IFOV,LDRADPP,K_ISUR_M,PBATS_VEG)
! ROUTINE.
! --------
!    RAD1CEMIS

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE SURFACE EMISSIVITY FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO ODB FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!     KOBS 
!     ISATID  - input satellite ID
!     ISENSOR - input satellite sensor indicator
!     PANGL - input satellite nadir angle (deg)
!     ZANGL - input satellite zenith angle (deg)
!     PU10- input model 10m wind U component
!     PV10- input model 10m wind V component
!     PLS - input model land/sea flag
!     PTS - input model skin temperature
!     PSN - input model snow cover
!     PWS - input model soil moisture
!     CI5 - input model ice fraction
!     P_ZLAT - observation latitude
!     P_ZLON - observation longitude
!     K_IFOV - field of view number

! OUTPUT.
! -------
!     ISUR_M- surface type     
!     PBATS_VEG-BATS vegetation type (only if emissivity atlases available)

! EXTERNALS.
! ----------
!    EMIS_IR,EMIS_MW

! AUTHOR.
! -------
! Tony McNally (aug 98)
! MODIFICATIONS
! Xu Li          00/05/23 : Add the handle of emissivity for VTPR 
! g kelly        00/08/23 : Add window chans for microwave emissivity   
! c koepken      00/10/17 : add ISATID as input arg. for EMIS_IR
!                00/11/06 : add IR emiss calculation (SSIREM) for VTPR
! c koepken      01/10/30 : do IR emiss computations for goes imager
! M Szyndel      15/08/03 : Added MSG
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! M Szyndel      01/03/05 : Added MSG-2, MTSAT,FY2C
! P Bauer, G Kelly, N Bormann  05/02/06 : Added AMSRE, SSMIS, TMI
! N Bormann      17/02/06 : METOP
! N Bormann      15/08/06 : Update LWP regressions for TMI, AMSRE, SSMIS
!                           use bias corrected radiances in these regressions
! V Guidard      23/02/07 : Add IASI (after A Collard)
! A Collard      07/11/06 : Add IASI
! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies        

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI
USE YOMDIMO  , ONLY : NMXTCH
USE YOMDB   
USE YOMVNMB  , ONLY : NVNUMB
USE YOMTVRAD , ONLY : MSENSOR_HIRS, MSENSOR_MSU, MSENSOR_SSU, &
 & MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_MHS, MSENSOR_CHANOFFL, &
 & MSENSOR_VTPR1, MSENSOR_VTPR2, MSENSOR_METEOSAT, &
 & MSENSOR_GOESIMG,MSENSOR_SSMI,MSENSOR_SSMIS,MSENSOR_AIRS, MEMIS_SW, &
 & MSENSOR_MTSATIMG, MSENSOR_VISSR, MSENSOR_AMSRE, MSENSOR_TMI, &
 & MSENSOR_MSG,MSENSOR_CHANCOUNT,MSENSOR_MSG_HR, MSENSOR_IASI
USE YOMEMIS , ONLY : LATLAS_AMSU, LDYN_AMSU, LSKIN_AMSU     ,&
 & LATLAS_SSMI, LDYN_SSMI, LSKIN_SSMI

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM)               :: K_ISERIES! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: K_ISATID ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: K_ISENSOR ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PANGL ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZANGL ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZUF5 ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZVF5 ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZLS5 ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZTS5 ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZCI5 ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZSN5 ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: P_ZWS5 ! UNDETERMINED INTENT
REAL(KIND=JPRB), INTENT(IN)      :: P_ZLAT
REAL(KIND=JPRB), INTENT(IN)      :: P_ZLON
INTEGER(KIND=JPIM), INTENT(IN)   :: K_IFOV
LOGICAL           ,INTENT(IN)    :: LDRADPP 
INTEGER(KIND=JPIM)               :: K_ISUR_M ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBATS_VEG
REAL(KIND=JPRB), DIMENSION ( 7) :: ZTB_SSMI
REAL(KIND=JPRB), DIMENSION (24) :: ZTB_SSMIS
REAL(KIND=JPRB), DIMENSION (12) :: ZTB_AMSRE
REAL(KIND=JPRB), DIMENSION (9)  :: ZTB_TMI
REAL(KIND=JPRB) :: Z23R,Z31R,Z50R,Z89R,ZLWP

REAL(KIND=JPRB) :: ZEMIS(NMXTCH)
REAL(KIND=JPRB) :: ZZEMIS(NMXTCH)
INTEGER(KIND=JPIM)   :: IPFOV

INTEGER(KIND=JPIM) :: ICHAN, INN, JBODY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "emis_ir.intfb.h"
#include "emis_mw.intfb.h"
#include "emis_mw_n.intfb.h"
#include "emis_mw_atlas.intfb.h"

#include "fcobs.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('RAD1CEMIS',0,ZHOOK_HANDLE)
K_ISUR_M = 0
ZLWP   = 0.0_JPRB
IPFOV=K_IFOV

IF(       K_ISENSOR == MSENSOR_MSU  .OR. K_ISENSOR == MSENSOR_AMSUA &
   & .OR. K_ISENSOR == MSENSOR_SSMI .OR. K_ISENSOR == MSENSOR_SSMIS &
   & .OR. K_ISENSOR == MSENSOR_AMSUB.OR. K_ISENSOR == MSENSOR_MHS &
   & .OR. K_ISENSOR == MSENSOR_TMI  .OR. K_ISENSOR == MSENSOR_AMSRE) THEN  

  IF( MEMIS_SW == 1 ) THEN
    Z23R = 270._JPRB
    Z31R = 270._JPRB
    Z50R = 270._JPRB
    Z89R = 270._JPRB 

    IF(K_ISENSOR == MSENSOR_MSU .OR. K_ISENSOR == MSENSOR_AMSUA ) THEN
       DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   !loop body entries (20ir/4mw)
          IF(ROBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
             ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
             IF(ICHAN == 1  ) Z23R = ROBODY(JBODY,MDBVAR)
             IF(ICHAN == 2  ) Z31R = ROBODY(JBODY,MDBVAR)
             IF(ICHAN == 3  ) Z50R = ROBODY(JBODY,MDBVAR)
             IF(K_ISENSOR == MSENSOR_MSU   .AND. ICHAN ==  4 ) Z89R = ROBODY(JBODY,MDBVAR)
             IF(K_ISENSOR == MSENSOR_AMSUA .AND. ICHAN == 15 ) Z89R = ROBODY(JBODY,MDBVAR)
          ENDIF
       ENDDO
    ENDIF

    CALL EMIS_MW_N (K_ISENSOR,PANGL,P_ZLS5,P_ZTS5,P_ZSN5,P_ZWS5,P_ZCI5,&
                  & Z23R,Z31R,Z50R,Z89R,K_ISUR_M,ZEMIS)  
   IF (      ( ( K_ISENSOR == MSENSOR_AMSUA .OR. K_ISENSOR == MSENSOR_AMSUB  &
     &                                       .OR. K_ISENSOR == MSENSOR_MHS   )&
     &         .AND.( LDYN_AMSU .OR. LATLAS_AMSU .OR. LSKIN_AMSU ) )          &
     &   .OR. ( ( K_ISENSOR == MSENSOR_SSMI )                                &
     &         .AND.( LDYN_SSMI .OR. LATLAS_SSMI .OR. LSKIN_SSMI ) )  ) THEN
      ! get emissivity from an atlas
      CALL EMIS_MW_ATLAS (K_ISENSOR,P_ZLS5,P_ZCI5,P_ZLAT,P_ZLON,P_ZANGL,&
       & IPFOV,ZZEMIS,PBATS_VEG) 
    ELSE
      ZZEMIS = 0.0_JPRB
    ENDIF


!* SSM/I Cloud and Rain detection     
    IF(K_ISENSOR == MSENSOR_SSMI) THEN
      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   !loop body entries (7mw)
        IF(ROBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
          ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
          IF(ICHAN >= 1 .AND. ICHAN <= 7) ZTB_SSMI (ICHAN) = ROBODY(JBODY,MDBVAR)
        ENDIF
      ENDDO
      IF (ZTB_SSMI (4) - ZTB_SSMI (5) < 40.0) K_ISUR_M = 11
      IF (P_ZLS5 < 0.01_JPRB) THEN 
        IF (ZTB_SSMI (3) < 280.0_JPRB .AND. ZTB_SSMI (4) < 280.0_JPRB) THEN
          ZLWP = 4.2993 + 0.399635 * LOG(280.0 - ZTB_SSMI (3)) &
           &            - 1.406920 * LOG(280.0 - ZTB_SSMI (4))  
          IF (ZLWP > 0.01_JPRB) K_ISUR_M = 10
        ELSE
          ZLWP=RMDI
        ENDIF
        SATHDR(KOBS,MDB_CLDPTOP1_AT_ATOVS) = ZLWP
      ENDIF
      IF (P_ZLS5 >= 0.01_JPRB .OR. P_ZCI5 >= 0.01_JPRB) K_ISUR_M = 12
    ENDIF
 
!* SSMIS Cloud and Rain detection     
    IF(K_ISENSOR == MSENSOR_SSMIS) THEN
      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   !loop body entries (7mw)
        IF(ROBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
          ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
          IF(ICHAN >= 1 .AND. ICHAN <= 24) &
           &  ZTB_SSMIS (ICHAN) = ROBODY(JBODY,MDBVAR) 
        ENDIF
      ENDDO
      ZTB_SSMIS(14) = ZTB_SSMIS(14) - 1.8_JPRB   ! Fixed ad-hoc bcor
      ZTB_SSMIS(16) = ZTB_SSMIS(16) - 0.0_JPRB
      IF (P_ZLS5 < 0.01_JPRB) THEN 

        IF (ZTB_SSMIS (16) - ZTB_SSMIS (15) < 40.0) K_ISUR_M = 11

        ! Use LWP regressions from simulations
        IF (ZTB_SSMIS (14) < 280.0_JPRB .AND. ZTB_SSMIS (16) < 280.0_JPRB) THEN
          ZLWP = 4.5367 + 0.4768 * LOG(280.0 - ZTB_SSMIS (14)) &
           &            - 1.5442 * LOG(280.0 - ZTB_SSMIS (16))
          IF (ZLWP > 0.015_JPRB) K_ISUR_M = 10 ! note: effect tighter than SSMI
          IF (ZLWP > 0.3_JPRB)   K_ISUR_M = 13         
        ELSE
          ZLWP=RMDI
        ENDIF
        SATHDR(KOBS,MDB_CLDPTOP1_AT_ATOVS) = ZLWP
!      ELSE
        ! No rain or cloud check over land currently
        ! Amsu-A does  (TB_23.8GHz - TB_52.8GHz) > 3.0     
      ENDIF
      IF (P_ZCI5 >= 0.01_JPRB) K_ISUR_M = 12
    ENDIF
     
!* AMSR-E Cloud and Rain detection     
    IF(K_ISENSOR == MSENSOR_AMSRE) THEN
       DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   
          IF(ROBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
             ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
             IF(ICHAN >= 1 .AND. ICHAN <= 12) &
              & ZTB_AMSRE(ICHAN) = ROBODY(JBODY,MDBVAR)
          ENDIF
      ENDDO
 
      ZTB_AMSRE(7) = ZTB_AMSRE(7) + 0.2_JPRB   ! Fixed ad-hoc bcor
      ZTB_AMSRE(9) = ZTB_AMSRE(9) + 2.8_JPRB

      ! Use LWP regressions from simulations
      IF (P_ZLS5 < 0.01_JPRB) THEN 
        IF (ZTB_AMSRE (9) - ZTB_AMSRE (10) < 40.0) K_ISUR_M = 11

        ! Use LWP regressions from simulations
        IF (ZTB_AMSRE (7) < 280.0_JPRB .AND. ZTB_AMSRE (9) < 280.0_JPRB) THEN
          ZLWP = 4.2405 + 0.6027 * LOG(280.0 - ZTB_AMSRE (7)) &
           &            - 1.6150 * LOG(280.0 - ZTB_AMSRE (9)) 
          IF (ZLWP > 0.015_JPRB) K_ISUR_M = 10 ! note: effect tighter than SSMI
        ELSE
          ZLWP=RMDI
        ENDIF
        SATHDR(KOBS,MDB_CLDPTOP1_AT_ATOVS) = ZLWP
      ENDIF
      IF (P_ZCI5 >= 0.01_JPRB) K_ISUR_M = 12
    ENDIF

!* TMI Cloud and Rain detection     
    IF(K_ISENSOR == MSENSOR_TMI) THEN
       DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   
          IF(ROBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
             ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
             IF(ICHAN >= 1 .AND. ICHAN <= 9) &
              & ZTB_TMI(ICHAN) = ROBODY(JBODY,MDBVAR)
          ENDIF
      ENDDO
  
      ZTB_TMI(5) = ZTB_TMI(5) + 1.8_JPRB   ! Fixed ad-hoc bcor
      ZTB_TMI(6) = ZTB_TMI(6) + 3.4_JPRB  
  
      IF (P_ZLS5 < 0.01_JPRB) THEN

        IF (ZTB_TMI (6) - ZTB_TMI (7) < 40.0) K_ISUR_M = 11

        ! Use LWP regressions from simulations
        IF (ZTB_TMI (5) < 280.0_JPRB .AND. ZTB_TMI (6) < 280.0_JPRB) THEN
          ZLWP = 3.9291 + 0.6112 * LOG(280.0 - ZTB_TMI (5)) &
           &            - 1.5461 * LOG(280.0 - ZTB_TMI (6))           
          IF (ZLWP > 0.015_JPRB) K_ISUR_M = 10 ! note: effect tighter than SSMI
        ELSE
          ZLWP=RMDI
        ENDIF
        SATHDR(KOBS,MDB_CLDPTOP1_AT_ATOVS) = ZLWP
      ENDIF
      IF (P_ZCI5 >= 0.01_JPRB) K_ISUR_M = 12
    ENDIF
  ELSE
    CALL EMIS_MW (K_ISENSOR,PANGL,P_ZLS5,P_ZTS5,P_ZSN5,P_ZWS5,P_ZCI5,ZEMIS)

  ENDIF

ELSEIF (K_ISENSOR == MSENSOR_HIRS .OR. K_ISENSOR == MSENSOR_MSG .OR. &
   & K_ISENSOR == MSENSOR_METEOSAT .OR. K_ISENSOR == MSENSOR_GOESIMG .OR. &
   & K_ISENSOR == MSENSOR_MTSATIMG .OR. K_ISENSOR == MSENSOR_VISSR .OR. &
   & K_ISENSOR == MSENSOR_VTPR1 .OR. K_ISENSOR == MSENSOR_VTPR2 .OR. &
   & K_ISENSOR == MSENSOR_MSG_HR ) THEN  

  CALL EMIS_IR(K_ISERIES,K_ISATID,K_ISENSOR,&
   & PANGL,&
   & P_ZANGL,&
   & P_ZUF5,&
   & P_ZVF5,&
   & P_ZLS5,&
   & P_ZTS5,&
   & P_ZSN5,&
   & P_ZWS5,&
   & ZEMIS    )  
 
ELSEIF (K_ISENSOR == MSENSOR_AIRS .OR. K_ISENSOR == MSENSOR_IASI) THEN

! AIRS and IASI emissivity calculations dummied for now
 
ELSEIF (K_ISENSOR == MSENSOR_SSU) THEN

! no need for an SSU emissivity calculation

ELSE
  write(0,*)'***Error in RAD1CEMIS: UNRECOGNIZED SENSOR INDICATOR=',K_ISENSOR
  CALL ABOR1('UNRECOGNIZED SENSOR INDICATOR')
ENDIF

DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   !loop body entries (20ir/4mw)
  ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
  IF(LDRADPP) ICHAN=ICHAN-MSENSOR_CHANOFFL(K_ISENSOR)

  IF(       K_ISENSOR == MSENSOR_HIRS     .OR. K_ISENSOR == MSENSOR_MSU      &
     & .OR. K_ISENSOR == MSENSOR_AMSUA    .OR. K_ISENSOR == MSENSOR_AMSUB    &
     & .OR. K_ISENSOR == MSENSOR_MHS                                         &
     & .OR. K_ISENSOR == MSENSOR_SSMI     .OR. K_ISENSOR == MSENSOR_SSMIS    &
     & .OR. K_ISENSOR == MSENSOR_AMSRE    .OR. K_ISENSOR == MSENSOR_TMI      &
     & .OR. K_ISENSOR == MSENSOR_VTPR1    .OR. K_ISENSOR == MSENSOR_VTPR2    &
     & .OR. K_ISENSOR == MSENSOR_METEOSAT .OR. K_ISENSOR == MSENSOR_MSG      &
     & .OR. K_ISENSOR == MSENSOR_MSG_HR   .OR. K_ISENSOR == MSENSOR_MTSATIMG &
     & .OR. K_ISENSOR == MSENSOR_VISSR    .OR. K_ISENSOR == MSENSOR_GOESIMG  &
     &  ) THEN
    DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(K_ISENSOR))
      ENDIF
    ENDDO
  ELSEIF(K_ISENSOR == MSENSOR_AIRS .OR. K_ISENSOR == MSENSOR_IASI) THEN

    ROBODY(JBODY,MDBPER) = 0.0_JPRB  ! should activate ISEM in RTTOV

  ELSEIF(K_ISENSOR == MSENSOR_SSU) THEN

    DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = 1.0_JPRB   
      ENDIF
    ENDDO

  ENDIF

  IF (      ( ( K_ISENSOR == MSENSOR_AMSUA .OR. K_ISENSOR == MSENSOR_AMSUB  &
     &                                       .OR. K_ISENSOR == MSENSOR_MHS   )&
     &         .AND.( LDYN_AMSU .OR. LATLAS_AMSU .OR. LSKIN_AMSU ) )          &
     &   .OR. ( ( K_ISENSOR == MSENSOR_SSMI )                                &
     &         .AND.( LDYN_SSMI .OR. LATLAS_SSMI .OR. LSKIN_SSMI ) )  ) THEN
      ! save emissivity from an atlas
    DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        SATBODY(JBODY,MDB_MWEMIS_ATLAS1) = &
         &                    ZZEMIS(INN+MSENSOR_CHANOFFL(K_ISENSOR))
      ENDIF
    ENDDO
 ENDIF


ENDDO

IF (LHOOK) CALL DR_HOOK('RAD1CEMIS',1,ZHOOK_HANDLE)
END SUBROUTINE RAD1CEMIS
