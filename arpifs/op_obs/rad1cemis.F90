SUBROUTINE RAD1CEMIS(ROBODY,SATHDR,SATBODY, & 
                   & KOBS,K_ISENSOR,PANGL,P_ZANGL,&
 & P_ZLS5,P_ZTS5,P_ZCI5,P_ZSN5,P_ZWS5,&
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
!    EMIS_IR,EMIS_MW, EMISKF_ESTIMATE_EMISSIVITY

! AUTHOR.
! -------
! Tony McNally (aug 98)

! MODIFICATIONS
! -------------
! c koepken      01/10/30 : do IR emiss computations for goes imager
! M Szyndel      15/08/03 : Added MSG
! M.Hamrud      01-Oct-2003 CY28 Cleaning
! M Szyndel      01/03/05 : Added MSG-2, MTSAT,FY2C
! P Bauer, G Kelly, N Bormann  05/02/06 : Added AMSRE, SSMIS, TMI
! N Bormann      17/02/06 : METOP
! N Bormann      15/08/06 : Update LWP regressions for TMI, AMSRE, SSMIS
!                           use bias corrected radiances in these regressions
! V Guidard      23/02/07 : Add IASI (after A Collard)
! A Collard      07/11/06 : Add IASI
! Tony Mc        07/10/11 : Add CRIS
! A Geer         17/09/07 : Move MW imager LWP regressions to shared function
! F Karbou, N Bormann   09/05/07 : to calculate land emissivities at mw frequencies 
! A Geer          9/01/09 : Minor change to MW imager LWP regression function interface      
! B Krzeminski   29-Jan-2009 : added mw land emissivity estimations from Kalman Filter atlas
! W Bell         05/02/09 : Add Windsat      
! Q Lu                  11/03/09 : Add fy3a IRAS, MWTS, MWHS, MWRI 
! N Bormann      22/03/11 : Add ATMS
! LF Meunier     22/08/12 : Store PBATS vegetation type in ODB
! LF Meunier, P Chambon 21/11/13 :  Add SAPHIR
! N Bormann      05/02/14 : Store emissivity error estimate from atlas in ODB
! C. Lupu        19/11/14 : Updates to sensors and platform lists from rttov_consts
! P. Chambon     17/09/15 : Add GMI
! V. Guidard     23/09/15 : Add AHI
! J. Letertre-Danczak 12/10/15 : Add AHI
! F Suzat        12/02/16 : Add MWHS2
! V. Guidard     10/10/16 : Add IASI
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMO  , ONLY : NMXTCH
USE YOMSATS  , ONLY : MSENSOR_CHANOFFL, MSENSOR_CHANCOUNT,MSENSOR_MSG_HR, &
 & IASICHAN_BACK
USE RTTOV_CONST, ONLY : INST_ID_HIRS, INST_ID_MSU, INST_ID_SSU, &
 & INST_ID_IRAS, INST_ID_MWTS, INST_ID_MWHS,INST_ID_MWRI,   &
 & INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS,  &
 & INST_ID_VTPR1, INST_ID_VTPR2, INST_ID_MVIRI, &
 & INST_ID_GOESIM, INST_ID_SSMI, INST_ID_SSMIS, INST_ID_AIRS, &
 & INST_ID_MTSATIM, INST_ID_VISSR, INST_ID_AMSRE, INST_ID_TMI, &
 & INST_ID_SEVIRI, INST_ID_IASI, &
 & INST_ID_WINDSAT, INST_ID_ATMS, INST_ID_SAPHIR, INST_ID_CRIS, &
 & INST_ID_MWTS2, INST_ID_AHI, INST_ID_GMI, INST_ID_MWHS2, &
 & INST_ID_AMSR2, INST_ID_MTVZAGY
USE YOMEMIS , ONLY : LATLAS_EMIS, LDYN_EMIS, LDYN_TSKIN, RLSTH
USE YOMCT0   , ONLY : LECMWF
USE SATS_MIX , ONLY : MEMIS_SW
USE VARNO_MODULE, ONLY : VARNO
USE DBASE_VIEW_MOD, ONLY: DBASE_VIEW

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(DBASE_VIEW), INTENT(INOUT)  :: ROBODY,SATHDR,SATBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_ISENSOR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PANGL
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZANGL
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZLS5
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZTS5
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZCI5
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZSN5
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZWS5
REAL(KIND=JPRB), INTENT(IN)      :: P_ZLAT
REAL(KIND=JPRB), INTENT(IN)      :: P_ZLON
INTEGER(KIND=JPIM), INTENT(IN)   :: K_IFOV
LOGICAL           ,INTENT(IN)    :: LDRADPP 
INTEGER(KIND=JPIM),INTENT(OUT)   :: K_ISUR_M
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBATS_VEG

!-----------------------------------------------------------------------------

REAL(KIND=JPRB) :: Z23R,Z31R,Z50R,Z89R,ZLWP
REAL(KIND=JPRB) :: ZEKF, ZEKF_ERR
REAL(KIND=JPRB) :: ZEMIS(NMXTCH)
REAL(KIND=JPRB) :: ZZEMIS(NMXTCH)
INTEGER(KIND=JPIM)   :: IPFOV

INTEGER(KIND=JPIM) :: ICHAN, INN, JBODY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "emis_atlas.intfb.h"
#include "emis_ir.intfb.h"
#include "emis_mw.intfb.h"
#include "emis_mw_n.intfb.h"

#include "fcobs.func.h"

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAD1CEMIS',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

K_ISUR_M = 0
ZLWP   = 0.0_JPRB
IPFOV=K_IFOV


! Atlas emissivities over land

IF ( P_ZLS5 > RLSTH &
   &    .AND. (LDYN_EMIS(K_ISENSOR) .OR. LDYN_TSKIN(K_ISENSOR) &
   &           .OR. LATLAS_EMIS(K_ISENSOR )) ) THEN 

  IF (LECMWF) THEN

    ! Estimate emissivities from Kalman Filter atlas and store them
    ! in emis_atlas@atovs_body (can return ZEKF = RMDI in some cases!).

    DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1
      ICHAN = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
      CALL EMISKF_ESTIMATE_EMISSIVITY ( K_ISENSOR, P_ZLON, P_ZLAT, ICHAN, P_ZANGL, ZEKF, ZEKF_ERR )
      SATBODY%DATA(JBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) = ZEKF
      SATBODY%DATA(JBODY,SATBODY%EMIS_ATLAS_ERROR_AT_RADIANCE_BODY) = ZEKF_ERR
    ENDDO

  ELSE

    CALL EMIS_ATLAS (K_ISENSOR,P_ZLAT,P_ZLON,P_ZANGL,&
     & IPFOV,ZZEMIS,PBATS_VEG) 

    IF (K_ISENSOR == INST_ID_IASI) THEN

      DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1
        ICHAN = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) !chan # from body
        IF(LDRADPP) ICHAN=ICHAN-MSENSOR_CHANOFFL(K_ISENSOR)
        DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
          IF(INN == IASICHAN_BACK(ICHAN)) THEN !chan # eq chan # from body
            SATBODY%DATA(JBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) = &
             &                    ZZEMIS(INN+MSENSOR_CHANOFFL(K_ISENSOR))
          ENDIF
        ENDDO
      ENDDO

    ELSE

      DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1   
        ICHAN = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) !chan # from body
        IF(LDRADPP) ICHAN=ICHAN-MSENSOR_CHANOFFL(K_ISENSOR)
        DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
          IF(INN == ICHAN) THEN !chan # eq chan # from body
            SATBODY%DATA(JBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) = &
             &                    ZZEMIS(INN+MSENSOR_CHANOFFL(K_ISENSOR))
          ENDIF
        ENDDO
      ENDDO

    ENDIF

    ! Store BATS climatology in ODB typesurf@radiance
    SATHDR%DATA(KOBS,SATHDR%TYPESURF_AT_RADIANCE) = NINT(PBATS_VEG)

  ENDIF

ENDIF

! Microwave emissivities and cloud/rain detection

IF(       K_ISENSOR == INST_ID_MSU  .OR. K_ISENSOR == INST_ID_AMSUA &
   & .OR. K_ISENSOR == INST_ID_MWTS .OR. K_ISENSOR == INST_ID_MWHS  &
   & .OR. K_ISENSOR == INST_ID_MWRI .OR. K_ISENSOR == INST_ID_ATMS  &
   & .OR. K_ISENSOR == INST_ID_SSMI .OR. K_ISENSOR == INST_ID_SSMIS &
   & .OR. K_ISENSOR == INST_ID_AMSUB.OR. K_ISENSOR == INST_ID_MHS &
   & .OR. K_ISENSOR == INST_ID_TMI  .OR. K_ISENSOR == INST_ID_AMSRE &
   & .OR. K_ISENSOR == INST_ID_SAPHIR .OR. K_ISENSOR == INST_ID_WINDSAT &
   & .OR. K_ISENSOR == INST_ID_MWTS2 .OR. K_ISENSOR == INST_ID_GMI  &
   & .OR. K_ISENSOR == INST_ID_MWHS2 .OR. K_ISENSOR == INST_ID_AMSR2 &
   & .OR. K_ISENSOR == INST_ID_MTVZAGY ) THEN  

  IF( MEMIS_SW == 1 ) THEN
    Z23R = 270._JPRB
    Z31R = 270._JPRB
    Z50R = 270._JPRB
    Z89R = 270._JPRB 

    IF(K_ISENSOR == INST_ID_MSU .OR. K_ISENSOR == INST_ID_AMSUA  &
     & .OR. K_ISENSOR == INST_ID_MWTS .OR. K_ISENSOR == INST_ID_ATMS) THEN
       DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1   !loop body entries (20ir/4mw)
          IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN
             ICHAN = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) !chan # from body
             IF(ICHAN == 1  ) Z23R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
             IF(ICHAN == 2  ) Z31R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
             IF(ICHAN == 3  ) Z50R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
             IF(K_ISENSOR == INST_ID_MSU   .AND. ICHAN ==  4 ) Z89R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
             IF(K_ISENSOR == INST_ID_AMSUA .AND. ICHAN == 15 ) Z89R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
             IF(K_ISENSOR == INST_ID_MWTS  .AND. ICHAN ==  4 ) Z89R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
             IF(K_ISENSOR == INST_ID_ATMS  .AND. ICHAN == 16 ) Z89R = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
          ENDIF
       ENDDO
    ENDIF

    CALL EMIS_MW_N (K_ISENSOR,PANGL,P_ZLS5,P_ZTS5,P_ZSN5,P_ZWS5,P_ZCI5,&
                  & Z23R,Z31R,Z50R,Z89R,K_ISUR_M,ZEMIS)  
 
  ELSE
    CALL EMIS_MW (K_ISENSOR,P_ZLS5,P_ZTS5,P_ZSN5,P_ZWS5,P_ZCI5,ZEMIS)

  ENDIF

  ! IR emissivities

ELSEIF (K_ISENSOR == INST_ID_HIRS .OR. K_ISENSOR == INST_ID_SEVIRI .OR. &
   & K_ISENSOR == INST_ID_MVIRI .OR. K_ISENSOR == INST_ID_GOESIM .OR. &
   & K_ISENSOR == INST_ID_MTSATIM .OR. K_ISENSOR == INST_ID_VISSR .OR. &
   & K_ISENSOR == INST_ID_VTPR1 .OR. K_ISENSOR == INST_ID_VTPR2 .OR. &
   & K_ISENSOR == MSENSOR_MSG_HR .OR. K_ISENSOR == INST_ID_IRAS .OR. &
   & K_ISENSOR == INST_ID_AHI) THEN  

  CALL EMIS_IR(P_ZLS5,P_ZTS5,P_ZSN5,P_ZWS5,ZEMIS    )

ELSEIF (K_ISENSOR == INST_ID_AIRS .OR. K_ISENSOR == INST_ID_IASI .OR.&
       &K_ISENSOR == INST_ID_CRIS) THEN

! AIRS and IASI and CrIS emissivity calculations dummied for now
 
ELSEIF (K_ISENSOR == INST_ID_SSU) THEN

! no need for an SSU emissivity calculation

ELSE
  WRITE(0,*)'***Error in RAD1CEMIS: UNRECOGNIZED SENSOR INDICATOR=',K_ISENSOR
  CALL ABOR1('UNRECOGNIZED SENSOR INDICATOR')
ENDIF

DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1   !loop body entries (20ir/4mw)
  ICHAN = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) !chan # from body
  IF(LDRADPP) ICHAN=ICHAN-MSENSOR_CHANOFFL(K_ISENSOR)

  IF(K_ISENSOR == INST_ID_AIRS .OR. K_ISENSOR == INST_ID_IASI .OR. &
   & K_ISENSOR == INST_ID_CRIS) THEN

    SATBODY%DATA(JBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = 0.0_JPRB  ! should activate ISEM in RTTOV

  ELSEIF(K_ISENSOR == INST_ID_SSU) THEN

    DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        SATBODY%DATA(JBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = 1.0_JPRB   
      ENDIF
    ENDDO
  ELSE
    ! Default: Use what was set above (e.g., in emis_ir, emis_mw_n)

    DO INN = 1,MSENSOR_CHANCOUNT(K_ISENSOR)
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        SATBODY%DATA(JBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS(INN+MSENSOR_CHANOFFL(K_ISENSOR))
      ENDIF
    ENDDO

  ENDIF

ENDDO

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAD1CEMIS',1,ZHOOK_HANDLE)


END SUBROUTINE RAD1CEMIS
