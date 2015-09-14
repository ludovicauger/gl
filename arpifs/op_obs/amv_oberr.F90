SUBROUTINE AMV_OBERR(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                   & KDLEN,KLEN,KOBSTYPE,POROG,PRESH5,PRESF5,&
                   & PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,PCLWF5,PCIWF5,PCCF5,PTSTAR5,&
 & PT05,PLNPR5,PALPH5,PLAT,PLON)  

!**** *AMV_OBERR - Specify observation error for AMVs, including
!                  translating pressure uncertainty into a wind error
!
!     Niels Bormann    ECMWF     19/10/2010

!     PURPOSE
!     -------
!     Specify observation error for AMVs

!**   ARGUMENTS/INTERFACE
!     -------------------
!     kdlen     = First dimension: Max number of observations, this set
!     klen      = Actual number of obs, this set
!     kobstype  = Observation type
!     porog     = Orography at obs points [m]
!     presh5    = Model half level pressure at obs points [Pa]
!     presf5    = Model full level pressure at obs points [Pa]
!     pxp5, pxpd5 = Intermediate variables 
!     puf5,pvf5 = Model u,v-wind component profiles at obs points [m/s]
!     ptf5      = Model temperature profiles at obs points [m/s]
!     pqf5      = Model moisture profiles at obs points [kg/kg]
!     po3f5     = Model ozone profiles at obs points
!     pclwf5    = Model cloud liquid water profiles at obs points [kg/kg]
!     pciwf5    = Model cloud ice water profiles at obs points [kg/kg]
!     pccf5     = Model cloud fraction profiles at obs points [1]
!     ptstar5   = Surface temperature [K]
!     pt05      = Surface temperature [K]
!     plnpr5    = LOG. of the ratio of pressure 
!     palph5    = Coefficients of the hydrostatics 
!     plat,plon = Latitude/longitude of obs points [deg]

!     amv_oberr is called by hretr.

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!
!     K. Salonen      11/03/2013 : Criterion to limit the magnitude of the AMV error due to error in height assignment
!                                  Updated default values for tracking and heigth errors    
!     LF. Meunier     26/08/2013 : Disabling the observation error assigmnent
!                                  at Meteo-France
!     A. Geer         12-Aug-2015  Pre-OOPS cleaning: intents are now all "IN"
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!----------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOM_AMV_OBERROR, ONLY : AMV_ERROR_TABLE
USE YOMANCS  , ONLY : NMDI
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMCT0   , ONLY : LECMWF

IMPLICIT NONE

! Arguments
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN ! Number of obs in set for dimensioning
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN ! Actual number of obs in set
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE ! Obs. type
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KDLEN) ! Orography
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YDDIMV%NFLEVG) ! Model half level pressure [Pa]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG) ! Model full level pressure [Pa]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:YDDIMV%NFLEVG,YRDIMF%NPPM) ! Intermediate values
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:YDDIMV%NFLEVG,YRDIMF%NPPM) ! Intermediate values
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF5(KDLEN,0:YDDIMV%NFLEVG) ! Model U [m/s]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF5(KDLEN,0:YDDIMV%NFLEVG) ! Model V [m/s]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:YDDIMV%NFLEVG) ! Model temperature [K]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF5(KDLEN,0:YDDIMV%NFLEVG) ! Model humidity [kg/kg]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3F5(KDLEN,0:YDDIMV%NFLEVG) ! Model ozone
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLWF5(KDLEN,0:YDDIMV%NFLEVG) ! Cloud liquid water
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCIWF5(KDLEN,0:YDDIMV%NFLEVG) ! Cloud ice 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCF5(KDLEN,0:YDDIMV%NFLEVG) ! Cloud cover
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTAR5(KDLEN) ! T*
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT05(KDLEN) ! T0
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KDLEN,YDDIMV%NFLEVG) ! Log of the ratio of pressure
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KDLEN,YDDIMV%NFLEVG) ! Coefficients of the hydrostatics
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KDLEN) ! Latitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KDLEN) ! Longitude of profile/obs

REAL(KIND=JPRB) :: ZSIGMA 
REAL(KIND=JPRB) :: ZTRACKE ! Tracking error (same for u and v wind components)
REAL(KIND=JPRB) :: ZHEIGHTE_U ! Error due to error in height assignment (u)
REAL(KIND=JPRB) :: ZHEIGHTE_V ! Error due to error in height assignment (v)

REAL(KIND=JPRB) :: ZPRES(KDLEN,1)
REAL(KIND=JPRB) :: ZOVERT(KDLEN,1)
REAL(KIND=JPRB) :: ZRESULT(KDLEN,1,2)
REAL(KIND=JPRB) :: ZDUF5(KDLEN,0:YDDIMV%NFLEVG) ! U [m/s] FG - FG at AMV p
REAL(KIND=JPRB) :: ZDVF5(KDLEN,0:YDDIMV%NFLEVG) ! V [m/s] FG - FG at AMV p
REAL(KIND=JPRB) :: ZWGT(KDLEN,YDDIMV%NFLEVG)  ! 
REAL(KIND=JPRB) :: ZVERT(KDLEN,YDDIMV%NFLEVG)  ! 

INTEGER(KIND=JPIM)  :: JOBS, IBODY
INTEGER(KIND=JPIM)  :: I
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT
INTEGER(KIND=JPIM)  :: IMXCOUNT
INTEGER(KIND=JPIM)  :: IHAM   ! Height assignment method
INTEGER(KIND=JPIM)  :: ISATID ! Satellite identifier
INTEGER(KIND=JPIM)  :: ICOMP_METHOD ! Computational method

INTEGER(KIND=JPIM)  :: ILTROP(KDLEN) ! Model level closest to the tropopause

LOGICAL          :: LLHEROK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "troplev.intfb.h"

#include "ppobsa.intfb.h"

#include "fcobs.func.h"


!====================================================

IF (LHOOK) CALL DR_HOOK('AMV_OBERR',0,ZHOOK_HANDLE)
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YDDIMV%NFLEVG)

!*   1   Interpolate FG wind profile to AMV pressure

DO JOBS = 1,KLEN
  DO IBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1

    IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%U)THEN
      ZPRES(JOBS,1) = ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
      ! Check for rubbish pressures
      IF(ZPRES(JOBS,1) < 1.0_JPRB)THEN
        ZPRES(JOBS,1) = 5000.0_JPRB
      ENDIF
    ENDIF

  ENDDO
ENDDO

IMXCOUNT = 1
ICOUNT = IMXCOUNT
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'U',KOBSTYPE,ICOUNT,NFLEVG,NPPM,ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 2,ZRESULT)  

!*   2   Calculate difference profile

DO JOBS = 1,KLEN
  ZDUF5(JOBS,1:NFLEVG) = PUF5(JOBS,1:NFLEVG) - ZRESULT(JOBS,1,1)
  ZDVF5(JOBS,1:NFLEVG) = PVF5(JOBS,1:NFLEVG) - ZRESULT(JOBS,1,2)
ENDDO

!*  3   Calculate contribution from shear and adjust obs errors

ZVERT = PRESF5
ZOVERT = ZPRES
DO JOBS = 1,KLEN

  ! Set tracking errors and different sigmas for different satellites, channels, height assignment methods, 
  ! pressure levels

  IHAM         = SATHDR%DATA(JOBS,SATHDR%HEIGHT_ASSIGNMENT_METHOD_AT_SATOB)
  ISATID       = SATHDR%DATA(JOBS,SATHDR%SATELLITE_IDENTIFIER_AT_SAT)
  ICOMP_METHOD = SATHDR%DATA(JOBS,SATHDR%COMP_METHOD_AT_SATOB)

  IF (ABS(IHAM) == NMDI)THEN
     IHAM = 15
  ENDIF

  ZSIGMA = 8000._JPRB  ! Default value for height assignment uncertainty
  ZTRACKE = 2.5_JPRB   ! Default value for tracking error  

  DO I = 1, SIZE(AMV_ERROR_TABLE)
    IF(      AMV_ERROR_TABLE(I)%SATELLITE_IDENTIFIER     == ISATID       &
     & .AND. AMV_ERROR_TABLE(I)%COMP_METHOD              == ICOMP_METHOD &
     & .AND. AMV_ERROR_TABLE(I)%HEIGHT_ASSIGNMENT_METHOD == IHAM         &
     & .AND. AMV_ERROR_TABLE(I)%UPPER_P                  <= ZPRES(JOBS,1)&
     & .AND. AMV_ERROR_TABLE(I)%LOWER_P                  >  ZPRES(JOBS,1))THEN
      ZSIGMA = AMV_ERROR_TABLE(I)%P_ERROR
      ZTRACKE = AMV_ERROR_TABLE(I)%TRACKING_ERROR
      EXIT
    ENDIF
  ENDDO

  SATHDR%DATA(JOBS,SATHDR%ERROR_IN_H_ASSIGNMENT_AT_SATOB) = ZSIGMA

  ! Calculate tropopause height
  
  CALL TROPLEV(KDLEN,1,KLEN,NFLEVG,.TRUE.,PTF5(:,1:NFLEVG),PQF5(:,1:NFLEVG),PRESF5,ILTROP)

  ! Calculate Gaussian weighting function 

  ZWGT(JOBS,:) = EXP(-1.*(ZVERT(JOBS,:) - ZOVERT(JOBS,1))**2/(2.*ZSIGMA**2)) 

  ! Integral over d_vertical coord

  ZWGT(JOBS,2:NFLEVG-1) = ZWGT(JOBS,2:NFLEVG-1) &
     & * ( ZVERT(JOBS,3:NFLEVG) - ZVERT(JOBS,1:NFLEVG-2) )
  ZWGT(JOBS,1) = ZWGT(JOBS,1) * ( ZVERT(JOBS,2) - ZVERT(JOBS,1) )
  ZWGT(JOBS,NFLEVG) = ZWGT(JOBS,NFLEVG) &
   &   * ( ZVERT(JOBS,NFLEVG) - ZVERT(JOBS,NFLEVG-1))

  ! Trim to zero outside +- 5*sigma, normalise to 1
  ! Above the tropopause height weighting function is zero

  WHERE(ABS(ZVERT(JOBS,:)-ZOVERT(JOBS,1)) > 5.*ZSIGMA)
    ZWGT(JOBS,:) = 0.0_JPRB
  ENDWHERE
  

  WHERE(ZVERT(JOBS,:) < MIN(ZVERT(JOBS,ILTROP(JOBS)),ZOVERT(JOBS,1)))
    ZWGT(JOBS,:) = 0.0_JPRB
  ENDWHERE
  IF(SUM(ZWGT(JOBS,:)) > 0.0_JPRB)THEN
     ZWGT(JOBS,:) = ZWGT(JOBS,:)/SUM(ZWGT(JOBS,:))
  ELSE
     ZWGT(JOBS,:) = 0.0_JPRB
  ENDIF
  

  ZHEIGHTE_U = SQRT(SUM(ZWGT(JOBS,:) * ZDUF5(JOBS,1:NFLEVG)**2 ))
  ZHEIGHTE_V = SQRT(SUM(ZWGT(JOBS,:) * ZDVF5(JOBS,1:NFLEVG)**2 ))

  SATHDR%DATA(JOBS, SATHDR%H_ASSIGNMENT_ERROR_U_AT_SATOB) = ZHEIGHTE_U 
  SATHDR%DATA(JOBS, SATHDR%H_ASSIGNMENT_ERROR_V_AT_SATOB) = ZHEIGHTE_V 

  SATHDR%DATA(JOBS,SATHDR%TRACKING_ERROR_U_AT_SATOB) = ZTRACKE
  SATHDR%DATA(JOBS,SATHDR%TRACKING_ERROR_V_AT_SATOB) = ZTRACKE

! Calculate uncertainty due to pressure variation

  LLHEROK=.TRUE.

  IF (LECMWF) THEN

    DO IBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%U)THEN      ! U
  !      Combine tracking and height assignment error for U and store in ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
         ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT) = SQRT(ZTRACKE**2 + ZHEIGHTE_U**2)
      ELSEIF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%V)THEN  ! V
  !      Combine tracking and height assignment error for V and store in ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
         ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT) = SQRT(ZTRACKE**2 + ZHEIGHTE_V**2)
      ELSE
        CYCLE
      ENDIF


  ! Check for cases for which error due to p uncertainty is large
  ! If error due to error in height is larger than four times the tracking error for u or for v, observation is rejected

      IF(ZHEIGHTE_U > 4.*ZTRACKE .OR. ZHEIGHTE_V > 4.*ZTRACKE)THEN
         LLHEROK=.FALSE.
      ENDIF

    ENDDO

  ENDIF

  IF(.NOT.LLHEROK)THEN
    DO IBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
      ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
      ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%VERTCO_CONSISTENCY)
    ENDDO
  ENDIF

ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AMV_OBERR',1,ZHOOK_HANDLE)


END SUBROUTINE AMV_OBERR
