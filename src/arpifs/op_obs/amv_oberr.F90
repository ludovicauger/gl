SUBROUTINE AMV_OBERR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,&
                   & KOBSTYPE,PLAT,PLON)

!**** *AMV_OBERR - Specify observation error for AMVs, including
!                  translating pressure uncertainty into a wind error
!
!     Niels Bormann    ECMWF     19/10/2010

!     PURPOSE
!     -------
!     Specify observation error for AMVs

!**   ARGUMENTS/INTERFACE
!     -------------------
!     kobstype  = Observation type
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
!     A. Geer         06-Oct-2015  Use GOM_PLUS and PPNEW
!----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMNMEV  , ONLY : ND1EVENT
USE YOM_AMV_OBERROR, ONLY : AMV_ERROR_TABLE
USE YOMANCS  , ONLY : NMDI
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMCT0   , ONLY : LECMWF
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

IMPLICIT NONE

! Arguments
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(TYPE_GOM_PLUS) ,INTENT(IN)  :: YDGP5
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE ! Obs. type
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(YDGP5%NDLEN) ! Latitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(YDGP5%NDLEN) ! Longitude of profile/obs

REAL(KIND=JPRB) :: ZSIGMA 
REAL(KIND=JPRB) :: ZTRACKE ! Tracking error (same for u and v wind components)
REAL(KIND=JPRB) :: ZHEIGHTE_U ! Error due to error in height assignment (u)
REAL(KIND=JPRB) :: ZHEIGHTE_V ! Error due to error in height assignment (v)

REAL(KIND=JPRB) :: ZPRES(YDGP5%NDLEN,1)
REAL(KIND=JPRB) :: ZOVERT(YDGP5%NDLEN,1)
REAL(KIND=JPRB) :: ZRESULT(YDGP5%NDLEN,1,2)
REAL(KIND=JPRB) :: ZDUF5(YDGP5%NDLEN,YDGP5%NFLEVG) ! U [m/s] FG - FG at AMV p
REAL(KIND=JPRB) :: ZDVF5(YDGP5%NDLEN,YDGP5%NFLEVG) ! V [m/s] FG - FG at AMV p
REAL(KIND=JPRB) :: ZWGT(YDGP5%NDLEN,YDGP5%NFLEVG)  ! 
REAL(KIND=JPRB) :: ZVERT(YDGP5%NDLEN,YDGP5%NFLEVG)  ! 

INTEGER(KIND=JPIM)  :: JOBS, IBODY
INTEGER(KIND=JPIM)  :: I
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN) :: ICOUNT
INTEGER(KIND=JPIM)  :: IMXCOUNT
INTEGER(KIND=JPIM)  :: IHAM   ! Height assignment method
INTEGER(KIND=JPIM)  :: ISATID ! Satellite identifier
INTEGER(KIND=JPIM)  :: ICOMP_METHOD ! Computational method

INTEGER(KIND=JPIM)  :: ILTROP(YDGP5%NDLEN) ! Model level closest to the tropopause

LOGICAL          :: LLHEROK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "troplev.intfb.h"

#include "ppnew.intfb.h"

#include "fcobs.func.h"


!====================================================

IF (LHOOK) CALL DR_HOOK('AMV_OBERR',0,ZHOOK_HANDLE)

!*   1   Interpolate FG wind profile to AMV pressure
DO JOBS = 1,YDGP5%NDLEN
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
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='U')

!*   2   Calculate difference profile

DO JOBS = 1,YDGP5%NDLEN
  ZDUF5(JOBS,1:YDGP5%NFLEVG) = YDGP5%UF(JOBS,1:YDGP5%NFLEVG,IH) - ZRESULT(JOBS,1,1)
  ZDVF5(JOBS,1:YDGP5%NFLEVG) = YDGP5%VF(JOBS,1:YDGP5%NFLEVG,IH) - ZRESULT(JOBS,1,2)
ENDDO

!*  3   Calculate contribution from shear and adjust obs errors

ZVERT = YDGP5%PRESF(:,:,IH)
ZOVERT = ZPRES
DO JOBS = 1,YDGP5%NDLEN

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
  
  CALL TROPLEV(YDGP5%NDLEN,1,YDGP5%NDLEN,YDGP5%NFLEVG,.TRUE.,&
    & YDGP5%TF(:,1:YDGP5%NFLEVG,IH),YDGP5%QF(:,1:YDGP5%NFLEVG,IH),YDGP5%PRESF(:,:,IH),ILTROP)

  ! Calculate Gaussian weighting function 

  ZWGT(JOBS,:) = EXP(-1.*(ZVERT(JOBS,:) - ZOVERT(JOBS,1))**2/(2.*ZSIGMA**2)) 

  ! Integral over d_vertical coord

  ZWGT(JOBS,2:YDGP5%NFLEVG-1) = ZWGT(JOBS,2:YDGP5%NFLEVG-1) &
     & * ( ZVERT(JOBS,3:YDGP5%NFLEVG) - ZVERT(JOBS,1:YDGP5%NFLEVG-2) )
  ZWGT(JOBS,1) = ZWGT(JOBS,1) * ( ZVERT(JOBS,2) - ZVERT(JOBS,1) )
  ZWGT(JOBS,YDGP5%NFLEVG) = ZWGT(JOBS,YDGP5%NFLEVG) &
   &   * ( ZVERT(JOBS,YDGP5%NFLEVG) - ZVERT(JOBS,YDGP5%NFLEVG-1))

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
  

  ZHEIGHTE_U = SQRT(SUM(ZWGT(JOBS,:) * ZDUF5(JOBS,1:YDGP5%NFLEVG)**2 ))
  ZHEIGHTE_V = SQRT(SUM(ZWGT(JOBS,:) * ZDVF5(JOBS,1:YDGP5%NFLEVG)**2 ))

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
      ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = &
        & ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
      ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
        & ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%VERTCO_CONSISTENCY)
    ENDDO
  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('AMV_OBERR',1,ZHOOK_HANDLE)

END SUBROUTINE AMV_OBERR
