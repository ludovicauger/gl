SUBROUTINE AER_PHY2 &
 &( KIDIA, KFDIA, KLON , KTDIA  , KLEV , KSTART , KSTEP, KTILES, &
 &  KTRAC, KAERO, &
 &  PRS1 , PRSF1, PTP  , PVERVEL, PCEN , &
 &  PALBF, &
 &  PALUVP,PALUVD,PALNIP ,PALNID, &
 &  PCI  , PFRTI, PLSM , PSNS   , PTL  , PCLON  , PSLON, PGEMU, &
 &  PUP  , PVP	, PWSA1, PTSPHY , &
 &  PAEROP , PTENC  , &
 &  PCFLX  , PAERDDP, PAERSDM, PAERSRC &
 &)

!**** *AER_PHY2* - ROUTINE DEALING WITH AEROSOL SOURCES, DRY DEPOSITION 
!                  AND SEDIMENTATION

!      JJ.MORCRETTE , ECMWF
!
!
!**   INTERFACE.
!     ----------
!          *AER_PHY2* IS CALLED FROM *CALLPAR*.
!
! INPUTS:
! -------
! PRS1 (KLON,0:KLEV)  : HALF-LEVEL PRESSURE           (Pa)
! PRSF1(KLON,KLEV)    : FULL-LEVEL PRESSURE           (Pa)
! PTP(KLON,KLEV)      : FULL-LEVEL TEMPERATURE (W. DYN.TEND.) (K)
! PVERVEL(KLON,KLEV)  : FULL-LEVEL VERTICAL VELOCITY  (Pa s-1)
! PCEN(KLON,KLEV,KTRAC): TRACER CONCENTRATION
! PALBF(KLON)         : SURFACE FORECAST ALBEDO
! PALUVP(KLON)        : MODIS ALBEDO UV-VIS. PARALLEL
! PALUVD(KLON)        : MODIS ALBEDO UV-VIS. DIFFUSE
! PALNIP(KLON)        : MODIS ALBEDO NEAR IR PARALLEL
! PALNID(KLON)        : MODIS ALBEDO NEAR IR DIFFUSE
! PCI(KLON)           : FRACTION OF SEA-ICE
! PFRTI(KLON,KTILES)  : FRACTION OF VARIOUS SURFACES (TILES)
! PLSM(KLON)          : LAND-SEA MASK
! PSNS(KLON)          : SNOW DEPTH
! PTL(KLON)           : SURFACE TEMPERATURE
! PCLON, PSLON(KLON)  : COSINE & SINE OF LONGITUDE
! PGEMU(KLON)         : SINE OF LATITUDE
! PUP(KLON)           : LOWEST MODEL U-COMPONENT OF WIND (W. DYN.TEND.) 
! PVP(KLON)           : LOWEST MODEL V-COMPONENT OF WIND (W. DYN.TEND.) 
! PWSA1(KLON)         : MOISTURE IN TOP LAYER OF SURFACE
! PTSPHY              : PHYSICS TIME-STEP

! OUTPUTS:
! --------

 
!
! OUTPUTS:
! --------
! PAEROP(KLON,KLEV,KAERO): 
! PTENC(KLON,KLEV,KTRAC) : TENDENCY OF TRACER CONCENTRATION
! PCFLX(KLON,KTRAC)      : SURFACE FLUX OF TRACERS              (xx m-2)
! PAERDDP(KLON,NACTAERO) : DRY DEPOSITION FLUX                  (xx m-2)
! PAERSDM(KLON,NACTAERO) : SEDIMENTATION FLUX                   (xx m-2)
! PAERSRC(KLON,NACTAERO) : SOURCE FLUX                          (xx m-2) 
! 
!
!     EXTERNALS.
!     ----------
!          *AER_SRC*, *AER_DRYDEP*, *AER_SEDIMNT*
!
!     MODIFICATIONS.
!     -------------
!          Original JJ.Morcrette, 20060220
!
!     SWITCHES.
!     --------
!
!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOEAERSRC, ONLY : NTYPAER
USE YOEAERATM, ONLY : LAERSEDIM,LAERSURF ,LAERDRYDP
USE YOM_YGFL , ONLY : NAERO, NACTAERO
USE YOEDBUG  , ONLY : KSTPDBG
USE YOMCST   , ONLY : RD, RG
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA, KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KSTART, KSTEP
INTEGER(KIND=JPIM),INTENT(IN) :: KTILES 
INTEGER(KIND=JPIM),INTENT(IN) :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN) :: KAERO(NAERO)

REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV), PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   , PVERVEL(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PALBF(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PALUVP(KLON), PALUVD(KLON), PALNIP(KLON), PALNID(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PCI(KLON)  , PFRTI(KLON,KTILES), PLSM(KLON) , PSNS(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PCLON(KLON), PSLON(KLON), PGEMU(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PTL(KLON)  , PUP(KLON)  , PVP(KLON)  , PWSA1(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PTSPHY

REAL(KIND=JPRB),INTENT(INOUT) :: PAEROP(KLON,KLEV,NACTAERO)
REAL(KIND=JPRB),INTENT(OUT)   :: PCFLX(KLON,KTRAC)     , PTENC(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(OUT)   :: PAERDDP(KLON,NACTAERO), PAERSDM(KLON,NACTAERO), PAERSRC(KLON,NACTAERO)

!*   0.5    LOCAL VARIABLES
!           ---------------

INTEGER(KIND=JPIM) :: JAER,JK,JL
INTEGER(KIND=JPIM) :: IAERP, IBINDD, IBINSS, ISHFT3X, ITRAER2
LOGICAL :: LLPRINT
REAL(KIND=JPRB) :: ZAER(KLON,KLEV), ZTAER(KLON,KLEV), ZTAERI(KLON,KLEV)
REAL(KIND=JPRB) :: ZDP(KLON,KLEV), ZDZ(KLON,KLEV)
REAL(KIND=JPRB) :: ZFAER(KLON), ZFAERO(KLON,NACTAERO)
REAL(KIND=JPRB) :: ZRHO(KLON,KLEV)
REAL(KIND=JPRB) :: ZWND(KLON)

#include "aer_src.intfb.h"
#include "aer_drydep.intfb.h"
#include "aer_sedimnt.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_PHY2',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*         1.     PROGNOSTIC AEROSOLS - INITIAL COMPUTATIONS
!                 ------------------------------------------

LLPRINT=.FALSE.
DO JL=1,3
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO
IAERP=MIN(6,NACTAERO)

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRHO(JL,JK)=PRSF1(JL,JK)/(RD*PTP(JL,JK))
    ZDP(JL,JK)= PRS1(JL,JK) - PRS1(JL,JK-1)
    ZDZ(JL,JK)= ZDP(JL,JK) / (ZRHO(JL,JK)*RG)  
  ENDDO
ENDDO

! NB: The physical calculations for the prognostic aerosols are done in a 
!     sequential mode, with any given process adding its tendency to the 
!     initial tendency (giving ZTENC), the field itself (ZCEN) remaining 
!     the same.
 
! NB: for multi-bins, 1-3 is sea-salt, 4-6 is desert dust

IBINSS=NTYPAER(1)
IBINDD=NTYPAER(2)

! define a composite index for each bin of each different aerosol type to be used
! in source, sedimentation and deposition routines

! NB: now done in SU_AERW 


ITRAER2=IBINSS+IBINDD

IF (LAERSURF) THEN

!*         1.7.1  SURFACE FLUXES OF AEROSOLS
!                 --------------------------
!
! N.B: COMPUTATIONS USE SURFACE PRECIPITATION AT T-DT

  DO JL=KIDIA,KFDIA
    ZWND(JL)=SQRT(PUP(JL)*PUP(JL)+PVP(JL)*PVP(JL))

!** for dust source:
!* A total precipitation flux at the surface (snow+rain, conv+large-scale) is not available yet. 
!* It is handled with a 2-D extra field with sum of surf.precip. at previous time-step
!* A time-accumulated amount of precipitation in soil modulated by evaporation is also handled
!* as a 2-D extra field
! NB: for multi-bins, 1-3 is sea-salt, 4-6 is desert dust

!!      ZTOTPR(JL)=PEXTR2(JL,2)
!!      ZPRECS(JL)=PEXTR2(JL,3)
  ENDDO  
  ISHFT3X=1

!- surface (mainly) fluxes for different tropospheric aerosols

  CALL AER_SRC &
    &( KIDIA  , KFDIA  , KLON , KLEV , KTILES, KSTART, KSTEP , NACTAERO, IBINSS, IBINDD, & 
    &  PALBF  , PALUVP, &
    &  PRS1   , PRSF1 , PCI   , PCLON, PSLON , PGEMU , PFRTI , &
    &  PLSM   ,         PSNS  , PTP , PTL    , PTSPHY, &
    &  ZWND   , PWSA1 , &
    &  ZFAERO , PAEROP )

!-- IMPORTANT
! sea salt and desert dust fluxes in kg m-2 s-1, thus:
! dynamics, vert.diff, convection see mixing ratio in kg kg-1 (PCEN, PAEROP) 
! and corresponding tendencies ZTENC are in kg kg-1 s-1 

  DO JAER=1,NACTAERO
    DO JL=KIDIA,KFDIA
      PCFLX(JL,KAERO(JAER))  =ZFAERO(JL,JAER)
      PAERSRC(JL,JAER)=ZFAERO(JL,JAER)
      ZFAERO(JL,JAER) =0._JPRB
      PAERDDP(JL,JAER)=0._JPRB
      PAERSDM(JL,JAER)=0._JPRB
    ENDDO
  ENDDO

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(3)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(6)) /= 0._JPRB))  THEN 
    DO JK=1,KLEV
      WRITE(UNIT=NULOUT,FMT='(1x,''CP0Input'',3I3,8E12.5)') KSTEP,KIDIA,JK,&
       & ZRHO(KIDIA,JK),ZDZ(KIDIA,JK),(PAEROP(KIDIA,JK,JAER),JAER=1,IAERP)
    ENDDO
  ENDIF

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(3)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(6)) /= 0._JPRB)) THEN 
    WRITE(UNIT=NULOUT,FMT='(1x,''CP1Source'',2I3,7E12.5)') KSTEP,KIDIA,ZWND(KIDIA),(PCFLX(KIDIA,KAERO(JAER)),JAER=1,IAERP)
  ENDIF

!*         1.7.2  DRY DEPOSITION INCLUDED AS MODIFICATION TO SURFACE FLUXES
!                 ---------------------------------------------------------
!
  IF (LAERDRYDP) THEN
    CALL AER_DRYDEP ( KIDIA , KFDIA, KLON , KLEV , NACTAERO, KSTEP , &
      &               PAEROP, PCI  , PCFLX(:,KAERO(1):KAERO(NACTAERO)), PLSM , ZRHO , &   
      &               ZFAERO )

! sea salt and desert dust fluxes in kg m-2 s-1
    DO JAER=1,NACTAERO
      DO JL=KIDIA,KFDIA
        PAERDDP(JL,JAER)=ZFAERO(JL,JAER)-PCFLX(JL,KAERO(JAER))
        PCFLX(JL,KAERO(JAER))  =ZFAERO(JL,JAER)
      ENDDO
    ENDDO
  ENDIF

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(3)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(6)) /= 0._JPRB)) THEN 
    WRITE(UNIT=NULOUT,FMT='(1x,''CP2DryDep'',2I3,6E12.5)') KSTEP,KIDIA,(PAERDDP(KIDIA,JAER),JAER=1,IAERP)
  ENDIF
          
ENDIF

!*         1.7.3  SEDIMENTATION OF AEROSOLS (ALL, SMALL AND LARGE, PARTICLES)
!                 -----------------------------------------------------------
!
IF (LAERSEDIM) THEN

!-- test development: all particles are assumed to sediment
  DO JAER=1,NACTAERO
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZAER(JL,JK) =PCEN(JL,JK,KAERO(JAER))
        ZTAERI(JL,JK)=PTENC(JL,JK,KAERO(JAER))
      ENDDO
    ENDDO

!-- sedimentation of aerosols follows closely sedimentation of ice particles by A. Tompkins

    CALL AER_SEDIMNT &
      &( KIDIA , KFDIA , KLON , KLEV, JAER   , &
      &  PTSPHY, PTP   , PRSF1, PRS1, PVERVEL, & 
      &  ZAER  , ZTAERI, &
      &  ZTAER , ZFAER ) 

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTENC(JL,JK,KAERO(JAER))=ZTAER(JL,JK)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      PAERSDM(JL,JAER)=ZFAER(JL)
    ENDDO
  ENDDO
  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(3)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(6)) /= 0._JPRB)) THEN 
    DO JK=45,KLEV
      WRITE(UNIT=NULOUT,FMT='(1x,''CP3Sedim'',3I3,6E12.5)') KSTEP,JK,KIDIA,(PTENC(KIDIA,JK,KAERO(JAER)),JAER=1,IAERP)
    ENDDO
  ENDIF
ENDIF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_PHY2',1,ZHOOK_HANDLE)
END SUBROUTINE AER_PHY2
