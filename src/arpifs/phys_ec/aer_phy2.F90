SUBROUTINE AER_PHY2 &
 &( KIDIA, KFDIA, KLON , KTDIA  , KLEV , KSTART , KSTEP, KTILES, &
 &  KTRAC, KAERO, KSW  , &
 &  PRS1 , PRSF1, PTP  , PVERVEL, PCEN , &
 &  PALBF, PALBD, PALBP,&
 &  PALUVP,PALUVD,PALNIP ,PALNID, &
 &  PAERDEP,PAERLTS,PAERSCC, &
 &  PBCBF, PBCFF, PBCGF, POMBF, POMFF, POMGF, PSO2L, PSO2H, PSOGF, PVOLC , PVOLE, PSOA, &
 &  PCI  , PFRTI, PLSM , PPHIS, PQP  , PSNS , &
 &  PTL  , PGELAM, PGEMU, &
 &  PUP  , PVP,   PWSA1, PTSPHY , &
 &  PAEROP , PTENC  , &
 &  PCFLX , PAERDDP, PAERSDM, PAERSRC &
 &)

!**** *AER_PHY2* - ROUTINE DEALING WITH AEROSOL SOURCES, DRY DEPOSITION 
!                  AND SEDIMENTATION

!      JJ.MORCRETTE , ECMWF


!**   INTERFACE.
!     ----------
!          *AER_PHY2* IS CALLED FROM *CALLPAR*.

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
! PPHIS(KLON)         : SURFACE GEOPOTENTIAL
! PQP(KLON,KLEV)      : FULL-LEVEL HUMIDITY (W. DYN.TEND.) (kg kg-1)
! PSNS(KLON)          : SNOW DEPTH
! PTL(KLON)           : SURFACE TEMPERATURE
! PGELAM(KLON)        : LONGITUDE
! PGEMU(KLON)         : SINE OF LATITUDE
! PUP(KLON)           : LOWEST MODEL U-COMPONENT OF WIND (W. DYN.TEND.) 
! PVP(KLON)           : LOWEST MODEL V-COMPONENT OF WIND (W. DYN.TEND.) 
! PWSA1(KLON)         : MOISTURE IN TOP LAYER OF SURFACE
! PTSPHY              : PHYSICS TIME-STEP
!-- aerosol climatological fields
! PAERDEP, PAERLTS, PAERSCC, PBCBF, PBCFF, PBCGF, POMBF, POMFF, POMGF, PSO2L, PSO2H, PSOGF, PVOLC, PVOLE, PSOA

! INPUTS/OUTPUTS:
! ---------------
! PTENC(KLON,KLEV,KTRAC) : TENDENCY OF TRACER CONCENTRATION
! PAEROP(KLON,KLEV,NACTAERO)  : CONCENTRATION OF AEROSOLS  - not used! 

 

! OUTPUTS:
! --------
! PCFLX(KLON,KTRAC)      : SURFACE FLUX OF TRACERS              (xx m-2)
! PAERDDP(KLON,NACTAERO) : DRY DEPOSITION FLUX                  (xx m-2)
! PAERSDM(KLON,NACTAERO) : SEDIMENTATION FLUX                   (xx m-2)
! PAERSRC(KLON,NACTAERO) : SOURCE FLUX                          (xx m-2) 
! 

!     EXTERNALS.
!     ----------
!          *AER_SRC*, *AER_DRYDEP*, *AER_SEDIMNT*

!     MODIFICATIONS.
!     -------------
!          Original JJ.Morcrette, 20060220

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOEAERSRC, ONLY : NTYPAER
USE YOEAERATM, ONLY : LAERSEDIM,LAERSURF ,LAERDRYDP
USE YOM_YGFL , ONLY : NAERO, NACTAERO
USE YOEDBUG  , ONLY : KSTPDBG, NSTPDBG
USE YOMCST   , ONLY : RD, RG
USE YOMLUN   , ONLY : NULOUT, NULERR

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA, KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KSTART, KSTEP
INTEGER(KIND=JPIM),INTENT(IN) :: KSW
INTEGER(KIND=JPIM),INTENT(IN) :: KTILES 
INTEGER(KIND=JPIM),INTENT(IN) :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN) :: KAERO(NAERO)

REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV), PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   , PVERVEL(KLON,KLEV)
REAL(KIND=JPRB),INTENT(INOUT)    :: PCEN(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PALBF(KLON) , PALBD(KLON,KSW), PALBP(KLON,KSW)
REAL(KIND=JPRB),INTENT(IN)    :: PALUVP(KLON), PALUVD(KLON), PALNIP(KLON), PALNID(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PAERDEP(KLON), PAERLTS(KLON), PAERSCC(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PBCBF(KLON), PBCFF(KLON), PBCGF(KLON), POMBF(KLON), POMFF(KLON), POMGF(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PSO2L(KLON), PSO2H(KLON), PSOGF(KLON), PVOLC(KLON), PVOLE(KLON), PSOA(KLON) 
REAL(KIND=JPRB),INTENT(IN)    :: PCI(KLON)  , PFRTI(KLON,KTILES), PLSM(KLON), PPHIS(KLON), PSNS(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PGELAM(KLON), PGEMU(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PTL(KLON)  , PQP(KLON,KLEV), PUP(KLON)  , PVP(KLON)  , PWSA1(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PTSPHY

REAL(KIND=JPRB),INTENT(INOUT) :: PAEROP(KLON,KLEV,NACTAERO), PTENC(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(OUT)   :: PCFLX(KLON,KTRAC)
REAL(KIND=JPRB),INTENT(OUT)   :: PAERDDP(KLON,NACTAERO), PAERSDM(KLON,NACTAERO), PAERSRC(KLON,NACTAERO)

!*   0.5    LOCAL VARIABLES
!           ---------------

INTEGER(KIND=JPIM) :: JAER,JK,JL
INTEGER(KIND=JPIM) :: IBINDD, IBINSS, IDRYDP, ISEDIM, ITRAER2
LOGICAL :: LLPRINT
REAL(KIND=JPRB) :: ZAER(KLON,KLEV), ZTAER(KLON,KLEV), ZTAERI(KLON,KLEV)
REAL(KIND=JPRB) :: ZALT(KLON,0:KLEV), ZDP(KLON,KLEV), ZDZ(KLON,KLEV)
REAL(KIND=JPRB) :: ZFAER(KLON)
REAL(KIND=JPRB) :: ZAEROP(KLON,KLEV,NACTAERO)
REAL(KIND=JPRB), ALLOCATABLE :: ZAEDRYDP(:,:,:), ZFAEDRYDP(:,:)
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


IBINSS=NTYPAER(1)
IBINDD=NTYPAER(2)

! WRITE(UNIT=NULOUT,FMT='(1X,''aer_phy2 '',20I3)') KTRAC,(KAERO(JAER),JAER=1,NACTAERO),NACTAERO,IBINSS, IBINDD

ZAEROP(:,:,:) = 0.0_JPRB

LLPRINT=.FALSE.
DO JL=1,NSTPDBG
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRHO(JL,JK)=PRSF1(JL,JK)/(RD*PTP(JL,JK))
    ZDP(JL,JK)= PRS1(JL,JK) - PRS1(JL,JK-1)
    ZDZ(JL,JK)= ZDP(JL,JK) / (ZRHO(JL,JK)*RG)  
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZALT(JL,KLEV)=PPHIS(JL)/RG
ENDDO
DO JK=KLEV-1,0,-1
  DO JL=KIDIA,KFDIA
    ZALT(JL,JK)=ZALT(JL,JK+1)+ZDZ(JL,JK+1)
  ENDDO
  IF (LLPRINT) THEN
    WRITE(UNIT=NULOUT,FMT=9601) JK,(ZRHO(JL,JK+1),ZDP(JL,JK+1),ZDZ(JL,JK+1),ZALT(JL,JK),JL=KIDIA,KIDIA+4)
9601 FORMAT(1x,'phy2i1 densDPDZAlt',I3,20E12.4)
  ENDIF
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

!*         2.     SURFACE FLUXES OF AEROSOLS
!                 --------------------------

! N.B: COMPUTATIONS USE SURFACE PRECIPITATION AT T-DT

  DO JL=KIDIA,KFDIA
    ZWND(JL)=SQRT(PUP(JL)*PUP(JL)+PVP(JL)*PVP(JL))

!** for dust source:
!* A total precipitation flux at the surface (snow+rain, conv+large-scale) is not available yet. 
!* It is handled with a 2-D extra field with sum of surf.precip. at previous time-step
!* A time-accumulated amount of precipitation in soil modulated by evaporation is also handled
!* as a 2-D extra field
! NB: for multi-bins, 1-3 is sea-salt, 4-6 is desert dust

  ENDDO  

!- surface (mainly) fluxes for different tropospheric aerosols

  CALL AER_SRC &
    &( KIDIA  , KFDIA , KLON , KTDIA, KLEV , KTILES, KSTART, KSTEP , KSW ,&
    &  KTRAC  , KAERO , IBINSS, IBINDD, & 
    &  PALBF  , PALUVP, PALBP , &
    &  PAERDEP, PAERLTS, PAERSCC, &
    &  PBCBF  , PBCFF , PBCGF, POMBF, POMFF, POMGF, PSO2L, PSO2H , PSOGF, PVOLC, PVOLE, PSOA ,&
    &  PRS1   , PRSF1 , PCI  , ZDZ  , PGELAM, PGEMU, PFRTI , &
    &  PLSM   , PQP   , PSNS , PTP  , PTL  , PTSPHY, &
    &  ZWND   , PWSA1 , &
    &  PCFLX  , PCEN  , PTENC )


!  WRITE(NULERR,FMT='(''aer_phy2 coming_out_of_aer_src'')')
 
!-- VERY IMPORTANT
! sea salt and desert dust fluxes in kg m-2 s-1, thus:
! dynamics, vert.diff, convection see mixing ratio in kg kg-1 (PCEN, ZAEROP)
! and corresponding tendencies ZTENC are in kg kg-1 s-1

! BEN - copy aerosol concentration after aer_src into local array
  DO JAER=1,NACTAERO
    DO JL=KIDIA,KFDIA
     DO JK=1,KLEV
      ZAEROP(JL,JK,JAER)=PCEN(JL,JK,KAERO(JAER))
     ENDDO
    ENDDO
  ENDDO

  DO JAER=1,NACTAERO
    DO JL=KIDIA,KFDIA
      PAERSRC(JL,JAER)=PCFLX(JL,KAERO(JAER))
    ENDDO
  ENDDO

  IF (LLPRINT .AND. PCFLX(KIDIA,KAERO(1)) /= 0._JPRB )  THEN 
    DO JK=1,KLEV
      WRITE(UNIT=NULOUT,FMT='(1x,''CP0Input'',3I3,13E12.5)') KSTEP,KIDIA,JK,&
       & ZRHO(KIDIA,JK),ZDZ(KIDIA,JK),(ZAEROP(KIDIA,JK,JAER),JAER=1,NACTAERO)
    ENDDO
  ENDIF

  IF (LLPRINT .AND. PCFLX(KIDIA,KAERO(1)) /= 0._JPRB ) THEN 
    WRITE(UNIT=NULOUT,FMT='(1x,''CP1WndFlx'',2I3,13E12.5)') KSTEP,KIDIA,ZWND(KIDIA),(PCFLX(KIDIA,KAERO(JAER)),JAER=1,NACTAERO)
  ENDIF

!*         3.     DRY DEPOSITION INCLUDED AS MODIFICATION TO SURFACE FLUXES
!                 ---------------------------------------------------------

!  WRITE(NULERR,FMT='(''aer_phy2 before drydep'')')

  IF (LAERDRYDP) THEN

    IDRYDP = NTYPAER(1) + NTYPAER(2) + NTYPAER(3) + NTYPAER(4) + NTYPAER(5) + NTYPAER(6)

    PAERDDP(:,:) = 0.0_JPRB

    ALLOCATE(ZAEDRYDP(KLON,KLEV,IDRYDP))
    DO JAER=1,IDRYDP
     DO JL=KIDIA,KFDIA
      DO JK=1,KLEV
       ZAEDRYDP(JL,JK,JAER)= ZAEROP(JL,JK,JAER)
      ENDDO
     ENDDO
    ENDDO

    ALLOCATE(ZFAEDRYDP(KLON,IDRYDP))
    ZFAEDRYDP(:,:)= 0.0_JPRB 

    CALL AER_DRYDEP ( KIDIA , KFDIA, KLON , KLEV , IDRYDP, KSTEP , &
      &               ZAEDRYDP, PCI  , PCFLX(:,KAERO(1):KAERO(IDRYDP)), PLSM , ZRHO , &   
      &               ZFAEDRYDP )


! sea salt and desert dust fluxes in kg m-2 s-1
    DO JAER=1,IDRYDP
      DO JL=KIDIA,KFDIA
        PAERDDP(JL,JAER)=ZFAEDRYDP(JL,JAER)-PCFLX(JL,KAERO(JAER))
        PCFLX(JL,KAERO(JAER))=ZFAEDRYDP(JL,JAER)
      ENDDO
    ENDDO
  ENDIF
!  WRITE(NULERR,FMT='(''aer_phy2 after drydep'')')

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(1)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(4)) /= 0._JPRB)) THEN 
    WRITE(UNIT=NULOUT,FMT='(1x,''CP2DryDep'',2I3,13E12.5)') KSTEP,KIDIA,(PAERDDP(KIDIA,JAER),JAER=1,IDRYDP)
  ENDIF

    DEALLOCATE(ZAEDRYDP)
    DEALLOCATE(ZFAEDRYDP)
          
ENDIF

!*         4.     SEDIMENTATION OF AEROSOLS (ALL, SMALL AND LARGE, PARTICLES)
!                 -----------------------------------------------------------

IF (LAERSEDIM) THEN
!  WRITE(NULERR,FMT='(''aer_phy2 before sedim'')')

  PAERSDM(:,:) = 0.0_JPRB

!-- test development: only sea-salt and desert dust particlss are assumed to sediment
  ISEDIM = NTYPAER(1) + NTYPAER(2)

  DO JAER=1,ISEDIM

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

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(1)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(4)) /= 0._JPRB)) THEN 
    DO JK=45,KLEV
      WRITE(UNIT=NULOUT,FMT='(1x,''CP3Sedim'',3I3,13E12.5)') KSTEP,JK,KIDIA,(PTENC(KIDIA,JK,KAERO(JAER)),JAER=1,ISEDIM)
    ENDDO
  ENDIF
!  WRITE(NULERR,FMT='(''aer_phy2 after sedim'')')
ENDIF
! WRITE(NULERR,FMT='(''out of aer_phy2'')')

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_PHY2',1,ZHOOK_HANDLE)
END SUBROUTINE AER_PHY2
