SUBROUTINE LAPINEATL(KSTART,KPROF,KASLB1,KPROMA,KFLDN,KFLDX,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,&
 & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
 & PURL05,PVRL05,PWRL05,&
 & PURL5,PVRL5,PWRL5,&
 & PLON,PLAT,&
 & PQX,PQY,PR,PS,&
 & PLON5,PLAT5,&
 & PQX5,PQY5,PR5,PS5,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,&
 & PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & PCOSCO,PSINCO,PCOPHI,PSINLA,&
 & PLEV,&
 & PCOSCO5,PSINCO5,PCOPHI5,PSINLA5,&
 & PLEV5,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
 & NDLUXG   ,NFLEVG   ,NDGSAH   ,NDGENH   ,NRLEVX  
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRPLANE
USE YOMDYN   , ONLY : NITMP    ,VETAON   ,VETAOX   ,&
 & LSETTLS  ,LELTRA  
USE YOMCST   , ONLY : RPI
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VETAF    ,&
 & VCUICO   ,NVAUTF   ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
 & RC2P1    ,RC2M1    ,VRLEVX  
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF

#ifdef DOC
!**** *LAPINEATL* - semi-LAgrangian scheme:(Trajectory)
!                                         (tangent-linear version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then the origin point.
!           Computes the weights ready for interpolations at origin point.

!**   Interface.
!     ----------
!        *CALL* *LAPINEATL(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the vector pointed towards the
!                    true North pole.
!          PGNORDM - meridian component of the vector pointed towards the
!                    true North pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - "etadot"-component of the wind, to be interpolated.
!          PURL    - U-component of the wind for research of medium point.
!          PVRL    - V-component of the wind for research of medium point.
!          PWRL    - "etadot"-component of the wind for research of medium pt.
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PWRL5   - "etadot"-component of the wind for research of medium pt.
! -----------------------------------------------------------------------

!        OUTPUT:
!          PQX     - first element of the wind displacement matrix for O.
!          PQY     - second element of the wind displacement matrix for O.
!          PR      - first element of the wind displacement matrix for M.
!          PS      - second element of the wind displacement matrix for M.
! ----------------------- trajectory variables --------------------------
!          PQX5    - cf. PQX.
!          PQY5    - cf. PQY.
!          PR5     - cf. PR.
!          PS5     - cf. PS.
! -----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
! ----------------------- trajectory variables --------------------------
!          PDLO5   - cf. PDLO.
!          PDLAT5  - cf. PDLAT.
!          PCLA5   - cf. PCLA.
!          PDVER5  - cf. PDVER.
!          PVINTW5 - cf. PVINTW.
! -----------------------------------------------------------------------
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
! ----------------------- trajectory variables --------------------------
!          PCOSCO5 - cf. PCOSCO.
!          PSINCO5 - cf. PSINCO.
!          PSINLA5 - cf. PSINLA.
!          PCOPHI5 - cf. PCOPHI.
!          PLEV5   - cf. PLEV.
! -----------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LARMESTL - Computes the medium point coordinates
!     ----------               then interpolations at this point.
!                   LAIDEPTL - Computes the origin point coordinates
!                              then interpolations at this point.
!                   Called by CALL_SL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/13
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-09 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        Modified 03-04-09 by C. Temperton: use SLADJTR to repeat    
!                                           trajectory calculations.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D.Salmond     22-Dec-2003 Karim's Larcin cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)                  :: PGM(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)                  :: PINDX(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PINDY(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQX(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQY(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQX5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQY5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PR5(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PS5(KPROMA,NFLEVG) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMA,NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,NFLEVG,2:4) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA5(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW5(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(KPROMA,NFLEVG) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * INPUT-TEST:
! - geographical parameters.
!REAL_B :: ZGMDTX(KPROMA)   !
!REAL_B :: ZGMDTY(KPROMA)   ! related to LRPLANE (TL not supported)
!REAL_B :: ZINEZV(KPROMA)   !
REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)

REAL(KIND=JPRB) :: ZCOSCO5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB) :: ZSINCO5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB) :: ZSINLA5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB) :: ZCOPHI5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB) :: ZLEV5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB) :: ZR5(KPROMA,NFLEVG,NITMP-1)
REAL(KIND=JPRB) :: ZS5(KPROMA,NFLEVG,NITMP-1)
REAL(KIND=JPRB) :: ZUF5(KPROMA,NFLEVG,NITMP-1)
REAL(KIND=JPRB) :: ZVF5(KPROMA,NFLEVG,NITMP-1)
REAL(KIND=JPRB) :: ZWF5(KPROMA,NFLEVG,NITMP-1)

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)

INTEGER(KIND=JPIM) ::  IGLGLO, JGL
LOGICAL :: LLSETTLS

REAL(KIND=JPRB) :: ZDEPI, ZDSTRET, ZPIS2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "laideptl.intfb.h"
#include "larmestl.intfb.h"
#include "sladjtr.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LAPINEATL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LAPINEATL') CALL ABOR1('LAPINEATL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

ZDEPI  =2.0_JPRB*RPI
ZPIS2  =0.5_JPRB*RPI

ZDSTRET=2.0_JPRB*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IF(LRPLANE) THEN            !!! T/L not supported !!!
! ZDLUN=REAL(NDLUNG,JPRB)
! ZDLUX=REAL(NDLUXG,JPRB)
! ZDGUN=REAL(NDGUNG,JPRB)
! ZDGUX=REAL(NDGUXG,JPRB)
! DO JROF = KSTART, KPROF
!   ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
!   ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
!   ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
!    &(ZDLUX-PINDX(JROF))))*&
!    &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
! ENDDO
ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT.
!              --------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)

!              (FIRST, REPEAT TRAJECTORY CALCULATIONS)
!              ---------------------------------------

CALL SLADJTR(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,&
 & NDGENH,KFLDN,KFLDX,&
 & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & NULOUT,ISTALAT,&
 & NITMP,LRPLANE,LLSETTLS,LELTRA,&
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
 & VETAF,VETAH,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
 & RDTSA,RDTS62,RDTS22,RTDT,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
 & RIPI1(NDGSAH),RIPI2(NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,&
 & ZCOSCO5,ZSINCO5,ZSINLA5,ZCOPHI5,ZLEV5,&
 & ZR5,ZS5,ZUF5,ZVF5,ZWF5,&
 & 'SLADJTR')  

PCOSCO5(:,:)=ZCOSCO5(:,:,NITMP)
PSINCO5(:,:)=ZSINCO5(:,:,NITMP)
PSINLA5(:,:)=ZSINLA5(:,:,NITMP)
PCOPHI5(:,:)=ZCOPHI5(:,:,NITMP)
PLEV5(:,:)=ZLEV5(:,:,NITMP)

IF (LRPLANE) THEN    !!! T/L NOT DONE !!!

! CALL ELARMESTL(....)

ELSE

  CALL LARMESTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,&
   & NDGENH,KFLDN,KFLDX,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,&
   & NITMP,LRPLANE,LLSETTLS,LELTRA,&
   & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
   & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
   & VETAF,VETAH,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
   & RDTSA,RDTS62,RDTS22,RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PGNORDL,PGNORDM,&
   & PLON,PLAT,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
   & PR,PS,&
   & PLON5,PLAT5,&
   & ZCOSCO5,ZSINCO5,ZSINLA5,ZCOPHI5,ZLEV5,&
   & ZR5,ZS5,ZUF5,ZVF5,ZWF5,&
   & KL0,KLH0,PDLO,&
   & PDLAT,PCLA,KLEV,PDVER,PVINTW,&
   & PDLO5,&
   & PDLAT5,PCLA5,PDVER5,PVINTW5,&
   & 'LARMESTL')  

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              PREPARE INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

CALL LAIDEPTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN,&
 & KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & ISTALAT,LRPLANE,&
 & PINDX,PINDY,VETAF,VETAH,VETAON,VETAOX,&
 & NVAUTF,VCUICO,NRLEVX,VRLEVX,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
 & RIPI1(NDGSAH),RIPI2(NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PLON,PLAT,&
 & PQX,PQY,&
 & PLON5,PLAT5,&
 & PQX5,PQY5,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,&
 & PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & 'LAIDEPTL')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEATL',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEATL
