SUBROUTINE LAPINEATL(KSTART,KPROF,KASLB1,KPROMA,KFLDN,KFLDX,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,&
! -----------------------------------------------------------------------
 & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,PKAPPA,&
! -----------------------------------------------------------------------
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,PKAPPA5,&
! -----------------------------------------------------------------------
 & PLON,PLAT,PR,PS,&
 & PLON5,PLAT5,PR5,PS5,&
! -----------------------------------------------------------------------
 & KL0,KLH0,PDLO,PCLO,PCLOSLD,&
 & PDLAT,PCLA,PCLASLD,PDVER,PVINTW,PVINTWSLD,& 
 & PDLO5,PCLO5,PCLOSLD5,&
 & PDLAT5,PCLA5,PCLASLD5,PDVER5,PVINTW5,PVINTWSLD5,&
! -----------------------------------------------------------------------
 & PCOSCO,PSINCO,PCOPHI,PSINLA,&
 & PLEV,&
 & PCOSCO5,PSINCO5,PCOPHI5,PSINLA5,&
 & PLEV5,&
! -----------------------------------------------------------------------
 & PUF5,PVF5,PWF5,POUT5,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
 & NDLUXG   ,NFLEVG   ,NDGSAH   ,NDGENH   ,NRLEVX  
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRPLANE
USE YOMCST   , ONLY : RPI
USE YOMDYNA  , ONLY : LSLHD    ,LSLHDQUAD
USE YOMDYN   , ONLY : NITMP    ,VETAON   ,VETAOX   ,&
 & LSETTLST ,LELTRA   ,LADVF
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2    ,&
 & RSLD1    ,RSLD2    ,RSLD3    ,RSLDW
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VETAF    ,&
 & VCUICO   ,VSLD     ,VSLDW    ,NVAUTF   ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
 & RC2P1    ,RC2M1    ,VRLEVX  
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YEMGEO   , ONLY : EDELX    ,EDELY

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
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PWRL5   - "etadot"-component of the wind for research of medium pt.
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
!          POUT5   - indicator of O point of the SL trajectory. If O lays
!                    inside the domain, the value is zero.
! -----------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PR      - first element of the wind displacement matrix for O.
!          PS      - second element of the wind displacement matrix for O.
! ----------------------- trajectory variables --------------------------
!          PLON5   - cf. PLON
!          PLAT5   - cf. PLAT
!          PR5     - cf. PR.
!          PS5     - cf. PS.
! -----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO    - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PCLOSLD - weights for horizontal cubic interpolations in
!                    longitude, SLHD case (latitude rows 1, 2)
!          PDLAT   - distance for horizontal linear interpolations
!                    in latitude
!          PCLA    - weights for horizontal cubic interpolations
!                    in latitude
!          PCLASLD - weights for horizontal cubic interpolations
!                    in latitude, SLHD case
!          PDVER   - distances for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
! ----------------------- trajectory variables --------------------------
!          PDLO5   - cf. PDLO.
!          PCLO5   - cf. PCLO
!          PCLOSLD5- cf. PCLOSLD
!          PDLAT5  - cf. PDLAT.
!          PCLA5   - cf. PCLA.
!          PCLASLD5- cf. PCLASLD.
!          PDVER5  - cf. PDVER.
!          PVINTW5 - cf. PVINTW.
!          PVINTWSLD5 - cf. PVINTWSLD.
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

!     Externals.
!     ----------
!       See includes below.
!       Called by CALL_SL_TL.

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
!        Modified 05-01-11 by C. Temperton: streamlining.
!        Modified 05-01-14 by C. Temperton: transfer computations from
!                                start of LAIDEP to end of LARMES.
!        D.Salmond     08-Feb-2005 SLADJTR replaced by LARMES5
!        K. Yessad     07-Sep-2005 Now calls directly LARCINATL.
!        F. Vana       01-Jun-2006 LRPLANE=.T.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        F. Vana       27-Jun-2008 Weights driven interpolation
!     ------------------------------------------------------------------

IMPLICIT NONE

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,NFLEVG,NITMP)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMA,NFLEVG,0:3,NITMP) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMA,NFLEVG,0:3,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO5(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD5(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,NFLEVG,NITMP-1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,NFLEVG,NITMP-1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF5(KPROMA,NFLEVG,NITMP-1)
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGMDTX(KPROMA)
REAL(KIND=JPRB) :: ZGMDTY(KPROMA)
REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: ILEV(KPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: IGLGLO, JGL
INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IROT

LOGICAL :: LLSETTLST

REAL(KIND=JPRB) :: ZUF0(1), ZVF0(1), ZWF0(1), ZWRL0(1), &
 & ZWRL05(1), ZURL(1),ZURL5(1),ZVRL(1),ZVRL5(1)

REAL(KIND=JPRB) :: ZDSTRET
REAL(KIND=JPRB) :: ZDEPI

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinatl.intfb.h"
#include "elarmestl.intfb.h"
#include "larmestl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEATL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEATL') CALL ABOR1('LAPINEATL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

ZDSTRET=2.0_JPRB*RSTRET
ZDEPI=2.0_JPRB*RPI
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IF(LRPLANE) THEN
  ZGMDTX (KSTART:KPROF)=0.5_JPRB*PGM(KSTART:KPROF)*RTDT/EDELX
  ZGMDTY (KSTART:KPROF)=0.5_JPRB*PGM(KSTART:KPROF)*RTDT/EDELY
ENDIF

DO JGL=MAX(NDGSAH,LBOUND(NSLOFF,1)),MIN(NDGENH,UBOUND(NSLOFF,1))
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT.
!              --------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)

!              (FIRST, REPEAT TRAJECTORY CALCULATIONS)
!              ---------------------------------------

IF (LRPLANE) THEN

  CALL ELARMESTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,&
   & NDGENH,KFLDN,KFLDX,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,&
   & NITMP,LRPLANE,LLSETTLST,LELTRA,&
   & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
   & PURL05,PVRL05,PWRL05,&
   & PINDX,PINDY,ZGMDTX,ZGMDTY,&
   & VETAF,VETAH,VETAON,VETAOX,NRLEVX,NVAUTF,VCUICO,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
   & RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PLON,PLAT,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
   & PR,PS,&
   & KL0,KLH0,PDLO,&
   & PDLAT,PCLA,ILEV,PDVER,PVINTW,&
   & PLON5,PLAT5,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PR5,PS5,PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,POUT5,&
   & 'ELARMESTL')  

ELSE

  CALL LARMESTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,&
   & NDGENH,KFLDN,KFLDX,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,&
   & NITMP,LRPLANE,LLSETTLST,LELTRA,&
   & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
   & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
   & VETAF,VETAH,VETAON,VETAOX,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
   & RDTSA,RDTS62,RDTS22,RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PGNORDL,PGNORDM,&
   & PLON,PLAT,PR,PS,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
   & PLON5,PLAT5,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PR5,PS5,PUF5,PVF5,PWF5,&
   & KL0,KLH0,PDLO,&
   & PDLAT,PCLA,ILEV,PDVER,PVINTW,&
   & PDLO5,&
   & PDLAT5,PCLA5,PDVER5,PVINTW5,&
   & 'LARMESTL')  

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              PREPARE INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

IWISA=3
IROT=1

! Remark: ZURL,ZVRL,ZWRL0,ZURL5,ZVRL5,ZWRL05,ZUF0,ZVF0,ZWF0
! are not used in this call of LARCINATL.

CALL LARCINATL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN,&
 & KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & ISTALAT,LSLHD,LSLHDQUAD,IWISA,IROT,LRPLANE,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
 & RIPI1(NDGSAH),RIPI2(NDGSAH),&
 & RSLD1(NDGSAH),RSLD2(NDGSAH),RSLD3(NDGSAH),&
 & RSLDW(1,1,NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5(1,1,NITMP),PSINCO5(1,1,NITMP),&
 & PSINLA5(1,1,NITMP),PCOPHI5(1,1,NITMP),PLEV5(1,1,NITMP),&
 & VETAF,VETAH,NRLEVX,NVAUTF,VCUICO,VSLD,VSLDW,VRLEVX,&
 & PKAPPA,PKAPPA5,&
 & ZURL,ZVRL,ZWRL0,&
 & ZURL5,ZVRL5,ZWRL05,&
 & PLON,PLAT,&
 & PR,PS,&
 & ZUF0,ZVF0,ZWF0,&
 & PLON5(1,1,NITMP),PLAT5(1,1,NITMP),&
 & PR5(1,1,NITMP),PS5(1,1,NITMP),&
 & KL0(1,1,0,NITMP),KLH0(1,1,0),PDLO,PCLO,PCLOSLD,&
 & PDLAT,PCLA,PCLASLD,ILEV,PDVER,PVINTW,PVINTWSLD,&
 & PDLO5(1,1,0,NITMP),PCLO5,PCLOSLD5,&
 & PDLAT5(1,1,NITMP),PCLA5,PCLASLD5,PDVER5(1,1,NITMP),PVINTW5,PVINTWSLD5,&
 & 'LARCINATL')

IF (LRPLANE) THEN
! * Use PSINLA and PCOPHI to transfer origin point coordinates to LAPINEB
!   for "2 Omega vectorial a k" recalculation.
  IF(LADVF) THEN
    PSINLA5(KSTART:KPROF,1:NFLEVG,NITMP)=PLON5(KSTART:KPROF,1:NFLEVG,NITMP)
    PCOPHI5(KSTART:KPROF,1:NFLEVG,NITMP)=PLAT5(KSTART:KPROF,1:NFLEVG,NITMP)
    PSINLA(KSTART:KPROF,1:NFLEVG)=PLON(KSTART:KPROF,1:NFLEVG)
    PCOPHI(KSTART:KPROF,1:NFLEVG)=PLAT(KSTART:KPROF,1:NFLEVG)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEATL',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEATL
