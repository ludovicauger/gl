SUBROUTINE LAPINEA5(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,&
 & PURL05,PVRL05,PWRL05,&
 & PURL5,PVRL5,PWRL5,&
 & PKAPPA5,&
 & PLON5,PLAT5,PR5,PS5,&
 & PUF5,PVF5,PWF5,&
 & KL0,KLH0,PDLO5,PCLO5,PCLOSLD5,&
 & PDLAT5,PCLA5,PCLASLD5,PDVER5,PVINTW5,PVINTWSLD5,&
 & PCOSCO5,PSINCO5,PCOPHI5,PSINLA5,&
 & PLEV5,POUT5,KDEP,&
 & LD_AD,&
 & CDLOCK)  

!**** *LAPINEA5* - semi-LAgrangian scheme:(Trajectory)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Computes the medium point then the origin point.
!           Computes the weights ready for interpolations at origin point.
!           Trajectory version of LAPINEA.

!**   Interface.
!     ----------
!        *CALL* *LAPINEA5(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KSTGLO  - global offset into nproma buffer.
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
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot", to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PWRL5   - "etadot" for research of medium point.
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! -----------------------------------------------------------------------

!        INPUT AND OUTPUT:
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
! ----------------------- trajectory variables --------------------------
!          PDLO5   - distances for horizontal interpolation in longitude
!                    (latitude rows 0, 1, 2, 3)
!          PCLO5   - weights for horizontal interpolation in longitude
!                    (latitude rows 1, 2)
!          PCLOSLD5  - idem for SLHD
!          PDLAT5  - distance for horizontal interpolation in latitude
!          PCLA5   - weights for horizontal cubic interpolation
!                    in latitude
!          PCLASLD5  - idem for SLHD
!          PDVER5  - distance for vertical linear interpolation
!          PVINTW5 - weights for vertical cubic interpolation
!          PVINTWSLD5 - idem for SLHD
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
!          POUT5   - equal to 0 if O lays inside the computational area,
!                    otherwise contains sum of increments for each
!                    direction for which it is out of domain.
!          KDEP    - indication of the interpolation stencil latitudial
!                    dependences (used for LVECADIN=.T. option in adjoint)
! -----------------------------------------------------------------------

!        INPUT:
!          LD_AD   - T: LAPINEA5 is called in the adjoint model.
!                    F: LAPINEA5 is called in the linear tangent model.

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
!       Called by CALL_SL_AD and CALL_SL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/10/15
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-09 by C. Temperton: added PCL0 and PCL05 in call to
!                        LAINORAD (for improved vectorization in LARCINAD)
!                                           - also added NVSEP.
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL. 
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-10 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD: update dummy arguments of LAIDEP.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 05-01-11 by C. Temperton: streamlining.
!        D.Salmond     08-Feb-2005 SLADJTR replaced by LARMES5
!        F. Vana       Nov-2004  one more dummy to LAIDEP
!        K. Yessad     07-Sep-2005 Now calls directly LARCINA.
!        F. Vana       01-Jun-2006 LRPLANE=.T.
!        F. Vana       08-Jan-2007  fix + vectorization in LAM adjoint 
!        F. Vana       Nov-2004  one less dummy to LARCINA
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        30-Jun-2008 J. Masek New arg PCLO5, updated arguments of LARCINA.
!        F. Vana       14-Aug-2008 Weights driven interpolation + KDEP optim.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
 & NDLUXG   ,NFLEVG   ,NDGSAH   ,NDGENH   ,&
 & NRLEVX  
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY :    LRPLANE
USE YOMCST   , ONLY : RPI
USE YOMDYN   , ONLY : NITMP    ,VETAON   ,&
 & VETAOX   ,LSETTLST ,LELTRA   ,LADVF 
USE YOMDYNA  , ONLY : LSLHD    ,LSLHDQUAD
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2   ,&
 & RSLD1   ,RSLD2   ,RSLD3   ,RSLDW
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VETAF    ,&
 & VCUICO   ,NVAUTF   ,VSLD     ,VSLDW    ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
 & RC2P1    ,RC2M1    ,VRLEVX  
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE  
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YEMGEO   , ONLY : EDELX    ,EDELY

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KSTGLO ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)                  :: PGM(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWF5(KPROMA,NFLEVG,NITMP-1) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMA,NFLEVG,0:3,NITMP) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO5(KPROMA,NFLEVG,0:3,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO5(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLD5(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLD5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD5(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT5(KPROMA,NFLEVG,NITMP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDEP(KPROMA,NFLEVG)
LOGICAL           ,INTENT(IN)    :: LD_AD
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGMDTX(KPROMA)
REAL(KIND=JPRB) :: ZGMDTY(KPROMA)
REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: ILEV(KPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)

INTEGER(KIND=JPIM) :: IGLGLO, IHVIO, IVSEPC, IVSEPL, JGL
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ITIP
LOGICAL :: LLSETTLST, LLVSEP
LOGICAL :: LLINTV, LLSLHD, LLSLHDQUAD

REAL(KIND=JPRB) :: ZUF0(1), ZURL0(1), ZVF0(1)
REAL(KIND=JPRB) :: ZVRL0(1), ZWF0(1), ZWFSM(1), ZWRL0(1)

REAL(KIND=JPRB) :: ZDEPI, ZDSTRET

REAL(KIND=JPRB), ALLOCATABLE :: ZUN_VDERW(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZUN_HVW(:,:,:)
REAL(KIND=JPRB) :: ZVINTWS5(KPROMA,NFLEVG,1:4)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"
#include "elarmes5.intfb.h"
#include "larmes5.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEA5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEA5') CALL ABOR1('LAPINEA5: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:

ZDEPI=2.0_JPRB*RPI
ZDSTRET=2.0_JPRB*RSTRET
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

!              FIRST RERUN TRAJECTORY CALCULATIONS
!              -----------------------------------

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)

IF(LRPLANE) THEN
  CALL ELARMES5(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,&
   & KFLDN,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,NITMP,&
   & LLSLHD,LLSLHDQUAD,&
   & LRPLANE,LLSETTLST,LELTRA,&
   & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
   & PINDX,PINDY,ZGMDTX,ZGMDTY,&
   & VETAF,VETAH,VETAON,VETAOX,NRLEVX,NVAUTF,VCUICO,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
   & RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PLON5,PLAT5,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PR5,PS5,&
   & PUF5,PVF5,&
   & KL0,KLH0,PDLO5,&
   & PDLAT5,ILEV,PDVER5,POUT5,&
   & 'ELARMES5')  

ELSE

  CALL LARMES5(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,&
   & KFLDN,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,NITMP,&
   & LLSLHD,LLSLHDQUAD,&
   & LRPLANE,LLSETTLST,LELTRA,&
   & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
   & VETAF,VETAH,VETAON,VETAOX,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
   & RDTSA,RDTS62,RDTS22,RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PGNORDL,PGNORDM,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PLON5,PLAT5,PR5,PS5,PUF5,PVF5,PWF5,&
   & KL0,KLH0,PDLO5,PDLAT5,ILEV,PDVER5,&
   & 'LARMES5')  

ENDIF

!     ------------------------------------------------------------------

IHVIO=0
LLVSEP=.FALSE.

IF(LD_AD)THEN
  ALLOCATE(ZUN_VDERW(KPROMA,NFLEVG,2*IHVIO,2*IHVIO))
  ALLOCATE(ZUN_HVW(KPROMA,NFLEVG,4*IHVIO))

  IF (LRPLANE.AND.LADVF) THEN
  !*Use PSINLA and PCOPHI to transfer origin point coordinates to LAPINEAAD
  ! before they are recalculated by "2 Omega vectorial a k" recalculation.
    PSINLA5(KSTART:KPROF,1:NFLEVG,NITMP)=PLON5(KSTART:KPROF,1:NFLEVG,NITMP)
    PCOPHI5(KSTART:KPROF,1:NFLEVG,NITMP)=PLAT5(KSTART:KPROF,1:NFLEVG,NITMP)
  ENDIF

  IROT=1
  ITIP=3

  LLINTV=.FALSE.

  !  Warning: ZURL0,ZVRL0,ZWRL0,ZUF0,ZVF0,ZWF0,ZWFSM are not
  !           used in this call to LARCINA.

  CALL LARCINA(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,&
   & NDGSAH,NDGENH,KFLDN,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & IHVIO,ISTALAT,LLVSEP,LSLHD,LSLHDQUAD,LLINTV,&
   & ITIP,IROT,LRPLANE,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & RSLD1(NDGSAH),RSLD2(NDGSAH),RSLD3(NDGSAH),&
   & RSLDW(1,1,NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO5(1,1,NITMP),PSINCO5(1,1,NITMP),&
   & PSINLA5(1,1,NITMP),PCOPHI5(1,1,NITMP),PLEV5(1,1,NITMP),&
   & VETAF,VETAH,NRLEVX,NVAUTF,VCUICO,VSLD,VSLDW,&
   & VRLEVX,PKAPPA5,ZURL0,ZVRL0,ZWRL0,&
   & IVSEPC,IVSEPL,&
   & PLON5(1,1,NITMP),PLAT5(1,1,NITMP),PR5(1,1,NITMP),PS5(1,1,NITMP),&
   & ZUF0,ZVF0,ZWF0,ZWFSM,&
   & KL0(1,1,0,NITMP),KLH0(1,1,0),PDLO5(1,1,0,NITMP),&
   & PCLO5,PCLOSLD5,&
   & PDLAT5(1,1,NITMP),PCLA5,PCLASLD5,ILEV,&
   & PDVER5(1,1,NITMP),PVINTW5,PVINTWSLD5,ZVINTWS5,&
   & ZUN_VDERW,ZUN_HVW,KDEP,&
   & 'LARCINA')

  DEALLOCATE(ZUN_VDERW)
  DEALLOCATE(ZUN_HVW)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEA5',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEA5
