SUBROUTINE LAPINEAAD(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,PSLBUF1,&
! -----------------------------------------------------------------------
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,PURL,PVRL,PWRL,PKAPPA,&
! -----------------------------------------------------------------------
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,PURL5,PVRL5,PKAPPA5,&
! -----------------------------------------------------------------------
 & PLON,PLAT,PQX,PQY,&
 & PLON5,PLAT5,PQX5,PQY5,&
! -----------------------------------------------------------------------
 & KL0,PDLO,PCLO,PCLOSLD,PDLAT,PCLA,PCLASLD,PDVER,PVINTW,PVINTWSLD,&
! -----------------------------------------------------------------------
 & PCOSCO,PSINCO,PCOPHI,PSINLA,&
 & PLEV,&
 & PDLO5,PDLAT5,PDVER5,&
 & PCOSCO5,PSINCO5,PCOPHI5,PSINLA5,&
 & PLEV5,POUT5,&
! -----------------------------------------------------------------------
 & PUF5,PVF5,PWF5,&
 & KLOCK,CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,&
 & NFLEVG   ,NDGSAH   ,NDGENH   ,&
 & NRLEVX   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG 
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRPLANE
USE YOMDYNA  , ONLY : LSLHD    ,LSLHDQUAD
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,&
 & NTLAG    ,NITMP    ,VETAON   ,&
 & VETAOX   ,&
 & LSETTLST ,LELTRA   ,LADVF 
USE YOMCST   , ONLY : RPI
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2    ,&
 & RSLD1    ,RSLD2    ,RSLD3    ,RSLDW
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VETAF    ,&
 & VCUICO   ,VSLD     ,VSLDW    ,NVAUTF   ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
 & RC2P1    ,RC2M1    ,VRLEVX
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL
USE YEMGEO   , ONLY : EDELX    ,EDELY

!**** *LAPINEAAD* - semi-LAgrangian scheme:(Interpolation - Part A)
!                                               (adjoint version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.
!           First part of from 'old' LAPINEAD

!**   Interface.
!     ----------
!        *CALL* *LAPINEAAD(.....)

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
!          PSLBUF1 - semi-Lagrangian buffers for interpolations.
! -----------------------------------------------------------------------
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - "etadot"-component of the wind, to be interpolated.
!          PURL9   - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL9   - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL    - U-component of the wind for research of SL trajectory.
!          PVRL    - V-component of the wind for research of SL trajectory.
!          PWRL    - "etadot"-component of the wind for research of SL traj.
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! -----------------------------------------------------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL95  - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL95  - V-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL5   - U-component of the wind for research of SL trajectory.
!          PVRL5   - V-component of the wind for research of SL trajectory.
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! -----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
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
!          POUT5   - indicator of O point of the SL trajectory (for LAM only).
!                    If O lays inside the domain, the value is zero.

!        WORKSPACE: work arrays put as dummy arguments only to save memory.
!          These quantities are used in 'CALL LARMESAD/ELARMESAD'
!          or 'CALL LARCINAAD',
!          so see comments in these subroutines for meaning.

!          PQX
!          PQY
!          PQX5
!          PQY5
!          PUF5
!          PVF5
!          PWF5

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
!       Called by CALL_SL_AD.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF) 

! Modifications (list from LAPINEAD)
! -------------
!   Original : 99/10/15
!   Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                      when NVLAG=3 (contained zero!)
!   Modified 00-02-09 by C. Temperton: added PCL0 and PCL05 in call to
!                   LAINORAD (for improved vectorization in LARCINAD)
!                                      - also added NVSEP.
!   Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL. 
!   Modified August 2000 by Deborah Salmond to split into _traj and _int
!   Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!   Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!   Modified 2000-12  by A. Untch: vertical finite element scheme
!   Modified Oct 2000 by M. Szczech: no LADVAMV test for ozon 
!   Modified Jul 2001 by K. YESSAD: update dummy arguments of LAINOR.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   16-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   Modified 05-01-11 by C. Temperton: streamlining.
!   Modified 05-02-02 by C. Temperton: transfer computations from
!                            end of LAIDEPAD to start of LARMESAD.
!   D.Salmond     08-Feb-2005 New LAPINEAAD
!   K. Yessad     07-Sep-2005 Now calls directly LARCINAAD
!   Modified 21-06-2006 by F. Vana: LRPLANE=.T.
!   F. Vana       08-Jan-2007 KDEP for vectorized (LAM) adjoint
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   F. Vana       14-Aug-2008 Weights driven interpolation + optimization.
!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1,NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAPPA(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF5(KPROMA,NFLEVG,NITMP-1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,NFLEVG,0:3,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD(KPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD(KPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMA,NFLEVG,0:3,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,NFLEVG,NITMP)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(:) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)

REAL(KIND=JPRB) :: ZGMDTX(KPROMA)
REAL(KIND=JPRB) :: ZGMDTY(KPROMA)

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: IGLGLO, JGL, JROF, JLEV
INTEGER(KIND=JPIM) :: IWISA, IDIM, IROT, IL0(1,1,0:3)

LOGICAL :: LLSETTLST
LOGICAL :: LLOCK_UP

REAL(KIND=JPRB) :: ZDSTRET, ZDEPI

REAL(KIND=JPRB) :: ZUF0(1),ZVF0(1),ZWF0(1),ZWRL0(1),ZWRL05(1)
REAL(KIND=JPRB) :: ZDLO5(1,1,0:3),ZDLAT5(1,1),ZDVER5(1,1)

REAL(KIND=JPRB) :: ZWF(KPROMA,NFLEVG) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinaad.intfb.h"
#include "larmesad.intfb.h"
#include "elarmesad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEAAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEAAD') CALL ABOR1('LAPINEAAD: BAD NUMBER OF ARGUMENTS!')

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

IROT=1
IDIM=1
LLOCK_UP=.FALSE.
IWISA=3

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

IF (LRPLANE) THEN
! * Use PSINLA and PCOPHI to transfer origin point coordinates from LAPINEA5
!   before they are overwritten by "2 Omega vectorial a k". The perturbations
!   are stored there in LARCINB in order to be consistent with the NL code.
  IF(LADVF) THEN
    PLON5(KSTART:KPROF,1:NFLEVG,NITMP)=PSINLA5(KSTART:KPROF,1:NFLEVG,NITMP)
    PLAT5(KSTART:KPROF,1:NFLEVG,NITMP)=PCOPHI5(KSTART:KPROF,1:NFLEVG,NITMP)
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PLON(JROF,JLEV)=PSINLA(JROF,JLEV)
        PLAT(JROF,JLEV)=PCOPHI(JROF,JLEV)
        PSINLA(JROF,JLEV)=0.0_JPRB
        PCOPHI(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF


! * Remark: IL0,ZDLO5,ZDLAT5,ZDVER5,ZWRL0,ZWRL05,ZUF0,ZVF0,ZWF0
!   are not used in this call of LARCINAAD.

CALL LARCINAAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN,&
 & KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,ISTALAT,LSLHD,LSLHDQUAD,IWISA,IROT,&
 & NVSEPC,NVSEPL,LRPLANE,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
 & RIPI1(NDGSAH),RIPI2(NDGSAH),&
 & RSLD1(NDGSAH),RSLD2(NDGSAH),RSLD3(NDGSAH),&
 & RSLDW(1,1,NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,PKAPPA,&
 & PCOSCO5(1,1,NITMP),PSINCO5(1,1,NITMP),&
 & PSINLA5(1,1,NITMP),PCOPHI5(1,1,NITMP),PLEV5(1,1,NITMP),PKAPPA5,&
 & IL0,ZDLO5,ZDLAT5,ZDVER5,&
 & PDLO,PCLO,PCLOSLD,PDLAT,PCLA,PCLASLD,PDVER,PVINTW,PVINTWSLD,&
 & VETAF,VETAH,NVAUTF,VCUICO,VSLD,VSLDW,NRLEVX,VRLEVX,&
 & IDIM,NFLDSLB1,PSLBUF1,&
 & PURL9,PVRL9,ZWRL0,&
 & PURL95,PVRL95,ZWRL05,&
 & PLON,PLAT,PQX,PQY,&
 & ZUF0,ZVF0,ZWF0,&
 & PLON5(1,1,NITMP),PLAT5(1,1,NITMP),&
 & PQX5(1,1,NITMP),PQY5(1,1,NITMP),&
 & KLOCK,LLOCK_UP,'LARCINAAD')

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
IF (LRPLANE) THEN

  CALL ELARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH,&
   & NDGENH,KFLDN,KFLDX,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,NVSEPC,NVSEPL,&
   & NITMP,LRPLANE,LLSETTLST,LELTRA,&
   & NFLDSLB1,PSLBUF1,&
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
   & KL0,&
   & PLON5,PLAT5,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PQX5,PQY5,PDLO5,PDLAT5,PDVER5,POUT5,KLOCK,&
   & 'ELARMESAD')

ELSE

  CALL LARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH,&
   & NDGENH,KFLDN,KFLDX,&
   & NULOUT,ISTALAT,NVSEPC,NVSEPL,&
   & NVLAG,NWLAG,NTLAG,&
   & NITMP,LRPLANE,LLSETTLST,LELTRA,&
   & NFLDSLB1,PSLBUF1,&
   & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
   & PURL05,PVRL05,PWRL05,PURL5,PVRL5,&
   & VETAF,VETAH,VETAON,VETAOX,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
   & RDTSA,RDTS62,RDTS22,RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PGNORDL,PGNORDM,&
   & PLON,PLAT,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
   & KL0,PDLO5,PDLAT5,PDVER5,&
   & ZWF,&
   & PLON5,PLAT5,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PQX5,PQY5,&
   & PUF5,PVF5,PWF5,&
   & KLOCK,'LARMESAD')  

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEAAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEAAD
