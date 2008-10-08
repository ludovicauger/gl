SUBROUTINE LARCINATL( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,&
 & KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
 & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KSTABUF,LDSLHD,LDSLHDQUAD,&
 & KWISA,KROT,LDPLANE,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PSLD1,PSLD2,PSLD3,PSLDW,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,PVSLD,PVSLDW,PVRLEVX,&
 & PKAPPA,PKAPPA5,&
 & PURL0,PVRL0,PWRL0,&
 & PURL05,PVRL05,PWRL05,&
 ! --- OUTPUT --------------------------------------------------------
 & PLON,PLAT,PO,PQ,&
 & PUF0,PVF0,PWF0,&
 & PLON5,PLAT5,PO5,PQ5,&
 & KL0,KLH0,PDLO,PCLO,PCLOSLD,&
 & PDLAT,PCLA,PCLASLD,KLEV,PDVER,PVINTW,PVINTWSLD,&
 & PDLO5,PCLO5,PCLOSLD5,&
 & PDLAT5,PCLA5,PCLASLD5,PDVER5,PVINTW5,PVINTWSLD5,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

!**** *LARCINATL - semi-LAgrangian scheme:(Trajectory)
!                                        (tangent-linear version)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.
!       At last determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - optionally, interpolates wind field for next iteration
!         of the algorithm to find the medium/departure point.

!**   Interface.
!     ----------
!        *CALL* *LARCINATL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!          KWISA   - KWISA=1: interpolations for wind to find trajectory.
!                    KWISA=3: (E)LASCAWTL for origin point.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PSLD1   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD2   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD3   - auxiliary quantity for SLHD interpolation in latitude
!          PSLDW   - weights for SLHD Laplacian smoother in latitude
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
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
! ---------------------------- trajectory variables --------------------------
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
! ----------------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KRLEVX  - Dimension of KVAUTF
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          PVRLEVX - REAL(KRLEVX).
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! ---------------------------- trajectory variable ---------------------------
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! ----------------------------------------------------------------------------
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - "etadot"-component of the wind.
! ---------------------------- trajectory variables --------------------------
!          PURL05   - U-component of the wind.
!          PVRL05   - V-component of the wind.
!          PWRL05  - "etadot"-component of the wind.
! ----------------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PWF0    - Interpolated "etadot"-wind at the medium point.
! ---------------------------- trajectory variables --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
! ----------------------------------------------------------------------------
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
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - distances for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
! ---------------------------- trajectory variables --------------------------
!          PDLO5   - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO5   - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PCLOSLD5- weights for horizontal cubic interpolations in
!                    longitude, SLHD case (latitude rows 1, 2)
!          PDLAT5  - distance for horizontal linear interpolations
!                    in latitude
!          PCLA5   - weights for horizontal cubic interpolations
!                    in latitude
!          PCLASLD5- weights for horizontal cubic interpolations
!                    in latitude, SLHD case
!          PDVER5  - distances for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
!          PVINTWSLD5- vertical cubic interpolation weights, SLHD case
! ----------------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMESTL and LAIDEPTL.
!        Calls LARCHETL, LAITLITL, LASCAWTL.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original: 99/07/12
!        Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                           when NVLAG=3.
!        Modified 00-03-01 by C. Temperton: precompute functions for    
!                                           cubic interpolation.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-09 by C. Temperton: streamlining.    
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 05-01-11 by C. Temperton: streamlining.    
!        Modified 06-06-13 by F. Vana: LDPLANE=.T.
!        Modified 08-Jun-27 by F. Vana: weights driven interpolation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST    ,ONLY : RPI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)                  :: PDSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)                  :: PC2P1 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)                  :: PLOCEN ! Argument NOT used
REAL(KIND=JPRB)                  :: PMUCEN ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD3(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLDW(3,3,KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)                  :: PVETAH(0:KFLEV) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD(KPROMA,KFLEV,3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO5(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD5(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD5(KPROMA,KFLEV,3) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHOR, IWIS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZDEPI, ZPIS2
REAL(KIND=JPRB) :: ZDUM5(KPROMA,KFLEV)

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitlitl.intfb.h"
#include "elarchetl.intfb.h"
#include "larchetl.intfb.h"
#include "elascawtl.intfb.h"
#include "lascawtl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINATL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINATL') CALL ABOR1('LARCINATL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI
IHOR=1

! * Input variable IWIS for LASCAW.
IF (KWISA == 1) THEN
  ! * trajectory research.
  IWIS=101
ELSEIF (KWISA == 3) THEN
  ! * origin point interpolations.
  IWIS=103
ELSE
  IWIS=-999
  CALL ABOR1('LARCINATL: WRONG VALUE FOR IWIS')
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ELARCHETL(KPROMA,KSTART,KPROF,KFLEV,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PO,PQ,PLON,PLAT,&
     & PCOSCO5,PSINCO5,PO5,PQ5,PLON5,PLAT5)
  ENDIF

  CALL ELASCAWTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
     & KDLUN,KDLUX,KDGUN,KDGUX,&
     & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,&
     & LDSLHD,LDSLHDQUAD,&
     & PCOSCO,PSINCO,PLEV,&
     & PCOSCO5,PSINCO5,PLEV5,&
     & PVETAF,PVETAH,KVAUTF,&
     & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,PKAPPA5,&
     & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,&
     & KL0,KLH0,KLEV,PDVER,PVINTW,PVINTWSLD,&
     & PDLAT5,PCLA5,PCLASLD5,PDLO5,PCLO5,PCLOSLD5,&
     & PDVER5,PVINTW5,PVINTWSLD5,&
     & 'ELASCAWTL')

ELSE

  CALL LARCHETL(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,RPI,ZDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
   & KROT,PLON,PLAT,PO,PQ,&
   & PLON5,PLAT5,PO5,PQ5)  

  CALL LASCAWTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
   & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,&
   & LDSLHD,LDSLHDQUAD,&
   & P4JP,ZPIS2,PLSDEPI,PLATI,&
   & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW,PLON,PLAT,PLEV,&
   & PLON5,PLAT5,PLEV5,&
   & PVETAF,PVETAH,KVAUTF,&
   & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,PKAPPA5,&
   & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,KL0,KLH0,KLEV,&
   & PDVER,PVINTW,PVINTWSLD,&
   & PDLAT5,PCLA5,PCLASLD5,PDLO5,PCLO5,PCLOSLD5,&
   & PDVER5,PVINTW5,PVINTWSLD5 )

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------

IF (KWISA == 1) THEN

  !*      Trilinear interpolations.

  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PURL0,PURL05,PUF0,ZDUM5)  
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PVRL0,PVRL05,PVF0,ZDUM5)  
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PWRL0,PWRL05,PWF0,ZDUM5)  

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINATL',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINATL
