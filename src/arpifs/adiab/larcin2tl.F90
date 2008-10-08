SUBROUTINE LARCIN2TL(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,&
 & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KSTABUF,KBUFP,&
 & KWISA,KXLAG,KROT,LDPLANE,&
 & LDQMHW,LDQMHP,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
 & PURL0,PVRL0,&
 & PUSL,PVSL,PCSL,PUSL2,PVSL2,PCSL2,&
 & PURL05,PVRL05,&
 & PUSL5,PVSL5,PCSL5,PUSL25,PVSL25,PCSL25,&
 & PLON,PLAT,&
 & PO,PQ,&
 & PUF0,PVF0,&
 & PUF,PVF,PCF,&
 & PLON5,PLAT5,&
 & PO5,PQ5,&
 & PUF05,PVF05,&
 & PUF5,PVF5,PCF5,&
 & PUFZ,PVFZ,PUFZ5,PVFZ5,&
 & CDLOCK)  

!**** *LARCIN2TL -semi-LAgrangian scheme:   (tangent-linear version)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations (2-d model).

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
!       - interpolations.

!**   Interface.
!     ----------
!        *CALL* *LARCINTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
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
!          KBUFP   - position of the latitudes in the buffer.
!          KWISA   - switch :
!                    KWISA=1: medium point interpolations for wind
!                                to find trajectory.
!                    KWISA=3: origin point interp.
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.

!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching
!                    pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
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
! ------------------------ trajectory variables ---------------------------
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
! -------------------------------------------------------------------------
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PUSL    - Quantity to interpolate at O in the U-wind equation.
!          PVSL    - Quantity to interpolate at O in the V-wind equation.
!          PCSL    - Quantity to interpolate at O in the continuity equation.
!          PUSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PCSL2   - Second quantity to interpolate at O
!                    (if NVLAG=3) in the continuity equation.
! ------------------------ trajectory variables ---------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PUSL5   - Quantity to interpolate at O in the U-wind equation.
!          PVSL5   - Quantity to interpolate at O in the V-wind equation.
!          PCSL5   - Quantity to interpolate at O in the continuity equation.
!          PUSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PCSL25  - Second quantity to interpolate at O
!                    (if NVLAG=3) in the continuity equation.
! -------------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PUF     - Interpolated quantity at O in the U-wind equation.
!          PVF     - Interpolated quantity at O in the V-wind equation.
!          PCF     - Interpolated quantity at O in the continuity equation.
! ------------------------ trajectory variables ---------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PUF05   - Interpolated U-wind at the medium point.
!          PVF05   - Interpolated V-wind at the medium point.
!          PUF5    - Interpolated quantity at O in the U-wind equation.
!          PVF5    - Interpolated quantity at O in the V-wind equation.
!          PCF5    - Interpolated quantity at O in the continuity equation.
! -------------------------------------------------------------------------
!          PUFZ    - Interpolated quantity at 0 in the U-wind equation
!                    in the SL2TL scheme for case L2TLFF=.T.
!          PVFZ    - Interpolated quantity at 0 in the V-wind equation
!                    in the SL2TL scheme for case L2TLFF=.T.
! ------------------------ trajectory variables ---------------------------
!          PUFZ5   - Interpolated quantity at 0 in the U-wind equation
!                    in the SL2TL scheme for case L2TLFF=.T.
!          PVFZ5   - Interpolated quantity at 0 in the V-wind equation
!                    in the SL2TL scheme for case L2TLFF=.T.
! -------------------------------------------------------------------------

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

!        Called by LARMESTL, (ELARMESTL) and LAINORTL.
!        Calls LARCHETL, (ELARCHETL), LASCAWTL, (ELASCAWTL),
!              LAIDDITL, LAIDLITL.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/06/15
!        Modified 98-12-16 by C.Temperton: Cleaning, following LARCIN2.
!        Modified 99-01-06 by C.Temperton: NVLAG=1 option added.
!        Modified 99-09-30 by C.Temperton: Modified call to LASCAWTL.
!        Modified 00-03-07 by C.Temperton: Repairs following optimization
!                                          of 3-D semi-Lagrangian TL/AD
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 30-Jun-2008 by F. Vana: new interpolation data-flow
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM)               :: KBUFP(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG(6) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDQMHW 
LOGICAL           ,INTENT(IN)    :: LDQMHP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)                  :: PDSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)                  :: PC2P1 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)                  :: PLOCEN ! Argument NOT used
REAL(KIND=JPRB)                  :: PMUCEN ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)                  :: PGECLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGESLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF05(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF05(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCF5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ5(KPROMA) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDLAT(KPROMA)
REAL(KIND=JPRB) :: ZCLA (KPROMA,1,3)
REAL(KIND=JPRB) :: ZDLO (KPROMA,1,0:3)
REAL(KIND=JPRB) :: ZCLO (KPROMA,1,3,2)
REAL(KIND=JPRB) :: ZDLAT5(KPROMA)
REAL(KIND=JPRB) :: ZCLA5 (KPROMA,1,3)
REAL(KIND=JPRB) :: ZDLO5 (KPROMA,1,0:3)
REAL(KIND=JPRB) :: ZCLO5 (KPROMA,1,3,2)
REAL(KIND=JPRB) :: ZUF     (KPROMA)
REAL(KIND=JPRB) :: ZVF     (KPROMA)
REAL(KIND=JPRB) :: ZTF     (KPROMA)
REAL(KIND=JPRB) :: ZUF5    (KPROMA)
REAL(KIND=JPRB) :: ZVF5    (KPROMA)
REAL(KIND=JPRB) :: ZTF5    (KPROMA)

INTEGER(KIND=JPIM) :: IL0  (KPROMA,1,0:3)
INTEGER(KIND=JPIM) :: ILH0 (KPROMA,1,0:3)

INTEGER(KIND=JPIM) :: IHOR, IVLAG, IWIS, IWLAG, JROF  

! unused arguments in call to LASCAW/(ELASCAW)
! a) input - array dimensions omitted
INTEGER(KIND=JPIM) :: IUN_VAUTF(1)
REAL(KIND=JPRB) :: ZUN_SLD1(1)
REAL(KIND=JPRB) :: ZUN_SLD2(1)
REAL(KIND=JPRB) :: ZUN_SLD3(1)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_LEV(1)
REAL(KIND=JPRB) :: ZUN_VETAF(1)
REAL(KIND=JPRB) :: ZUN_VETAH(1)
REAL(KIND=JPRB) :: ZUN_VCUICO(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
! b) output - array dimensions kept for safety
INTEGER(KIND=JPIM) :: IUN_LEV(KPROMA,1)
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMA,1,3)
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMA,1,3,2)
REAL(KIND=JPRB) :: ZUN_DVER(KPROMA,1)
REAL(KIND=JPRB) :: ZUN_VINTW(KPROMA,1,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMA,1,3)
REAL(KIND=JPRB) :: ZUN_CLASLD5(KPROMA,1,3)
REAL(KIND=JPRB) :: ZUN_CLOSLD5(KPROMA,1,3,2)
REAL(KIND=JPRB) :: ZUN_DVER5(KPROMA,1)
REAL(KIND=JPRB) :: ZUN_VINTW5(KPROMA,1,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD5(KPROMA,1,3)

LOGICAL         :: LLSLHD,LLSLHDQUAD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laidditl.intfb.h"
#include "laidlitl.intfb.h"
#include "larchetl.intfb.h"
#include "lascawtl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCIN2TL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCIN2TL') CALL ABOR1('LARCIN2TL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! Switching off the SLHD related weights computation (not coded for 2D model)
LLSLHD=.FALSE.
LLSLHDQUAD=.FALSE.

IHOR=0

! * I[X]LAG:
IVLAG=KXLAG(1)
IWLAG=KXLAG(4)

! * Input variable IWIS for LASCAW.
IF (KWISA == 1) THEN
! * trajectory research.
  IWIS=201
ELSEIF (KWISA == 3) THEN
! * origin point interpolations.
  IWIS=203
ELSE
  IWIS=-999
  CALL ABOR1('LARCIN2TL: WRONG VALUE FOR IWIS')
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

IF (LDPLANE) THEN                  !! TL not done yet !!

! IF (KROT == 1) THEN
!   CALL ELARCHE(KPROMA,KSTART,KPROF,1,&
!    &PGEMU,PGSQM2,PGECLO,PGESLO,&
!    &PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
! ENDIF

! CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,1,KGLN,KGLX &
!  &,KDLUN,KDLUX,KDGUN,KDGUX &
!  &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0 &
!  &,PCOSCO,PSINCO,ZLEVUSELESS &
!  &,ZVETAFUSELESS,ZVETAHUSELESS,IVAUTFUSELESS &
!  &,ZVCUICOUSELESS,1,_ONE_ &
!  &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
!  &,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS &
!  &,ZHVWUSELESS &
!  &,'ELASCAW')

ELSE

  CALL LARCHETL(KPROMA,KSTART,KPROF,1,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
   & KROT,PLON,PLAT,PO,PQ,&
   & PLON5,PLAT5,PO5,PQ5)  

  CALL LASCAWTL(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX,&
   & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,&
   & LLSLHD,LLSLHDQUAD,&
   & P4JP,PIS2,PLSDEPI,PLATI,&
   & PIPI0,PIPI1,PIPI2,ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
   & PLON,PLAT,ZUN_LEV,PLON5,PLAT5,ZUN_LEV,&
   & ZUN_VETAF,ZUN_VETAH,IUN_VAUTF,&
   & ZUN_VCUICO,ZUN_VSLD,ZUN_VSLDW,1,1.0_JPRB,ZUN_KAPPA,ZUN_KAPPA,&
   & ZDLAT,ZCLA,ZUN_CLASLD,ZDLO,ZCLO,ZUN_CLOSLD,IL0(1,1,0),ILH0(1,1,0),IUN_LEV,&
   & ZUN_DVER,ZUN_VINTW,ZUN_VINTWSLD,&
   & ZDLAT5,ZCLA5,ZUN_CLASLD5,ZDLO5,ZCLO5,ZUN_CLOSLD5,&
   & ZUN_DVER5,ZUN_VINTW5,ZUN_VINTWSLD5)

ENDIF

!     ------------------------------------------------------------------

!*       3.    MEDIUM POINT INTERPOLATIONS OF WIND
!              FOR COMPUTATION OF MEDIUM POINT.
!              -----------------------------------

IF (KWISA == 1) THEN

! * Bilinear interpolations.
  CALL LAIDLITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
   & KFLDX,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1),&
   & IL0(1,1,1),PURL0,PURL05,PUF0,PUF05)  
  CALL LAIDLITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
   & KFLDX,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1),&
   & IL0(1,1,1),PVRL0,PVRL05,PVF0,PVF05)  

ENDIF

!     ------------------------------------------------------------------

!*       7.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA == 3) THEN

  IF (LDQMHW.OR.LDQMHP) THEN
    CALL ABOR1('LARCIN2TL: QUASI-MONOTONE OPTIONS NOT ALLOWED')
  ENDIF

  CALL LAIDDITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
   & KFLDX,ZCLA,ZDLO,ZCLO,ZCLA5,ZDLO5,ZCLO5,IL0(1,1,0),&
   & PUSL,PUSL5,PUF,PUF5)  
  CALL LAIDDITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
   & KFLDX,ZCLA,ZDLO,ZCLO,ZCLA5,ZDLO5,ZCLO5,IL0(1,1,0),&
   & PVSL,PVSL5,PVF,PVF5)  
  CALL LAIDDITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
   & KFLDX,ZCLA,ZDLO,ZCLO,ZCLA5,ZDLO5,ZCLO5,IL0(1,1,0),&
   & PCSL,PCSL5,PCF,PCF5)  

  IF (IWLAG == 3) THEN
!   Save PUF,PVF in case of refined treatment of
!   Coriolis term in 2TL scheme:
    DO JROF=KSTART,KPROF
      PUFZ(JROF)=PUF(JROF)
      PVFZ(JROF)=PVF(JROF)
      PUFZ5(JROF)=PUF5(JROF)
      PVFZ5(JROF)=PVF5(JROF)
    ENDDO
    CALL LAIDLITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
     & KFLDX,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1),&
     & IL0(1,1,1),PUSL2,PUSL25,ZUF,ZUF5)  
    CALL LAIDLITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
     & KFLDX,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1),&
     & IL0(1,1,1),PVSL2,PVSL25,ZVF,ZVF5)  
    DO JROF=KSTART,KPROF
      PUF(JROF)=PUF(JROF)+ZUF(JROF)
      PVF(JROF)=PVF(JROF)+ZVF(JROF)
      PUF5(JROF)=PUF5(JROF)+ZUF5(JROF)
      PVF5(JROF)=PVF5(JROF)+ZVF5(JROF)
    ENDDO
  ENDIF

  IF (IVLAG == 3) THEN
    CALL LAIDLITL(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
     & KFLDX,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1),&
     & IL0(1,1,1),PCSL2,PCSL25,ZTF,ZTF5)  
    DO JROF=KSTART,KPROF
      PCF(JROF)=PCF(JROF)+ZTF(JROF)
      PCF5(JROF)=PCF5(JROF)+ZTF5(JROF)
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCIN2TL',1,ZHOOK_HANDLE)
END SUBROUTINE LARCIN2TL

