SUBROUTINE LARCINHA( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KHVI,KSTABUF,&
 & KTIP,KROT,LDPLANE,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PVETAF,PVETAH,KRLEVX,KVAUTH,PVCUICOH,PVRLEVX,&
 ! --- OUTPUT --------------------------------------------------------
 & KL0H,PDLOH,&
 & PDLATH,PCLAH,PDVERH,PVINTWH,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

!**** *LARCINHA  -  semi-LAgrangian scheme:(Trajectory)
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
!       - optionally, interpolates "(a/rs)*wind" field for next iteration 
!         of the algorithm to find the medium/departure point.

!       Version of LARCINA used for interlayer quantities.

!**   Interface.
!     ----------
!        *CALL* *LARCINHA(......)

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
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KTIP    - 1: interpolation grid for wind used in the traj research.
!                    2: interpolation grid for origin point (RHS of eqns).
!                    3: interpolation grid for origin point, U and V only
!                       (used in adjoint of semi-Lagrangian scheme). 
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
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
!                    and latitude) at full levels.
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude) at full levels.
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point
!                    at full levels.
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KRLEVX  - Dimension of KVAUTH
!          KVAUTH  - Help table for vertical box search: gives the number
!                    of the interlayer immediately above eta.
!          PVCUICOH- Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).

!        OUTPUT:
!          KL0H     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDLOH   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLATH  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLAH   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVERH  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTWH - Vertical cubic interpolation weights.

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

!        Called by LAIDEPH.
!        Calls (E)LASCAW.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. SMITH, mirrors the LAIDEP -> ELASCAW calling sequence.
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!   Original : AUGUST 2002.
!   Modifications:
!   Modified 03-05-01 by A. Bogatchev: add arg in call elascaw
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   F. Vana  2004-Nov: new argument PVINTDSH
!   K. Yessad and J. Vivoda (Mar 2005): move calculation of
!    ZSINCOH, ZCOSCOH, ZLEVH from LAIDEPH, and adapt the code
!    for spherical geometry also.
!   F.Vana  09-Jan-2007 new argument to ELASCAW
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpol. in NH+LGWADV.
!   F. Vana 28-Aug-2007 removing argument PVINTDSH
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   End Modifications
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX)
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTH(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICOH(4,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0H(KPROMA,0:KFLEV-1,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLOH(KPROMA,0:KFLEV-1,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLATH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLAH(KPROMA,0:KFLEV-1,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVERH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWH(KPROMA,0:KFLEV-1,2:4) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IUSELESS1(KGLN:KGLX)
INTEGER(KIND=JPIM) :: ILEVH(KPROMA,0:KFLEV-1)
INTEGER(KIND=JPIM) :: ILH0H(KPROMA,0:KFLEV-1,0:3)
INTEGER(KIND=JPIM) :: IDEP(KPROMA,0:KFLEV-1)

INTEGER(KIND=JPIM) :: IHOR, IWIS
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB)    :: ZVDERWH(KPROMA,0:KFLEV-1,2*KHVI,2*KHVI)
REAL(KIND=JPRB)    :: ZPHVWH(KPROMA,0:KFLEV-1,4*KHVI)
REAL(KIND=JPRB)    :: ZVINTWS(KPROMA,0:KFLEV-1,1:4)
REAL(KIND=JPRB)    :: ZCOSCOH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)    :: ZSINCOH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)    :: ZLONH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)    :: ZLATH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)    :: ZLEVH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)    :: ZWEI(KFLEV) 
REAL(KIND=JPRB)    :: ZVETAON,ZVETAOX,ZDEL_LON

REAL(KIND=JPRB)    :: ZLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)    :: ZLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)    :: ZP(KPROMA,KFLEV) 
REAL(KIND=JPRB)    :: ZQ(KPROMA,KFLEV) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elascaw.intfb.h"
#include "larche.intfb.h"
#include "lascaw.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINHA') CALL ABOR1('LARCINHA: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IHOR=1

! * Input variable IWIS for LASCAW.
IF (KTIP == 1) THEN
! * trajectory research.
  CALL ABOR1('LARCINHA: interpolation for trajectory search not coded.')
  IWIS=101
ELSEIF (KTIP == 2) THEN
! * origin point interpolations.
  IWIS=103+KHVI
ELSEIF (KTIP == 3) THEN
  IWIS=103
ENDIF

IF ( IWIS /= 103 ) THEN
!  CALL ABOR1('LARCINHA: only cubic Lagrange interpolation is coded.')
  WRITE(NULOUT,*) 'IWIS = ', IWIS
  IWIS = 103
ENDIF

ZVETAON=PVETAH(0)
ZVETAOX=PVETAH(KFLEV)

!     ------------------------------------------------------------------

!*       2.    COMPUTE INTERPOLATION WEIGHTS AND GRID.
!              ---------------------------------------

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ABOR1('LARCINHA: ELARCHE not coded for LGWADV=.T.')
    ! CALL ELARCHE(......)
  ENDIF

  ! * compute half level ZCOSCOH, ZSINCOH, ZLEVH:

  ! Obtain the departure points for half-level grid-points from the coordinates
  ! of full-level departure points.
  ! Notes:
  ! a) On the upper and lower boundaries there is no vertical displacement:
  !    that is, a particle initially on the upper or lower boundary remains
  !    within that boundary for all time.
  !    The horizontal displacement within these boundary surfaces is 
  !    obtained by vertical extrapolation of displacements at full-levels.
  !    The safest extrapolation is used: constant extrapolation.

  ! b) For interior half-levels, the departure point coordinates are
  !    obtained by averaging of the departure point coordinates on the
  !    two neighbouring full-levels. This averaging could be done using
  !    linear interpolation in eta or any other valid vertical coordinate.
  !    Logarithmic pressure thickness may offer desirable conservation
  !    properties if used for this purpose.
  !    Currently this average is done using a linear interpolation in eta.
  DO JLEV=1,KFLEV-1
    ZWEI(JLEV)=(PVETAH(JLEV)-PVETAF(JLEV))/(PVETAF(JLEV+1)-PVETAF(JLEV))
  ENDDO
  !! ZWEI(1:KFLEV)=0.5_JPRB

  DO JROF=KSTART,KPROF
    ! Horizontal coordinates of departure points for grid-points on upper
    ! and lower boundaries.
    ZSINCOH(JROF,0) = PSINCO(JROF,1)
    ZCOSCOH(JROF,0) = PCOSCO(JROF,1)
    ! Vertical coordinates reflecting zero normal displacement at boundaries
    ZLEVH(JROF,0) = 0.0_JPRB
  ENDDO

  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KPROF

      ! * computations on horizontal plans.
      ZSINCOH(JROF,JLEV) = PSINCO(JROF,JLEV) &
       & + ZWEI(JLEV) * ( PSINCO(JROF,JLEV+1) - PSINCO(JROF,JLEV) )  
      ZCOSCOH(JROF,JLEV) = PCOSCO(JROF,JLEV) &
       & + ZWEI(JLEV) * ( PCOSCO(JROF,JLEV+1) - PCOSCO(JROF,JLEV) )  

      ! * computations on a vertical.
      ZLEVH(JROF,JLEV) = PLEV(JROF,JLEV) &
       & + ZWEI(JLEV) * ( PLEV(JROF,JLEV+1) - PLEV(JROF,JLEV) )
      ZLEVH(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,ZLEVH(JROF,JLEV)))

    ENDDO
  ENDDO

  CALL ELASCAW( &
   ! --- INPUT ----------------------------------------------------------------
   & KASLB1,KPROMA,KSTART,KPROF,0,KFLEV-1,KGLN,KGLX,&
   & KDLUN,KDLUX,KDGUN,KDGUX,&
   & KFLDN,KFLDX,KSTABUF,IUSELESS1,IWIS,IHOR,KHVI,&
   & ZCOSCOH,ZSINCOH,ZLEVH,&
   & PVETAF,PVETAH,KVAUTH,PVCUICOH,KRLEVX,PVRLEVX,&
   ! --- OUTPUT ---------------------------------------------------------------
   & PDLATH,PCLAH(1,0,2),PDLOH(1,0,0),KL0H(1,0,0),ILH0H(1,0,0),&
   & ILEVH,PDVERH,PVINTWH,ZVINTWS,ZVDERWH,ZPHVWH,IDEP,&
   ! --- INPUT-TEST -----------------------------------------------------------
   & 'ELASCAW')  

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & KROT,ZLON,ZLAT,ZP,ZQ)

  ! * compute half level ZLONH, ZLATH, ZLEVH:

  ! Obtain the departure points for half-level grid-points from the coordinates
  ! of full-level departure points.
  ! Notes:
  ! a) On the upper and lower boundaries there is no vertical displacement:
  !    that is, a particle initially on the upper or lower boundary remains
  !    within that boundary for all time.
  !    The horizontal displacement within these boundary surfaces is 
  !    obtained by vertical extrapolation of displacements at full-levels.
  !    The safest extrapolation is used: constant extrapolation.

  ! b) For interior half-levels, the departure point coordinates are
  !    obtained by averaging of the departure point coordinates on the
  !    two neighbouring full-levels. This averaging could be done using
  !    linear interpolation in eta or any other valid vertical coordinate.
  !    Logarithmic pressure thickness may offer desirable conservation
  !    properties if used for this purpose.
  !    Currently this average is done using a linear interpolation in eta.
  !    Note that, for spherical geometry, the simplest way to do the
  !    average is to do it on the computational sphere (and this is also
  !    more consistent with the fact that SL interpolations are done
  !    on the computational sphere).
    
  DO JLEV=1,KFLEV-1
    ZWEI(JLEV)=(PVETAH(JLEV)-PVETAF(JLEV))/(PVETAF(JLEV+1)-PVETAF(JLEV))
  ENDDO
  !! ZWEI(1:KFLEV)=0.5_JPRB

  DO JROF=KSTART,KPROF
    ! Horizontal coordinates of departure points for grid-points on upper
    ! and lower boundaries.
    ZLONH(JROF,0) = ZLON(JROF,1)
    ZLATH(JROF,0) = ZLAT(JROF,1)
    ! Vertical coordinates reflecting zero normal displacement at boundaries
    ZLEVH(JROF,0) = 0.0_JPRB
  ENDDO

  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KPROF
      ! * computations on horizontal plans.
      IF ((ZLON(JROF,JLEV+1) - ZLON(JROF,JLEV)) > PI) THEN
        ZDEL_LON=ZLON(JROF,JLEV+1)-ZLON(JROF,JLEV)-PDEPI
      ELSEIF ((ZLON(JROF,JLEV+1) - ZLON(JROF,JLEV)) < -PI) THEN
        ZDEL_LON=ZLON(JROF,JLEV+1)-ZLON(JROF,JLEV)+PDEPI
      ELSE
        ZDEL_LON=ZLON(JROF,JLEV+1)-ZLON(JROF,JLEV)
      ENDIF
      ZLONH(JROF,JLEV)=ZLON(JROF,JLEV)+ZWEI(JLEV)*ZDEL_LON
    ENDDO
  ENDDO

  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KPROF
      ! * computations on horizontal plans (latitude).
      ZLATH(JROF,JLEV) = ZLAT(JROF,JLEV) &
       & + ZWEI(JLEV) * ( ZLAT(JROF,JLEV+1) - ZLAT(JROF,JLEV) )  
      ! * computations on a vertical.
      ZLEVH(JROF,JLEV) = PLEV(JROF,JLEV) &
       & + ZWEI(JLEV) * ( PLEV(JROF,JLEV+1) - PLEV(JROF,JLEV) )
      ZLEVH(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,ZLEVH(JROF,JLEV)))
    ENDDO
  ENDDO

  CALL LASCAW(&
   ! --- INPUT ----------------------------------------------------------------
   & KASLB1,KPROMA,KSTART,KPROF,0,KFLEV-1,KGLN,KGLX,&
   & KFLDN,KFLDX,KSTABUF,IUSELESS1,IWIS,IHOR,KHVI,&
   & P4JP,PIS2,PLSDEPI,PLATI,&
   & PIPI0,PIPI1,PIPI2,ZLONH,ZLATH,ZLEVH,&
   & PVETAF,PVETAH,KVAUTH,PVCUICOH,KRLEVX,PVRLEVX,&
   ! --- OUTPUT ---------------------------------------------------------------
   & PDLATH,PCLAH(1,0,2),PDLOH(1,0,0),KL0H(1,0,0),ILH0H(1,0,0),&
   & ILEVH,PDVERH,PVINTWH,ZVINTWS,ZVDERWH,ZPHVWH)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHA',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINHA

