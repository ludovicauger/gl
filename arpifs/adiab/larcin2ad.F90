SUBROUTINE LARCIN2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX &
          &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF,KSTABUF,KBUFP &
          &,KWISA,KXLAG,KROT,LDPLANE &
          &,KDIM,KFLDSLB1,KSLB1,PSLBUF1 &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
          &,PURL0,PVRL0 &
          &,PUSL,PVSL,PCSL,PUSL2,PVSL2,PCSL2 &
          &,PURL05,PVRL05 &
          &,PUSL5,PVSL5,PCSL5,PUSL25,PVSL25,PCSL25 &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PUF0,PVF0 &
          &,PUF,PVF,PCF &
          &,PLON5,PLAT5 &
          &,PO5,PQ5 &
          &,PUF05,PVF05 &
          &,PUF5,PVF5,PCF5 &
          &,PUFZ,PVFZ)

USE PTRSLB1, ONLY: MSLB1UR0, MSLB1VR0, MSLB1U0, MSLB1V0, MSLB1SP0, & 
          &MSLB1U9, MSLB1V9, MSLB1SP9, &
          &RPARSL1
USE YOMSLREP, ONLY : LSLADREP
USE YOMLUN  , ONLY : NULOUT

#ifdef DOC
!**** *LARCIN2AD -semi-LAgrangian scheme:   (adjoint version)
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
!         square (more points if CUD-5 interpolation),
!         and of the interpolation point.
!       - interpolations.

!**   Interface.
!     ----------
!        *CALL* *LARCIN2AD(......)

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
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KWISA   - array containing switches.
!                    KWISA(1)=1: medium point interpolations for wind
!                                to find trajectory.
!                    KWISA(1)=2 (resp. 3, 4): medium (resp. origin, anterior)
!                                point interp.
!                    KWISA(2)=2          : 2D model.
!                    KWISA(4)=0 (resp. 1): linear (resp. cubic) interpolations
!                                          to find trajectory [N.B. KWISA(4)=1
!                                          only valid for 2D model]
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NQLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          KDIM    - number of independent updates
!          KFLDSLB1- second dimension of PSLBUF1
!          KSLB1   - third dimension of PSLBUF1
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the stretching
!                    pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PUF     - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF     - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PCF     - Interpolated quantity at the origin or medium point
!                    in the continuity equation.
! ------------------------ trajectory variables ---------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
! -------------------------------------------------------------------------
! ------------------------ trajectory variables ---------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PUSL5   - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL5   - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PCSL5   - Quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PUSL25  - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL25  - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PCSL25  - Second quantity to interpolate at the origin point
!                    (if NVLAG=3) in the continuity equation.
! -------------------------------------------------------------------------

!        OUTPUT:
! ------------------------ trajectory variables ---------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PUF05   - Interpolated U-wind at the medium point.
!          PVF05   - Interpolated V-wind at the medium point.
!          PUF5    - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF5    - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PCF5    - Interpolated quantity at the origin or medium point
!                    in the continuity equation.
! -------------------------------------------------------------------------
!          PUFZ    - Interpolated quantity at the origin point
!                    in the U component of momentum equation
!                    [used if L2TLFF=.T. in 2TL scheme]
!          PVFZ    - Interpolated quantity at the origin point
!                    in the V component of momentum equation
!                    [used if L2TLFF=.T. in 2TL scheme]
! -------------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PSLBUF1 - set of semi-Lagrangian buffers for interpolation.
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PUSL    - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL    - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PCSL    - Quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PUSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PCSL2   - Second quantity to interpolate at the origin point
!                    (if NVLAG=3) in the continuity equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMESAD, (ELARMESAD) and LAINORAD.
!        Calls LARCHEAD, (ELARCHEAD), LASCAWAD, (ELASCAWAD),
!              LAIDDITLAD, LAIDLITLAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/10/20
!        Modified 98-12-23 by C.Temperton: Cleaning, following LARCIN2.
!        Modified 99-01-06 by C.Temperton: NVLAG=1 option added.
!        Modified 99-06-23 by C.Temperton: L2TLFF option added.
!        Modified 99-10-01 by C.Temperton: Changed call to LASCAWAD.
!        Modified 00-03-06 by C.Temperton: Repairs following optimization
!                                          of 3-D adjoint.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: PLAT
REAL_B :: PLON
REAL_B :: PO
REAL_B :: PQ
REAL_B :: PUF0
REAL_B :: PVF0



!     INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KWISA(4)
INTEGER_M,INTENT(IN) ::  KXLAG(6)
INTEGER_M,INTENT(IN) ::  KROT
LOGICAL,INTENT(IN) ::  LDPLANE
INTEGER_M,INTENT(IN) ::  KDIM  
INTEGER_M,INTENT(IN) ::  KFLDSLB1
INTEGER_M,INTENT(IN) ::  KSLB1
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)
REAL_B,INTENT(IN) ::  PCOSCO5(KPROMA)
REAL_B,INTENT(IN) ::  PSINCO5(KPROMA)
REAL_B,INTENT(IN) ::  PSINLA5(KPROMA)
REAL_B,INTENT(IN) ::  PCOPHI5(KPROMA)
REAL_B,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCF(KPROMA)
REAL_B,INTENT(IN) ::  PUFZ(KPROMA)
REAL_B,INTENT(IN) ::  PVFZ(KPROMA)

!     OUTPUT:
REAL_B,INTENT(OUT) :: PLON5(KPROMA)
REAL_B,INTENT(OUT) :: PLAT5(KPROMA)
REAL_B,INTENT(OUT) :: PO5  (KPROMA)
REAL_B,INTENT(OUT) :: PQ5  (KPROMA)
REAL_B,INTENT(OUT) :: PUF05(KPROMA)
REAL_B,INTENT(OUT) :: PVF05(KPROMA)
REAL_B,INTENT(OUT) :: PUF5 (KPROMA)
REAL_B,INTENT(OUT) :: PVF5 (KPROMA)
REAL_B,INTENT(OUT) :: PCF5 (KPROMA)

!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PCOSCO(KPROMA)
REAL_B,INTENT(INOUT) :: PSINCO(KPROMA)
REAL_B,INTENT(INOUT) :: PSINLA(KPROMA)
REAL_B,INTENT(INOUT) :: PCOPHI(KPROMA)
REAL_B,INTENT(INOUT) :: PSLBUF1(KASLB1*KFLDSLB1*KSLB1)
REAL_B,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PUSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PVSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PCSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PCSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PUF(KPROMA)
REAL_B,INTENT(INOUT) :: PVF(KPROMA)

!     LOCAL:
REAL_B :: ZDLAT(KPROMA)
REAL_B :: ZCLA (KPROMA,1,2:4)
REAL_B :: ZDLO (KPROMA,1,0:3)
REAL_B :: ZDLAT5(KPROMA)
REAL_B :: ZCLA5 (KPROMA,1,2:4)
REAL_B :: ZDLO5 (KPROMA,1,0:3)
REAL_B :: ZFUN5 (KPROMA,1,12)
INTEGER_M :: IL0  (KPROMA,1,0:3)
INTEGER_M :: ILH0 (KPROMA,1,0:3)
REAL_B :: ZUF     (KPROMA)
REAL_B :: ZVF     (KPROMA)
REAL_B :: ZTF     (KPROMA)
REAL_B :: ZUF5    (KPROMA)
REAL_B :: ZVF5    (KPROMA)
REAL_B :: ZTF5    (KPROMA)
REAL_B :: ZINC    (KDIM+1,KPROMA)
REAL_B :: ZSIGN4  (KPROMA,4 ,1,2)
REAL_B :: ZSIGN12 (KPROMA,12,1,2)

INTEGER_M :: INC  (KDIM+1,KPROMA)
INTEGER_M :: IMAP4 (KPROMA,4 ,1)
INTEGER_M :: IMAP12(KPROMA,12,1)
INTEGER_M :: ISIGN(KFLDSLB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IHOR, ILEVUSELESS, IVAUTFUSELESS, IVAUTNUSELESS,&
             &INCA, ISEP, IVLAG, IWIS, IWLAG, JINC, JROF, JFLD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCUTRA

!     LOCAL REAL SCALARS
REAL_B :: ZDVER5USELESS, ZDVERUSELESS, &
          &ZLEV, ZLEV5USELESS, ZLEVUSELESS, ZVCUICOUSELESS, &
          &ZVETAFUSELESS, ZVETAHUSELESS, &
          &ZVINTW5USELESS, ZVINTWUSELESS, &
          &ZVDERWUSELESS, ZHVWUSELESS, ZD1, ZD2


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IHOR=0
ISEP=1

!     * I[X]LAG:
IVLAG=KXLAG(1)
IWLAG=KXLAG(4)

DO JFLD=1,KFLDSLB1
  IF(     RPARSL1(JFLD) ==  _ONE_ )THEN
    ISIGN(JFLD)=1
  ELSEIF( RPARSL1(JFLD) == -_ONE_ )THEN
    ISIGN(JFLD)=2
  ELSE
    CALL ABOR1("larcin2ad: RPARSL1 invalid sign")
  ENDIF
ENDDO


!     * Cubic interpolations required for trajectory or not.
IF (KWISA(4) == 1) THEN
  LLCUTRA=.TRUE.
ELSE
  LLCUTRA=.FALSE.
ENDIF

!     * Input variable IWIS for LASCAW.
IF (KWISA(1) == 1) THEN
!       * trajectory research.
  IF (LLCUTRA) THEN
    IWIS=203
  ELSE
    IWIS=201
  ENDIF
ELSEIF (KWISA(1) == 2) THEN
!       * medium point interpolations.
  IWIS=203
ELSEIF (KWISA(1) == 3) THEN
!       * origin point interpolations.
  IWIS=203
ELSE
  IWIS=-999
  CALL ABOR1('LARCIN2: WRONG VALUE FOR IWIS')
ENDIF


!     ZERO LOCAL ARRAYS:
ZDLAT(1:KPROMA)=_ZERO_
ZCLA(1:KPROMA,1,2:4)=_ZERO_
ZDLO(1:KPROMA,1,0:3)=_ZERO_

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!        (This is a repeat of the TRAJECTORY calculation)

!              Variables, the name of which ends by 'USELESS', are useless
!              in a 2D model.
!     ------------------------------------------------------------------

IF (LDPLANE) THEN    !! AD not yet coded !!

! IF (KROT == 1) THEN
!   CALL ELARCHE(KPROMA,KSTART,KPROF,1,&
!    &PGEMU,PGSQM2,PGECLO,PGESLO,&
!    &PCOSCO5,PSINCO5,PO5,PQ5,PLON5,PLAT5)
! ENDIF

! CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX &
!  &,KDLUN,KDLUX,KDGUN,KDGUX &
!  &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0 &
!  &,PCOSCO5,PSINCO5,ZLEVUSELESS &
!  &,ZVETAFUSELESS,ZVETAHUSELESS,IVAUTFUSELESS &
!  &,IVAUTNUSELESS,ZVCUICOUSELESS,1,_ONE_ &
!  &,ZDLAT5,ZCLA5(1,1,2),ZDLO5(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
!  &,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS &
!  &,ZHVWUSELESS)

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,1 &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
   &,KROT,PLON5,PLAT5,PO5,PQ5)

  CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX &
   &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0 &
   &,P4JP,PIS2,PLSDEPI,PLATI &
   &,PIPI0,PIPI1,PIPI2,PLON5,PLAT5 &
   &,ZLEVUSELESS,ZVETAFUSELESS,ZVETAHUSELESS &
   &,IVAUTFUSELESS,IVAUTNUSELESS,ZVCUICOUSELESS,1,_ONE_ &
   &,ZDLAT5,ZCLA5(1,1,2),ZDLO5(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
   &,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS &
   &,ZVDERWUSELESS,ZHVWUSELESS)

ENDIF

IF( LSLADREP )THEN
  IF( IWIS == 201 )THEN
    CALL LAIDLI_INIT(KASLB1,KPROMA,KSTART,KPROF,1,IL0(1,1,1),IMAP4,ZSIGN4)
  ELSEIF( IWIS == 203 )THEN
    CALL LAIDLI_INIT(KASLB1,KPROMA,KSTART,KPROF,1,IL0(1,1,1),IMAP4,ZSIGN4)
    CALL LAIDDI_INIT(KASLB1,KPROMA,KSTART,KPROF,1,IL0(1,1,0),IMAP12,ZSIGN12)
  ELSE
    CALL ABOR1('LARCINAD: INVALID IWIS')
  ENDIF
ENDIF

!     Precompute functions for cubic interpolation:

IF (LLCUTRA.OR.(KWISA(1) == 3).OR.(KWISA(1) == 2.AND.IVLAG == 1)) THEN

  DO JROF=KSTART,KPROF
    ZD1=ZDLO5(JROF,1,1)
    ZD2=ZDLO5(JROF,1,2)
    ZFUN5(JROF,1,1)=_HALF_*(ZD1+_ONE_)*(ZD1-_TWO_)*(ZD1-_ONE_)
    ZFUN5(JROF,1,2)=-_HALF_*(ZD1+_ONE_)*(ZD1-_TWO_)*ZD1
    ZFUN5(JROF,1,3)=ZD1*(ZD1-_ONE_)*(ZD1+_ONE_)/6._JPRB
    ZFUN5(JROF,1,4)=_HALF_*(ZD2+_ONE_)*(ZD2-_TWO_)*(ZD2-_ONE_)
    ZFUN5(JROF,1,5)=-_HALF_*(ZD2+_ONE_)*(ZD2-_TWO_)*ZD2
    ZFUN5(JROF,1,6)=ZD2*(ZD2-_ONE_)*(ZD2+_ONE_)/6._JPRB
    ZFUN5(JROF,1,7)=_HALF_*(3._JPRB*ZD1*ZD1-4._JPRB*ZD1-_ONE_)
    ZFUN5(JROF,1,8)=-_HALF_*(3._JPRB*ZD1*ZD1-_TWO_*ZD1-_TWO_)
    ZFUN5(JROF,1,9)=(3._JPRB*ZD1*ZD1-_ONE_)/6._JPRB
    ZFUN5(JROF,1,10)=_HALF_*(3._JPRB*ZD2*ZD2-4._JPRB*ZD2-_ONE_)
    ZFUN5(JROF,1,11)=-_HALF_*(3._JPRB*ZD2*ZD2-_TWO_*ZD2-_TWO_)
    ZFUN5(JROF,1,12)=(3._JPRB*ZD2*ZD2-_ONE_)/6._JPRB
  ENDDO

ENDIF
!     ------------------------------------------------------------------

!*       3.    MEDIUM POINT INTERPOLATIONS OF WIND
!              FOR COMPUTATION OF MEDIUM POINT.
!              -----------------------------------

IF (KWISA(1) == 1) THEN

!*        3.2  2D SHALLOW WATER MODEL.

  IF (LLCUTRA) THEN

!*        3.21 12 points interpolations.
    INCA=1
    CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1UR0,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1UR0)) &
     &,ZDLAT,ZCLA,ZDLO &
     &,ZDLAT5,ZCLA5,ZDLO5,ZFUN5,IL0(1,1,0)&
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PURL05,PUF0,PUF05)
    INCA=INCA+12
    CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1VR0,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1VR0)) &
     &,ZDLAT,ZCLA,ZDLO &
     &,ZDLAT5,ZCLA5,ZDLO5,ZFUN5,IL0(1,1,0)&
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PVRL05,PVF0,PVF05)
    INCA=INCA+12

  ELSE

!*        3.22 Linear interpolations.
    INCA=1
    CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1UR0,ISEP,IMAP4,ZSIGN4(1,1,1,ISIGN(MSLB1UR0)) &
     &,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)&
     &,IL0(1,1,1),INC(INCA,1),ZINC(INCA,1),KDIM,PURL05,PUF0,PUF05)
    INCA=INCA+4
    CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1VR0,ISEP,IMAP4,ZSIGN4(1,1,1,ISIGN(MSLB1VR0)) &
     &,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)&
     &,IL0(1,1,1),INC(INCA,1),ZINC(INCA,1),KDIM,PVRL05,PVF0,PVF05)
    INCA=INCA+4
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    MEDIUM POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

IF (KWISA(1) == 2.AND.IVLAG == 1) THEN

!*       5.01  12 points interpolations for semi lagrangian terms
!              in continuity equation (NVLAG=1).
!              (2D shallow water model).

  INCA=1
  CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
   &,KFLDX,KBUF,MSLB1SP0,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1SP0)) &
   &,ZDLAT,ZCLA,ZDLO &
   &,ZDLAT5,ZCLA5,ZDLO5,ZFUN5,IL0(1,1,0)&
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PCSL5,PCF,PCF5)
  INCA=INCA+12

ENDIF

!     ------------------------------------------------------------------

!*       7.    ORIGIN POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

IF (KWISA(1) == 3) THEN

!*       7.01 Interpolations for semi lagrangian terms
!              (2D shallow water model).

  INCA=1

  IF (IWLAG == 3) THEN
    DO JROF=KSTART,KPROF
      ZUF(JROF)=PUF(JROF)
      ZVF(JROF)=PVF(JROF)
    ENDDO
    CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1U0,ISEP,IMAP4,ZSIGN4(1,1,1,ISIGN(MSLB1U0)) &
     &,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)&
     &,IL0(1,1,1),INC(INCA,1),ZINC(INCA,1),KDIM,PUSL25,ZUF,ZUF5)
    INCA=INCA+4
    CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1V0,ISEP,IMAP4,ZSIGN4(1,1,1,ISIGN(MSLB1V0)) &
     &,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)&
     &,IL0(1,1,1),INC(INCA,1),ZINC(INCA,1),KDIM,PVSL25,ZVF,ZVF5)
    INCA=INCA+4
!       Save PUF,PVF in case of refined treatment of
!       Coriolis term in 2TL scheme:
    DO JROF=KSTART,KPROF
      PUF(JROF)=PUF(JROF)+PUFZ(JROF)
      PVF(JROF)=PVF(JROF)+PVFZ(JROF)
    ENDDO
  ENDIF

  IF (IVLAG == 3) THEN
    DO JROF=KSTART,KPROF
      ZTF(JROF)=PCF(JROF)
    ENDDO
    CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
     &,KFLDX,KBUF,MSLB1SP0,ISEP,IMAP4,ZSIGN4(1,1,1,ISIGN(MSLB1SP0)) &
     &,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)&
     &,IL0(1,1,1),INC(INCA,1),ZINC(INCA,1),KDIM,PCSL25,ZTF,ZTF5)
    INCA=INCA+4
  ENDIF

  CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
   &,KFLDX,KBUF,MSLB1U9,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1U9)) &
   &,ZDLAT,ZCLA,ZDLO &
   &,ZDLAT5,ZCLA5,ZDLO5,ZFUN5,IL0(1,1,0)&
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PUSL5,PUF,PUF5)
  INCA=INCA+12
  CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
   &,KFLDX,KBUF,MSLB1V9,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1V9)) &
   &,ZDLAT,ZCLA,ZDLO &
   &,ZDLAT5,ZCLA5,ZDLO5,ZFUN5,IL0(1,1,0)&
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PVSL5,PVF,PVF5)
  INCA=INCA+12
  CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN &
   &,KFLDX,KBUF,MSLB1SP9,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1SP9)) &
   &,ZDLAT,ZCLA,ZDLO &
   &,ZDLAT5,ZCLA5,ZDLO5,ZFUN5,IL0(1,1,0)&
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PCSL5,PCF,PCF5)
  INCA=INCA+12
!  for completeness!   (not really necessary)
  IF (IWLAG == 3) THEN
    DO JROF=KSTART,KPROF
      PUF5(JROF)=PUF5(JROF)+ZUF5(JROF)
      PVF5(JROF)=PVF5(JROF)+ZVF5(JROF)
    ENDDO
  ENDIF
  IF (IVLAG == 3) THEN
    DO JROF=KSTART,KPROF
      PCF5(JROF)=PCF5(JROF)+ZTF5(JROF)
    ENDDO
  ENDIF

ENDIF

! Finally, do all the updates together:

!!! NOTE: On no account should the following loop ordering be changed!
!!! (loop on JINC must be innermost for vectorization;
!!! outer loop must be on JROF for reproducibility)

INCA=INCA-1
DO JROF=KSTART,KPROF
!OCL NOVREC
  DO JINC=1,INCA
    PSLBUF1(INC(JINC,JROF))=PSLBUF1(INC(JINC,JROF)) &
     & +ZINC(JINC,JROF)
  ENDDO
ENDDO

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

IF (LDPLANE) THEN                  !! AD not done yet !!

! IF (KROT == 1) THEN
!   CALL ELARCHE(KPROMA,KSTART,KPROF,1,&
!    &PGEMU,PGSQM2,PGECLO,PGESLO,&
!    &PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
! ENDIF

! CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX &
!  &,KDLUN,KDLUX,KDGUN,KDGUX &
!  &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR &
!  &,PCOSCO,PSINCO,ZLEVUSELESS,ZVETAFUSELESS &
!  &,ZVETAHUSELESS,IVAUTFUSELESS,IVAUTNUSELESS &
!  &,ZVCUICOUSELESS,1,_ONE_ &
!  &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
!  &,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS &
!  &,ZHVWUSELESS)

ELSE

  CALL LASCAWAD(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX &
   &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR &
   &,P4JP,PIS2,PLSDEPI,PLATI &
   &,PIPI0,PIPI1,PIPI2,PLON,PLAT,ZLEV,PLON5,PLAT5 &
   &,ZLEV5USELESS,ZVETAFUSELESS,ZVETAHUSELESS &
   &,IVAUTFUSELESS,IVAUTNUSELESS,ZVCUICOUSELESS,1,_ONE_ &
   &,ZDLAT,ZCLA,ZDLO,ZDVERUSELESS,ZVINTWUSELESS)

  CALL LARCHEAD(KPROMA,KSTART,KPROF,1 &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
   &,KROT,PLON,PLAT,PO,PQ &
   &,PLON5,PLAT5,PO5,PQ5)

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCIN2AD
