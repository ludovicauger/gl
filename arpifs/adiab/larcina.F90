SUBROUTINE LARCINA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
          &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KHVI,KBUF,KSTABUF,LDFINDVSEP,LDINTV &
! === begin of obsolete SLNI3TL scheme ========================================
          &,LDVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
          &,KTIP,KROT,LDPLANE &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PVETAF,PVETAH,KRLEVX,KVAUTF,KVAUTN,PVCUICO,PVRLEVX &
          &,PURL0,PVRL0,PWRL0 &
          &,KVSEPC,KVSEPL &
          &,PLON,PLAT,PO,PQ &
          &,PUF0,PVF0,PWF0 &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
          &,PVDERW,PHVW &
          &,CDLOCK)


#ifdef DOC
!**** *LARCINA  -  semi-LAgrangian scheme:(Trajectory)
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

!**   Interface.
!     ----------
!        *CALL* *LARCINA(......)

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
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          LDINTV  - if .TRUE., interpolate "(a/rs)*wind" components.
! === begin of obsolete SLNI3TL scheme ========================================
!          LDVENIN - .T./.F.: non interpolating/interpolating vert. SL scheme.
! ===  end  of obsolete SLNI3TL scheme ========================================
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
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).
!          PURL0   - U-component of "(a/rs)*wind".
!          PVRL0   - V-component of "(a/rs)*wind".
!          PWRL0   - "etadot".

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-"(a/rs)*wind".
!          PVF0    - Interpolated V-"(a/rs)*wind".
!          PWF0    - Interpolated "etadot".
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
!          PVDERW  - weights to compute vertical derivatives necessary for
!                    Hermite cubic vertical interpolation.
!          PHVW    - Hermite vertical cubic interpolation weights.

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

!        Called by LARMES, ELARMES and LAIDEP.
!        Calls LARCHE, LAITLI, LASCAW, ELASCAW, ELARCHE.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP): 21/11/1991.
!        K. YESSAD: February 1992 (optimisation, consistency with IO scheme).
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 93-02-15 by K. YESSAD: replacing switch KWIS by KWISA and
!                                      KXLAG.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations
!        Modified 94-09-30 by M. Hortal: Quasi-monotone interpolations
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        Modified JAN 1995 by M. Tolstykh and K. YESSAD:
!               - CUD-5 interpolation for vertical interpolating scheme.
!               - CUD-5 interpolation for liquid water, ice and cloudiness.
!               - CUD-5 interpolation for options NVLAG=3, NWLAG=3, NTLAG=3.
!               - Merge of routines LAICDN and LAICDSW into LAICDD for
!                 horizontal CUD-5 interpolations.
!               - Harmonisation of conventions (notations, numbering of
!                 latitudes) in CUD-5 interpolations with 12 or 32 points
!                 interpolations routines.
!               - Introduction of array PCUDWM for optimisations of CUD-5
!                 meridian derivatives.
!               - Simplification of treatment of NVLAG=2 formulation of
!                 2D shallow-water continuity equation.
!               - Remove of useless quantity KBFLDOP.
!        Modified 95-01-17 by R. Bubnova:
!               - Plane geometry after developments of M. Janousek.
!        Modified by K. YESSAD (AUGUST 1995):
!               - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!               - Second-order decentering in two-time level SL scheme.
!               - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF* Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        Modified 96-06-03 by M. Janousek and R. Bubnova:
!               - non-hydrostatic dynamics and LCORAN option in plane geom.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone
!        Modified 96-04-17 by C. Temperton:
!               - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!        Modified 97-05-14 by C. Temperton:
!               - Options NVLAG=3 and NWLAG=3 added to SWE model
!        Modified 97-05-19 by C. Temperton:
!               - Strange quasi-monotone options removed from SWE model
!               - and add switch for linear/cubic interp. to find trajectory.
!        Modified 98-01-19 by C. Temperton:
!                 2D (SWE) options removed and transferred to LARCIN2
!        Modified 98-09-01 by N. Wedi:
!                 split physics in semi-lagrangian mode
!        Modified 98-03-20 by K. YESSAD: bug corrections.
!        Modified 98-05-07 by K. YESSAD: adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!               - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!               - complete declaration of dummy arguments.
!               - correction of false comments.
!               - improvement of code readability (indentation and numbering
!                 of comments for ex.).
!        Modified 98-05-27 by E. Holm: 
!               - Changed order of ozone in call and inside routine.
!        Modified 99-11-16 by C. Temperton: added KWISA(2)=4 option.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-09-21 by D.SALMOND: On Demand Semi-Lagrangian Comms
!        Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                           when NVLAG=3.
!        Modified 00-02-11 by C. Temperton: added computation of KVSEP
!        Modified 00-06-15 by C. Temperton: KVSEP -> KVSEPC,KVSEPL.
!                                           (and logic corrected!)
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'krlatx', 'kindlat' and 'pdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!        Modified 99-12-22 by C. Fischer: clean out call to elacudw
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-07 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD: cleanings (remove useless variables),
!         update or correct some comments, especially in the context of the
!         introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!         are interpolated and no longer winds if lvercor=true).
!         Restore options with Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"


IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KHVI
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
LOGICAL,INTENT(IN) ::  LDFINDVSEP
LOGICAL,INTENT(IN) ::  LDINTV
! === begin of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN) ::  LDVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
INTEGER_M,INTENT(IN) ::  KTIP
INTEGER_M,INTENT(IN) ::  KROT
LOGICAL,INTENT(IN) ::  LDPLANE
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
REAL_B,INTENT(IN) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLEV(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)

! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT) :: KVSEPC
INTEGER_M,INTENT(INOUT) :: KVSEPL

! * OUTPUT (declaration INOUT for some output data to avoid some problems):
REAL_B,INTENT(OUT)      :: PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PQ(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PUF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PVF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PWF0(KPROMA,KFLEV)
INTEGER_M,INTENT(INOUT) :: KL0(KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(INOUT) :: KLH0(KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT)    :: PDLO(KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT)    :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(INOUT) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(OUT)      :: PVDERW(KPROMA,KFLEV,2*KHVI,2*KHVI)
REAL_B,INTENT(OUT)      :: PHVW(KPROMA,KFLEV,4*KHVI)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN)  :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: ISEP (KPROMA)
INTEGER_M :: IUSELESS1(KGLN:KGLX)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IHOR, IMINSEP, IVSEP, IWIS, JLEV, JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLDONE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINA') CALL ABOR1('LARCINA: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IHOR=1

! * Input variable IWIS for LASCAW.
IF (KTIP == 1) THEN
! * trajectory research.
  IWIS=101
ELSEIF (KTIP == 2) THEN
! * origin point interpolations.
! === begin of obsolete SLNI3TL scheme ========================================
  IF (LDVENIN) THEN
    IWIS=205
  ELSE
! ===  end  of obsolete SLNI3TL scheme ========================================
    IWIS=103+KHVI
  ENDIF
ELSEIF (KTIP == 3) THEN
  IWIS=103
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
    CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
     &PGEMU,PGSQM2,PGECLO,PGESLO,&
     &PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
  ENDIF

  CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
   &,KDLUN,KDLUX,KDGUN,KDGUX &
   &,KFLDN,KFLDX,KSTABUF,IUSELESS1,IWIS,IHOR,KHVI &
   &,PCOSCO,PSINCO,PLEV &
   &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
   &,PDLAT,PCLA(1,1,2),PDLO(1,1,0),KL0(1,1,0),KLH0(1,1,0)&
   &,KLEV,PDVER,PVINTW,PVDERW,PHVW)

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,KROT,PLON,PLAT,PO,PQ)

  CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
   &,KFLDN,KFLDX,KSTABUF,IUSELESS1,IWIS,IHOR,KHVI &
   &,P4JP,PIS2,PLSDEPI,PLATI &
   &,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV &
   &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
   &,PDLAT,PCLA(1,1,2),PDLO(1,1,0),KL0(1,1,0),KLH0(1,1,0)&
   &,KLEV,PDVER,PVINTW,PVDERW,PHVW)

ENDIF

IF (LDFINDVSEP) THEN

  IVSEP=KVSEPC-1
  LLDONE=.FALSE.
  DO WHILE (.NOT.LLDONE)
    IVSEP=IVSEP+1
    DO JROF=KSTART,KPROF
      ISEP(JROF)=KLEV(JROF,IVSEP+1)-KLEV(JROF,1)
    ENDDO
    DO JLEV=2,KFLEV-IVSEP
      DO JROF=KSTART,KPROF
        ISEP(JROF)=MIN(ISEP(JROF),(KLEV(JROF,JLEV+IVSEP)-KLEV(JROF,JLEV)))
      ENDDO
    ENDDO
    IMINSEP=KFLEV
    DO JROF=KSTART,KPROF
      IMINSEP=MIN(IMINSEP,ISEP(JROF))
    ENDDO
    LLDONE = IMINSEP >= 4 .OR. IVSEP == KFLEV-1
  ENDDO
  IF (IMINSEP < 4) THEN
    CALL ABOR1('LARCINA: UNABLE TO COMPUTE NVSEPC')
  ENDIF
  KVSEPC=MAX(KVSEPC,IVSEP)

  IVSEP=KVSEPL-1
  LLDONE=.FALSE.
  DO WHILE (.NOT.LLDONE)
    IVSEP=IVSEP+1
    DO JROF=KSTART,KPROF
      ISEP(JROF)=KLEV(JROF,IVSEP+1)-KLEV(JROF,1)
    ENDDO
    DO JLEV=2,KFLEV-IVSEP
      DO JROF=KSTART,KPROF
        ISEP(JROF)=MIN(ISEP(JROF),(KLEV(JROF,JLEV+IVSEP)-KLEV(JROF,JLEV)))
      ENDDO
    ENDDO
    IMINSEP=KFLEV
    DO JROF=KSTART,KPROF
      IMINSEP=MIN(IMINSEP,ISEP(JROF))
    ENDDO
    LLDONE = IMINSEP >= 2 .OR. IVSEP == KFLEV-1
  ENDDO
  IF (IMINSEP < 2) THEN
    CALL ABOR1('LARCINA: UNABLE TO COMPUTE NVSEPL')
  ENDIF
  KVSEPL=MAX(KVSEPL,IVSEP)

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF ((a/rs)*U;(a/rs)*V;etadot)
!              FOR TRAJECTORY RESEARCH.
!              --------------------------------------------

!*      Trilinear interpolations.

IF (LDINTV) THEN
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
   &,PURL0,PUF0)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
   &,PVRL0,PVF0)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
   &,PWRL0,PWF0)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCINA
