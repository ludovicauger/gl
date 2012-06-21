SUBROUTINE LAIDEP(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
          &,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KHVI,LDFINDVSEP,KBUF,KSTABUF &
! === begin of obsolete SLNI3TL scheme ========================================
          &,LDVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
          &,LDADJO,LDPLANE &
          &,PINDX,PINDY &
          &,PVETAF,PVETAH,PVETAON,PVETAOX &
          &,KRLEVX,KVAUTF,KVAUTN,PVCUICO,PVRLEVX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,KVSEPC,KVSEPL &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PLON,PLAT &
          &,PO,PQ &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
          &,PVDERW,PHVW &
          &,CDLOCK)

#ifdef DOC
!**** *LAIDEP - semi-LAgrangian scheme:(Trajectory)
!               Interpolations corresponding to the DEParture (O).
!      (Before CY23R3, was the first part of LAINOR)

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that prepares for interpolations at the origin point
!      of the SL trajectory (computes interpolation grid and weights).


!**   Interface.
!     ----------
!        *CALL* *LAIDEP(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTART  - first element of arrays where computations are performed.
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
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
! === begin of obsolete SLNI3TL scheme ========================================
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
! ===  end  of obsolete SLNI3TL scheme ========================================
!          LDADJO  - .T.: called from LAPINEAD: only U and V to be interpolated.
!                    .F.: called from LAPINEA, normal set of interpolations.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).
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

!        INPUT AND OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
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
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINA.
!        Is called by LAPINEA and LAPINE5 (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGRORI written by Maurice IMBARD,
!        Pascal DUHAUT and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991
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
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 93-02-15 by K. YESSAD: replacing switch IWIS by IWISA and
!                                      IXLAG.
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        K. YESSAD (JAN 1995):
!             - Introduction of array PCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Remove of useless quantity KBFLDOP.
!        R. BUBNOVA (18 JAN 1995):
!             - plane geometry after developments of M. Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Add new dummy arguments KANTW, KANTT, KANTV, KANT0, KPTX to
!               enable use of LAINOR also for anterior point.
!             - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF* : Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        R. BUBNOVA and M. JANOUSEK (2 JUN 1996):
!             - non-hydrostatic dynamics.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Less severe vertical bounding for O/A.
!        Modified 98-01-19 by C. Temperton:
!               2D (SWE) options removed and transferred to LAINOR2
!        Modified 98-09-01 by N. Wedi:
!                 split physics in semi-lagrangian mode
!        K. YESSAD 98-05-06: new quantities PURL and PVRL if LD2TLFF1=.T..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!        Modified 98-05-27 by E. Holm:
!             - Order of ozoner changed in call and call to LARCIN.
!        Modified 99-11-16 by C. Temperton: added logical switch LADADJO.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 90-09-21 by D. Salmond : On demand Semi-Lagrangian comms
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified 00-11-16 by C. Temperton: added KVSEP, LDFINDVSEP.
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-07 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD: cleanings (remove useless variables),
!         update or correct some comments, especially in the context of the
!         introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!         are interpolated and no longer winds if lvercor=true).
!         Restore options using Hermite vertical interpolations.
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
LOGICAL,INTENT(IN) ::  LDFINDVSEP
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
! === begin of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN) ::  LDVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN) ::  LDADJO
LOGICAL,INTENT(IN) ::  LDPLANE
REAL_B,INTENT(IN) ::  PINDX(KPROMA)
REAL_B,INTENT(IN) ::  PINDY(KPROMA)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
REAL_B,INTENT(IN) ::  PVETAON
REAL_B,INTENT(IN) ::  PVETAOX
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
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

! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT) :: KVSEPC
INTEGER_M,INTENT(INOUT) :: KVSEPL
REAL_B,INTENT(INOUT)    :: PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)    :: PLEV(KPROMA,KFLEV)

! * OUTPUT (declaration INOUT for some output data to avoid some problems):
REAL_B,INTENT(OUT)      :: PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT)      :: PQ(KPROMA,KFLEV)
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
CHARACTER*6,INTENT(IN)  :: CDLOCK

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IROT, ITIP, JLEV, JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLINTV

! * LOCAL REAL SCALARS:
REAL_B :: ZUF0, ZURL0, ZVETAON, ZVETAOX, ZVF0, ZVRL0, ZWF0, ZWRL0

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAIDEP') CALL ABOR1('LAIDEP: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

ZVETAON=(_ONE_-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
ZVETAOX=(_ONE_-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

IF(LDPLANE) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!             computations on horizontal plans.

      PSINCO(JROF,JLEV)=_TWO_*PSINCO(JROF,JLEV)-PINDY(JROF)
      PCOSCO(JROF,JLEV)=_TWO_*PCOSCO(JROF,JLEV)-PINDX(JROF)

!             computations on a vertical.

      PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
      PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

    ENDDO
  ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!             computations on horizontal plans.

      PSINLA(JROF,JLEV)=_TWO_*PCOPHI(JROF,JLEV)*PSINLA(JROF,JLEV)&
       &-PGEMU (JROF)
      PSINCO(JROF,JLEV)=_TWO_*PCOPHI(JROF,JLEV)*PSINCO(JROF,JLEV)
      PCOSCO(JROF,JLEV)=_TWO_*PCOPHI(JROF,JLEV)*PCOSCO(JROF,JLEV)&
       &-PGSQM2(JROF)

!             computations on a vertical.

      PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
      PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

!             Computation of the angle <0,G> before calling LARCIN:

      PCOPHI(JROF,JLEV)=_TWO_*PCOPHI(JROF,JLEV)*PCOPHI(JROF,JLEV)-_ONE_

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCINA TO COMPUTE INTERPOLATION GRID AND WEIGHTS.
!              ----------------------------------------------------------

IROT=1
IF (LDADJO) THEN
  ITIP=3
ELSE
  ITIP=2
ENDIF

LLINTV=.FALSE.

!  Warning: ZURL0,ZVRL0,ZWRL0,ZUF0,ZVF0,ZWF0 are not
!           used in this call to LARCINA.

CALL LARCINA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
           &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KHVI,KBUF,KSTABUF,LDFINDVSEP,LLINTV &
! === begin of obsolete SLNI3TL scheme ========================================
           &,LDVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,ITIP,IROT,LDPLANE &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
           &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
           &,PVETAF,PVETAH,KRLEVX,KVAUTF,KVAUTN,PVCUICO,PVRLEVX &
           &,ZURL0,ZVRL0,ZWRL0 &
           &,KVSEPC,KVSEPL &
           &,PLON,PLAT,PO,PQ &
           &,ZUF0,ZVF0,ZWF0 &
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
           &,PVDERW,PHVW &
           &,'LARCINA')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAIDEP
