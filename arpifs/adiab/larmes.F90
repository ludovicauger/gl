SUBROUTINE LARMES(KASLB1,KPROMA,KSTART,KPROF &
 &,KFLEV,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
 &,LDVERCOR,LDFINDVSEP &
 &,KULOUT,KBUF,KSTABUF &
 &,KITER,PVMAX1,PVMAX2 &
! === begin of obsolete SLNI3TL scheme ========================================
 &,LDVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,LDPLANE,LDSETTLS,LDELTRA &
 &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
 &,PVETAF,PVETAH,KRLEVX,KVAUTF,KVAUTN,PVCUICO,PVRLEVX &
 &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
 &,PDTSA,PDTS62,PDTS22,PDT &
 &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PNORDL,PNORDM &
 &,KVSEPC,KVSEPL &
 &,PLON,PLAT &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
! === begin of obsolete SLNI3TL scheme ========================================
 &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,PR,PS  &
 &,PUF,PVF &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
 &,CDLOCK)



#include "tsmbkind.h"

#ifdef DOC
!**** *LARMES - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!**   Interface.
!     ----------
!        *CALL* *LARMES(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          LDVERCOR- .T./.F.: thin layer hypothesis relaxed/applied.
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          KULOUT  - output logical unit.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KITER   - Number of iterations for computing the medium point.
!          PVMAX1  - For "(a/rs)*wind" above this value, print of a warning.
!          PVMAX2  - For "(a/rs)*wind" above this value, CALL ABOR1.
! === begin of obsolete SLNI3TL scheme ========================================
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
! ===  end  of obsolete SLNI3TL scheme ========================================
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL0   - U-component of "(a/rs)*wind", to be interpolated.
!          PVRL0   - V-component of "(a/rs)*wind", to be interpolated.
!          PWRL0   - "etadot", to be interpolated.
!          PURL    - U-component of "(a/rs)*wind".
!          PVRL    - V-component of "(a/rs)*wind".
!          PWRL    - "etadot".
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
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
!          PDTSA   - (0.5 PDT /a)
!          PDTS62  - (0.5 PDT /a)*(0.5 PDT /a)/6 
!          PDTS22  - (0.5 PDT /a)*(0.5 PDT /a)/2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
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
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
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
! === begin of obsolete SLNI3TL scheme ========================================
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
! ===  end  of obsolete SLNI3TL scheme ========================================
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          PUF     - U-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF     - V-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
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
!        Calls  LARCINA.
!        Is called by LAPINEA (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD after LAGRMIL and a part of CPLGDY2 written by
!        Maurice IMBARD     METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP): 21/11/1991.
!        K. YESSAD: February 1992 (optimisation, consistency with IO scheme).
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        M. HORTAL and K. YESSAD: March 1993 (in the research of the
!           trajectory, origin points are put on a layer at each iteration
!           in case of non interpolating vertical scheme).
!        K. YESSAD: NOVEMBER 1993. Optimisation of loop 215.
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!                                      + optimisation of loop 215.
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
!             - Simplification of treatment of NVLAG=2 formulation of
!               2D shallow-water continuity equation.
!             - Remove of useless quantity KBFLDOP.
!        R. Bubnova (25 JAN 1995):
!             - plane geometry after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995): 
!             - update number of dummy arguments in CALL LARCIN for
!               accurate version and second-order decentering in the
!               two-time level semi-lagrangian scheme.
!             - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF*:  Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        M. Janousek and R. Bubnova (3 JUN 1996):
!             - non-hydrostatic dynamics.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified by K. YESSAD (AUGUST 1996):
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-01-19 by C. Temperton:
!                 2D (SWE) options removed and transferred to LARMES2
!        Modified 98-03-04 by C. Temperton: remove redundant ILOC function
!        Modified 98-09-01 by N. Wedi:add new dummy variables to larcin
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call and
!               in call to LARCIN.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-09-21 by D. SALMOND : On demand Semi-Lagrangian comms
!        Modified 00-02-11 by C. Temperton: added KVSEP, LDFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified 99-11-16 by K. YESSAD:
!             - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!               'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified April 2000 by Malgorzata Szczech:
!             - bug corrections for thermodynamical ozon.
!             - add option "lhvo3" for thermodynamical ozon.
!        Renamed August 2000 by Deborah Salmond for split into _traj and _int
!        Modified 00-11-07 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - relaxation of thin layer hypothesis.
!         - Restore options with Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------
#endif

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
LOGICAL,INTENT(IN) ::  LDVERCOR
LOGICAL,INTENT(IN) ::  LDFINDVSEP
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KITER
REAL_B,INTENT(IN) ::  PVMAX1
REAL_B,INTENT(IN) ::  PVMAX2
! === begin of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN) ::  LDVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDELTRA
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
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
REAL_B,INTENT(IN) ::  PDTSA
REAL_B,INTENT(IN) ::  PDTS62
REAL_B,INTENT(IN) ::  PDTS22
REAL_B,INTENT(IN) ::  PDT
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
REAL_B,INTENT(IN) ::  PNORDL(KPROMA)
REAL_B,INTENT(IN) ::  PNORDM(KPROMA)

! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT) ::  KVSEPC
INTEGER_M,INTENT(INOUT) ::  KVSEPL

! * OUTPUT:
!   (apparent "INOUT" but actually "output" for PR and PS).
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLEV  (KPROMA,KFLEV)
! === begin of obsolete SLNI3TL scheme ========================================
INTEGER_M,INTENT(OUT) ::  KDLX(KFLEV)
! ===  end  of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(INOUT) ::  PR (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PS (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF(KPROMA,KFLEV)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(OUT) :: PDLO (KPROMA,KFLEV,0:3)
REAL_B,INTENT(OUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PVINTW(KPROMA,KFLEV,2:4)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN)  :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IHVI
INTEGER_M :: ILEV
INTEGER_M :: ILEVEXP
INTEGER_M :: ILEVM1
INTEGER_M :: ILEVP1
INTEGER_M :: IROFEXP
INTEGER_M :: IROT
INTEGER_M :: ISTESB
INTEGER_M :: ISTEST
INTEGER_M :: ITIP
INTEGER_M :: JITER
INTEGER_M :: JLEV
INTEGER_M :: JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLINTV

! * LOCAL REAL SCALARS:
REAL_B :: ZDTS22, ZDTS62, ZDTSA
REAL_B :: ZEW, ZEWX
REAL_B :: ZFAC
REAL_B :: ZINT
REAL_B :: ZLEVB, ZLEVO, ZLEVT
REAL_B :: ZMILI, ZMILS
REAL_B :: ZNOR, ZNOR2, ZNORX
REAL_B :: ZPU, ZPV
REAL_B :: ZRAP, ZRAPI, ZRAPS
REAL_B :: ZSPHSV
REAL_B :: ZUSDLI, ZUSDLS, ZUSELESS1, ZUSELESS2
REAL_B :: ZVMAX1, ZVMAX2

! * LOCAL REAL ARRAYS:
REAL_B :: ZWF(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARMES') CALL ABOR1('LARMES: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

ZNOR=_ZERO_
ZEW=_ZERO_
ZVMAX1=PVMAX1*PVMAX1
ZVMAX2=PVMAX2*PVMAX2

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
    ZEW =MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
  ENDDO
ENDDO

IF (ZNOR > ZVMAX1) THEN
  IF (LDVERCOR) THEN
    WRITE(KULOUT,*) ' MAX (a/rs)*V WIND=',SQRT(ZNOR)
  ELSE
    WRITE(KULOUT,*) ' MAX V WIND=',SQRT(ZNOR)
  ENDIF
ENDIF
IF (ZEW > ZVMAX1) THEN
  IF (LDVERCOR) THEN
    WRITE(KULOUT,*) ' MAX (a/rs)*U WIND=',SQRT(ZEW)
  ELSE
    WRITE(KULOUT,*) ' MAX U WIND=',SQRT(ZEW)
  ENDIF
ENDIF
IF (ZNOR > ZVMAX2) THEN
  ZNOR=_ZERO_
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZNORX=PVRL(JROF,JLEV)*PVRL(JROF,JLEV)
      ZNOR=MAX(ZNORX,ZNOR)
      IF(ZNOR == ZNORX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LDVERCOR) THEN
    WRITE(KULOUT,*) ' (a/rs)*V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ELSE
    WRITE(KULOUT,*) ' V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ENDIF
  WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
  IF (LDVERCOR) THEN
    CALL ABOR1(' !!!(a/rs)*V WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !!!V WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF
IF (ZEW > ZVMAX2) THEN
  ZEW=_ZERO_
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZEWX=PURL(JROF,JLEV)*PURL(JROF,JLEV)
      ZEW=MAX(ZEWX,ZEW)
      IF(ZEW == ZEWX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LDVERCOR) THEN
    WRITE(KULOUT,*) ' (a/rs)*U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ELSE
    WRITE(KULOUT,*) ' U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ENDIF
  WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
  IF (LDVERCOR) THEN
    CALL ABOR1(' !!!(a/rs)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !!!U WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF

IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
  ZDTS22=PDTS22*4._JPRB
  ZDTSA=PDTSA*2._JPRB
  ZDTS62=PDTS62*4._JPRB
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

! Computation of the norm of the real "(a/rs)*wind" vector.
! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
! then computation of the coordinates of the medium point "M".
! If (LDSETTLS=T or LDELTRA=T)
! and JITER < KITER the origin point "O" is computed
! instead of the medium point "M", and "M" is computed only at
! the last iteration (JITER = KITER).

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZFAC=REAL(KRLEVX,JPRB)/(PVETAF(KFLEV+1)-PVETAF(0))
  ISTEST=0
  ISTESB=0

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * computations on horizontal plans.

        PUF(JROF,JLEV)=PURL(JROF,JLEV)
        PVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZNOR2=( PURL(JROF,JLEV)*PURL(JROF,JLEV)&
         &+PVRL(JROF,JLEV)*PVRL(JROF,JLEV) )
        PCOPHI(JROF,JLEV)=_ONE_-ZDTS22*ZNOR2
        ZSPHSV=ZDTSA*(_ONE_-ZDTS62*ZNOR2)
        ZINT=( PURL(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL(JROF,JLEV)*PNORDM(JROF))*ZSPHSV
        PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV)=-( PURL(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV

!       * computations on a vertical.

        ZWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ZLEVO=PVETAF(JLEV)-PDT*PWRL(JROF,JLEV)
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-_HALF_)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-_HALF_)))
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=_HALF_*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * ZPU,ZPV are the coordinates of VM in the local repere
!         related to F.

        IF(LDSETTLS) THEN
          ZPU= _HALF_*(PR(JROF,JLEV)*PUF(JROF,JLEV)&
           &+PS(JROF,JLEV)*PVF(JROF,JLEV)&
           &+PURL(JROF,JLEV)*PNORDM(JROF)&
           &-PVRL(JROF,JLEV)*PNORDL(JROF))
          ZPV=_HALF_*(-PS(JROF,JLEV)*PUF(JROF,JLEV)&
           &+PR(JROF,JLEV)*PVF(JROF,JLEV)&
           &+PURL(JROF,JLEV)*PNORDL(JROF)&
           &+PVRL(JROF,JLEV)*PNORDM(JROF))
          ZWF(JROF,JLEV)=_HALF_*(ZWF(JROF,JLEV)+PWRL(JROF,JLEV))
        ELSE
          ZPU= PR(JROF,JLEV)*PUF(JROF,JLEV)+PS(JROF,JLEV)*PVF(JROF,JLEV)
          ZPV=-PS(JROF,JLEV)*PUF(JROF,JLEV)+PR(JROF,JLEV)*PVF(JROF,JLEV)
        ENDIF
        ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
        IF(JITER == KITER) THEN
          PCOPHI(JROF,JLEV) =_ONE_-PDTS22*ZNOR2
          ZSPHSV            =PDTSA*(_ONE_-PDTS62*ZNOR2)
!         * save (zpu,zpv) in (puf,pvf) with a rotation.
          PUF(JROF,JLEV)= ZPU*PNORDM(JROF)+ZPV*PNORDL(JROF)
          PVF(JROF,JLEV)=-ZPU*PNORDL(JROF)+ZPV*PNORDM(JROF)
        ELSE
          PCOPHI(JROF,JLEV) =_ONE_-ZDTS22*ZNOR2
          ZSPHSV            =ZDTSA*(_ONE_-ZDTS62*ZNOR2)
        ENDIF
        ZINT              =ZPV*ZSPHSV
        PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV) =-ZPU*ZSPHSV

!       * computations on a vertical.

        ZLEVO=PVETAF(JLEV)-PDT*ZWF(JROF,JLEV)
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-_HALF_)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-_HALF_)))
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=_HALF_*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  IF(ISTEST /= 0) THEN
    WRITE(KULOUT,'(A,I6,A)') ' SMILAG TRAJECTORY OUT OF ATM ',&
     &ISTEST,' TIMES.'
  ENDIF
  IF(ISTESB /= 0) THEN
    WRITE(KULOUT,'(A,I6,A)') ' SMILAG TRAJECTORY UNDERGROUND ',&
     &ISTESB,' TIMES.'
  ENDIF

! === begin of obsolete SLNI3TL scheme ========================================
  IF (LDVENIN) THEN

    DO JLEV=1,KFLEV
      ZMILS=_HALF_*(PVETAF(JLEV-1)+PVETAF(JLEV))
      ZMILS=REAL(INT(ZFAC*ZMILS)+1,JPRB)/ZFAC
      ZMILI=_HALF_*(PVETAF(JLEV+1)+PVETAF(JLEV))
      ZMILI=REAL(INT(ZFAC*ZMILI),JPRB)/ZFAC
      ZUSDLS=_ONE_/(ZMILS-PVETAF(JLEV))
      ZUSDLI=_ONE_/(ZMILI-PVETAF(JLEV))
      KDLX(JLEV)=0
      DO JROF=KSTART,KPROF
        ZLEVO=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        ZRAPS=(ZLEVO-PVETAF(JLEV))*ZUSDLS
        ZRAPI=(ZLEVO-PVETAF(JLEV))*ZUSDLI
        ZRAP=MAX(ZRAPS,ZRAPI)
        KDLX(JLEV)=MAX(KDLX(JLEV),INT(ZRAP))
      ENDDO
      IF (KDLX(JLEV) /= 0) THEN
        DO JROF=KSTART,KPROF
          ZLEVO=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
          ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
          ILEV=KVAUTN(NINT(ZLEVO*ZFAC))
!         * Adjustement of ILEV by +/-1 if necessary:
          IF(ZLEVO < PVETAF(ILEV)) THEN
            ILEVM1=MAX(ILEV-1,1)
            IF(ABS(ZLEVO-PVETAF(ILEVM1)) < PVETAF(ILEV)-ZLEVO) ILEV=ILEVM1
          ELSE
            ILEVP1=MIN(ILEV+1,KFLEV)
            IF(ABS(PVETAF(ILEVP1)-ZLEVO) < ZLEVO-PVETAF(ILEV)) ILEV=ILEVP1
          ENDIF
          PLEV(JROF,JLEV)=_HALF_*(PVETAF(ILEV)+PVETAF(JLEV))
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PLEV(JROF,JLEV)=PVETAF(JLEV)
        ENDDO
      ENDIF
    ENDDO

  ENDIF
! ===  end  of obsolete SLNI3TL scheme ========================================


!*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!   If (LDSETTLS=T or LDELTRA=T)
!   and JITER < KITER "(a/rs)*wind" is interpolated at
!   the origin point "O" instead of at the medium point "M".
!   In the other cases the wind is interpolated at "M".

    IHVI=0
    IROT=1
    ITIP=1
    LLINTV=.TRUE.

    CALL LARCINA(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
     &,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,IHVI,KBUF,KSTABUF,LDFINDVSEP,LLINTV &
! === begin of obsolete SLNI3TL scheme ========================================
     &,LDVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
     &,ITIP,IROT,LDPLANE &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
     &,PVETAF,PVETAH,KRLEVX,KVAUTF,KVAUTN,PVCUICO,PVRLEVX &
     &,PURL0,PVRL0,PWRL0 &
     &,KVSEPC,KVSEPL &
     &,PLON,PLAT &
     &,PR,PS &
     &,PUF,PVF,ZWF &
     &,KL0,KLH0,PDLO &
     &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
     &,ZUSELESS1,ZUSELESS2 &
     &,'LARCINA')

  ELSE

!!! There used to be an optional call here to LARCIN to interpolate
!!! quantities at the medium point for NxLAG=1 options 
!!! - no longer supported (it was broken anyway!).

  ENDIF

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARMES
