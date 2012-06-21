SUBROUTINE ELARMES(KASLB1,KPROMA,KSTART,KPROF &
 &,KFLEV,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
 &,KVSEPC,KVSEPL,LDFINDVSEP &
 &,KULOUT,KBUF,KSTABUF &
 &,KITER,PVMAX1,PVMAX2,LDVENIN,LDPLANE,LDSETTLS,LDCUTRA &
 &,LDELTRA &
 &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
 &,PINDX,PINDY,PGMDTX,PGMDTY &
 &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
 &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
 &,PDT &
 &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PLON,PLAT &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
 &,PR,PS &
 &,PUF,PVF,PWF &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW)


#include "tsmbkind.h"

USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *ELARMES - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point I of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!      In ELARMES the trajectories are streight lines on the plane.

!**   Interface.
!     ----------
!        *CALL* *ELARMES(...)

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
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          KULOUT  - output logical unit.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KITER   - Number of iterations for computing the medium point.
!          PVMAX1  - For a wind above this value, print of a warning.
!          PVMAX2  - For a wind above this value, CALL ABOR1.
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDCUTRA - .T./.F.: Cobic/Trilinear interpolation for wind used in
!                    the algorithm of trajectory research.
!                    (currently only LDCUTRA=.F. is coded in the 3D model).
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - W-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PWRL    - W-component of the wind.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PGMDTX  - m * DELTA t / DELTA x.
!          PGMDTY  - m * DELTA t / DELTA y.
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sinus of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sinus of the grid-point geographical latitude.
!          PGSQM2  - cosinus of the grid-point geographical latitude.
!          PGECLO  - cosinus of the grid-point geographical longitude.
!          PGESLO  - sinus of the grid-point geographical longitude.

!        OUTPUT:
!          PLON    - x-coordinate of the "true" origin point.
!          PLAT    - y-coordinate of the "true" origin point.
!          PCOSCO  - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO  - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          PUF     - U-wind at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF     - V-wind velocity at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PWF     - Vertical velocity at the medium point necessary to
!                    find the positions of the medium and origin points.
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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINA.
!        Is called by LAPINEA (3D model)
!       !Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCINA, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        R. Bubnova after LARMES (by Karim Yessad) and developments
!        by Martin Janousek      CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : JANUARY 1995
!        Modifications:
!        M. EL ABED phasing with cy15t4
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-06-10 by C. Fischer: split for ELARMES2 +
!           remove ILOCV, LDVATRA + add LDSETTLS (Radmila's mod)
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-11-16 by K. YESSAD and I. GOSPODINOV:
!             - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!               'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified 00-11-10 by I. GOSPODINOV: phasing.
!        Modified 01-03-16 by M. Janousek: adaptation to on-demand s-L comm.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! INPUT:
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
INTEGER_M,INTENT(INOUT) ::  KVSEPC
INTEGER_M,INTENT(INOUT) ::  KVSEPL
LOGICAL,INTENT(IN) ::  LDFINDVSEP
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KITER
REAL_B,INTENT(IN) ::  PVMAX1
REAL_B,INTENT(IN) ::  PVMAX2
LOGICAL,INTENT(IN) ::  LDVENIN
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDCUTRA
LOGICAL,INTENT(IN) ::  LDELTRA
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PINDX(KPROMA)
REAL_B,INTENT(IN) ::  PINDY(KPROMA)
REAL_B,INTENT(IN) ::  PGMDTX(KPROMA)
REAL_B,INTENT(IN) ::  PGMDTY(KPROMA)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
INTEGER_M,INTENT(IN) ::  KRLEVX
REAL_B,INTENT(IN) ::  PVRLEVX
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PIS2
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

! OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLEV  (KPROMA,KFLEV)
INTEGER_M,INTENT(OUT) ::  KDLX(KFLEV)
REAL_B,INTENT(OUT) ::  PR (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PS (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PWF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PDLO (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(OUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PVINTW(KPROMA,KFLEV,2:4)

! LOCAL INTEGER:
INTEGER_M :: IHVI
INTEGER_M :: ILEV
INTEGER_M :: ILEVEXP
INTEGER_M :: ILEVM1
INTEGER_M :: ILEVP1
INTEGER_M :: IROFEXP
INTEGER_M :: IROT
INTEGER_M :: ISTESB
INTEGER_M :: ISTEST
INTEGER_M :: IWISA(4)
INTEGER_M :: JITER
INTEGER_M :: JLEV
INTEGER_M :: JROF

! LOCAL REAL:
REAL_B :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL_B :: ZEW, ZEWX
REAL_B :: ZFAC
REAL_B :: ZINDX, ZINDY, ZINEZ, ZINEZV(KPROMA)
REAL_B :: ZLEVB, ZLEVO, ZLEVT
REAL_B :: ZMILI, ZMILS
REAL_B :: ZNOR, ZNORX
REAL_B :: ZPU, ZPV
REAL_B :: ZRAP, ZRAPI, ZRAPS
REAL_B :: ZTXO, ZTYO
REAL_B :: ZUSDLI, ZUSDLS
REAL_B :: ZVMAX1, ZVMAX2

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*** The displacement matrix PR, PS is set here. It regards
!    possible NWLAG = 1 option, which is not interesting in
!    the case of the plane. If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PP, PQ matrix).

ZNOR=_ZERO_
ZEW=_ZERO_
ZDLUN=REAL(KDLUN,JPRB)
ZDLUX=REAL(KDLUX,JPRB)
ZDGUN=REAL(KDGUN,JPRB)
ZDGUX=REAL(KDGUX,JPRB)
ZVMAX1=PVMAX1*PVMAX1
ZVMAX2=PVMAX2*PVMAX2
DO JROF=KSTART,KPROF
  ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
   &(ZDLUX-PINDX(JROF))))*&
   &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
    ZEW =MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
    PR(JROF,JLEV)=_ONE_
    PS(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

IF (ZNOR > ZVMAX1) THEN
  WRITE(KULOUT,*) ' MAX V WIND=',SQRT(ZNOR)
ENDIF
IF (ZEW > ZVMAX1) THEN
  WRITE(KULOUT,*) ' MAX U WIND=',SQRT(ZEW)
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
  WRITE(KULOUT,*) ' V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
  CALL ABOR1(' !!!V WIND TOO STRONG, EXPLOSION!!!')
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
  WRITE(KULOUT,*) ' U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
  CALL ABOR1(' !!!U WIND TOO STRONG, EXPLOSION!!!')
ENDIF

IF (LDVENIN) THEN
  IWISA(3)=1
ELSE
  IWISA(3)=0
ENDIF

IF (LDCUTRA) THEN
  IWISA(4)=1
ELSE
  IWISA(4)=0
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".


! Computation of the coordinates of the medium point "M".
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

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

!         - Compute the relative coordinates of departure point of trajectory

        PUF(JROF,JLEV)=PURL(JROF,JLEV)
        PVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZTXO = ZINDX-_TWO_*PURL(JROF,JLEV)*PGMDTX(JROF)
        ZTYO = ZINDY-_TWO_*PVRL(JROF,JLEV)*PGMDTY(JROF)
        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(_ONE_-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(_ONE_-ZINEZ)

!         - Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

!         - Fill the array elements by coordinates of the middle point
!           Set the middle point to the arrival point if it is left or right
!           out of C+I zone

        IF((LDSETTLS.OR.LDELTRA).AND.(KITER /= 1)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = _HALF_*(ZTXO+ZINDX)*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = _HALF_*(ZTYO+ZINDY)*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ENDIF

!       * computations on a vertical.

        PWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ZLEVO=PVETAF(JLEV)-PDT*PWRL(JROF,JLEV)*ZINEZ
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-_HALF_)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-_HALF_)))
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER /= 1)) THEN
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
!         related to G.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

!         - Compute the relative coordinates of departure point of trajectory

        IF(LDSETTLS) THEN
          ZPU=_HALF_*(PUF(JROF,JLEV)+PURL(JROF,JLEV))
          ZPV=_HALF_*(PVF(JROF,JLEV)+PVRL(JROF,JLEV))
          PWF(JROF,JLEV)=_HALF_*(PWF(JROF,JLEV)+PWRL(JROF,JLEV)*ZINEZ)
        ELSE
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ENDIF

        ZTXO = ZINDX-_TWO_*ZPU*PGMDTX(JROF)
        ZTYO = ZINDY-_TWO_*ZPV*PGMDTY(JROF)

        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(_ONE_-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(_ONE_-ZINEZ)

!         - Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

!         - Fill the array elements by coordinates of the middle point
!           Set the middle point to the arrival point if it is left or right
!           out of C+I zone

        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = _HALF_*(ZTXO+ZINDX)*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = _HALF_*(ZTYO+ZINDY)*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ENDIF
        IF(JITER == KITER) THEN
!         * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
!           in plane geometry.
          PUF(JROF,JLEV)=ZPU
          PVF(JROF,JLEV)=ZPV
        ENDIF

!       * computations on a vertical.

        ZLEVO=PVETAF(JLEV)-PDT*PWF(JROF,JLEV)*ZINEZ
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


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!   If (LDSETTLS=T or LDELTRA=T)
!   and JITER < KITER the wind is interpolated at
!   the origin point "O" instead of at the medium point "M".
!   In the other cases the wind is interpolated at "M".

    IWISA(1)=1
    IWISA(2)=3
    IHVI=0
    IROT=0

    CALL LARCINA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,IHVI,KBUF,KSTABUF &
     &,KVSEPC,KVSEPL,LDFINDVSEP &
     &,IWISA,IROT,LDPLANE &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,PURL0,PVRL0,PWRL0 &
     &,PLON,PLAT &
     &,PR,PS &
     &,PUF,PVF,PWF &
     &,KL0,KLH0,PDLO &
     &,PDLAT,PCLA,KLEV,PDVER,PVINTW)

  ELSE

!!! There used to be an optional call here to LARCIN to interpolate
!!! quantities at the medium point for NxLAG=1 options
!!! - no longer supported (it was broken anyway!)

  ENDIF

ENDDO

RETURN
END SUBROUTINE ELARMES
