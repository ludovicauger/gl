SUBROUTINE LAINOR(LDFULLIMP &
          &,KASLB1,KPROMA,KPROMVC &
          &,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
          &,KHVI,LDHVSV,LDHVO3 &
          &,LDFINDVSEP,LDADJO &
          &,LDVERCOR,LDADVFW &
          &,KFPASS,KBUF &
          &,KVLAG,KWLAG,KTLAG,KSVDLAG,KSPDLAG &
! === begin of obsolete SLNI3TL scheme ========================================
          &,LDVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
          &,LDPLANE,LDNHDYN &
          &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
          &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD &
          &,LDSLPHY,LDADVO3,LDADVL,LDADVI,LDADVA,LD2TLFF1 &
          &,PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
          &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PX &
          &,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9 &
          &,PVCRSSAL9 &
! === begin of obsolete SLNI3TL scheme ========================================
          &,PUZ9,PVZ9,PTZ9,PQZ9 &
          &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
          &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
          &,PLOCEN,PMUCEN &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
! === begin of obsolete SLNI3TL scheme ========================================
          &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
          &,PCOSCO,PSINCO,PSINLA,PCOPHI &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW,PVDERW,PHVW &
          &,KVSEPC,KVSEPL &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PDP9,PU9,PV9,PT9,PQ9 &
          &,PO39,PL9,PI9,PA9,PSV9,PC9,PSVD9,PSPD9,PY9 &
          &,PVCRSSA9 &
          &,PZUZ9,PZVZ9 &
! === begin of obsolete SLNI3TL scheme ========================================
          &,PZTZ9,PZQZ9 &
          &,PZO3Z9,PZLZ9,PZIZ9,PZAZ9,PZSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
          &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
          &,CDLOCK)


#ifdef DOC
!**** *LAINOR - semi-LAgrangian scheme:(Interpolation)
!               INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINOR(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          LDFULLIMP   - predictor/corrector activated
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field for semi-lag variables.
!          KFLDX       - number of the last field for semi-lag variables.
!          KHVI        - 1/0: Cubic Hermite vert. interp. are needed/not needed.
!          LDHVSV      - T/F: Hermite/4 points cubic vertical interpolations
!                        for passive scalars.
!          LDHVO3      - T/F: Hermite/4 points cubic vertical interpolations
!                        for thermodynamical ozone.
!          LDFINDVSEP  - compute KVSEPC, KVSEPL if .TRUE.
!          LDADJO      - T: called from LAPINEAD: only U,V to be interpolated.
!                        F: called from LAPINEB, normal set of interpolations.
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          LDADVFW     - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                        formulation for "- 2 Omega Vec W k" Coriolis term.
!          KFPASS      - number of passive scalars.
!          KBUF        - number of buffers.
!          KVLAG       - switch for discretization of continuity equation.
!          KWLAG       - switch for discretization of momentum equation.
!          KTLAG       - switch for discretization of temperature equation.
!          KSVDLAG     - switch for discretization of "d-hat" equation.
!          KSPDLAG     - switch for discretization of "P-hat" equation.
! === begin of obsolete SLNI3TL scheme ========================================
!          LDVENIN     - .T.: non interpolating vertical scheme.
!                        .F.: interpolating vertical scheme.
! ===  end  of obsolete SLNI3TL scheme ========================================
!          LDPLANE     - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN     - switch: .T./.F.: NH/hydrostatic dynamics.
!          LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDSLPHY     - split physics in semi lagrangian mode.
!          LDADVO3     - Advect thermodynamical ozone.
!          LDADVL      - Advect cloud liquid water.
!          LDADVI      - Advect cloud ice.
!          LDADVA      - Advect cloud fraction.
!          LD2TLFF1    - .T./.F.: Refined treatement of (2*Omega Vec r) at
!                        the origin point when there is t-dt (or t in SL2TL)
!                        physics / Other cases.
!          PURL        - U-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PVRL        - V-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PUL9        - Quantity to interpolate at O in U-wind eqn.
!          PVL9        - Quantity to interpolate at O in V-wind eqn.
!          PUL0        - Second quantity to interpolate at O
!                        (if NWLAG=3) in the U-wind equation.
!          PVL0        - Second quantity to interpolate at O
!                        (if NWLAG=3) in the V-wind equation.
!          PTL9        - Quantity to interpolate at O in temperature eqn.
!          PTL0        - Second quantity to interpolate at O
!                        in the temperature equation (if NTLAG=3).
!          PQL9        - Quantity to interpolate at O in humidity eqn.
!          PO3L9       - Quantity to interpolate at O in "O3"-eqn.
!          PLL9        - Quantity to interpolate at O in "ql"-eqn.
!          PIL9        - Quantity to interpolate at O in "qi"-eqn.
!          PAL9        - Quantity to interpolate at O in "qa"-eqn.
!          PSVL9       - Quantity to interpolate at O in
!                        passive scalars equations.
!          PCL9        - 3D quantity to interpolate at O in continuity eqn.
!          PX          - 2D quantity to interpolate at O in continuity eqn.
!          PSVDL9      - 3D quantity to interpolate at O in "d-hat" equation.
!          PSVDL0      - Second quantity to interpolate at O in "d-hat" eqn.
!                        if NSVDLAG=3.
!          PSPDL9      - 3D quantity to interpolate at O in "P-hat" equation.
!          PSPDL0      - Second quantity to interpolate at O in "P-hat" eqn.
!                        if NSPDLAG=3.
!          PYL9        - 3D quantity to interpolate at O in the Y-term.
!          PVCRSSAL9   - "rs/a" to interpolate at O.
! === begin of obsolete SLNI3TL scheme ========================================
!          PUZ9        - Quantity to interpolate at O in the U-wind eqn,
!                        containing the vertical derivative (SLNI).
!          PVZ9        - Quantity to interpolate at O in the V-wind eqn,
!                        containing the vertical derivative (SLNI).
!          PTZ9        - Quantity to interpolate at O in temperature eqn,
!                        containing the vertical derivative (SLNI).
!          PQZ9        - Quantity to interpolate at O in humidity eqn,
!                        containing the vertical derivative (SLNI).
!          PO3Z9       - Quantity to interpolate at O in "O3" equation,
!                        containing the vertical derivative (SLNI).
!          PLZ9        - Quantity to interpolate at O in "ql" equation,
!                        containing the vertical derivative (SLNI).
!          PIZ9        - Quantity to interpolate at O in "qi" equation,
!                        containing the vertical derivative (SLNI).
!          PAZ9        - Quantity to interpolate at O in "qa" equation,
!                        containing the vertical derivative (SLNI).
!          PSVZ9       - Quantity to interpolate at O in
!                        passive scalars equations,
!                        containing the vertical derivative (SLNI).
! ===  end  of obsolete SLNI3TL scheme ========================================
!          PULP9       - additional quantity in U-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PVLP9       - additional quantity in V-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PTLP9       - additional quantity in T eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PQLP9       - additional quantity in q eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PO3LP9      - additional quantity in ozone eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PLLP9       - additional quantity in ql eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PILP9       - additional quantity in qi eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PALP9       - additional quantity in qa eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          KSTTYP      - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET     - 2*c (where c is the stretching factor).
!          PC2M1       - c*c-1.
!          PC2P1       - c*c+1.
!          PI          - number PI
!          PDEPI       - 2 * PI
!          PLOCEN      - geographical longitude of the stretching pole.
!          PMUCEN      - sine of the geographical lat. of the stretching pole.
!          PCOLON      - cosine of the grid-point longitude on the
!                        computational sphere.
!          PSILON      - sine of the grid-point longitude on the
!                        computational sphere.
!          PGEMU       - sine of the grid-point geographical latitude.
!          PGSQM2      - cosine of the grid-point geographical latitude.
!          PGECLO      - cosine of the grid-point geographical longitude.
!          PGESLO      - sine of the grid-point geographical longitude.
! === begin of obsolete SLNI3TL scheme ========================================
!          KDLX        - for the package of latitudes considered and level JLEV:
!                         KDLX(JLEV)=0: all origin pts O' verify level(O')=JLEV.
!                         KDLX(JLEV)>0: level(O') may be different from JLEV.
! ===  end  of obsolete SLNI3TL scheme ========================================
!          PCOSCO      - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                        of the interpolation point (geographical longitude
!                        and latitude).
!                        ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO      - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                        of the interpolation point (geographical longitude
!                        and latitude).
!                        ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA      - sine of the interpolation point geographical latitude.
!          PCOPHI      - cosine of the geographical angle between the
!                        interpolation point and the grid-point.
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          KLH0        - second value of index of the four western points
!                        of the 16 points interpolation grid if needed.
!          PDLO        - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLAT       - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLA        - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          KLEV        - lower level of the vertical interpolation
!                        grid needed for vertical interpolations.
!          PDVER       - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTW      - Vertical cubic interpolation weights.
!          PVDERW      - weights to compute vertical derivatives necessary for
!                        Hermite cubic vertical interpolation.
!          PHVW        - Hermite vertical cubic interpolation weights.

!        INPUT/OUTPUT:
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp.)
!          KVSEPL      - vertical separation (used in SL adjoint, linear interp)

!        OUTPUT:
!          PLON        - computational sphere longitude of interpolation point.
!          PLAT        - computational sphere latitude of interpolation point.
!          PO          - first element of the wind displacement matrix.
!          PQ          - second element of the wind displacement matrix.
!          PDP9        - Interpolated 2D term at O for continuity equation.
!          PU9         - Interpolated quantity at O in the U-wind eqn.
!          PV9         - Interpolated quantity at O in the V-wind eqn.
!          PT9         - Interpolated quantity at O in the temperature eqn.
!          PQ9         - Interpolated quantity at O in the humidity eqn.
!          PO39        - Interpolated quantity at O in the "O3" eqn.
!          PL9         - Interpolated quantity at O in the "ql" eqn.
!          PI9         - Interpolated quantity at O in the "qi" eqn.
!          PA9         - Interpolated quantity at O in the "qa" eqn.
!          PSV9        - Interpolated quantity at O in the
!                        passive scalars equations.
!          PC9         - Interpolated 3D quantity at O in the cont. eqn.
!          PSVD9       - Interpolated 3D quantity at O in the "d-hat" eqn.
!          PSPD9       - Interpolated 3D quantity at O in the "P-hat" eqn.
!          PY9         - Interpolated 3D quantity at O in the Y-term.
!          PVCRSSA9    - Interpolated "rs/a" at O.
!          PZUZ9 and PZVZ9 for SL2TL scheme:
!          PZUZ9       - Interpolated U-wind at O for L2TLFF=.T. option.
!          PZVZ9       - Interpolated V-wind at O for L2TLFF=.T. option.
! === begin of obsolete SLNI3TL scheme ========================================
!          PZUZ9       - Interpolated quantity at O in the U-wind equation,
!                        containing the vertical derivative (SLNI).
!          PZVZ9       - Interpolated quantity at O in the V-wind equation,
!                        containing the vertical derivative (SLNI).
!          PZTZ9       - Interpolated quantity at O in the temperature eqn,
!                        containing the vertical derivative (SLNI).
!          PZQZ9       - Interpolated quantity at O in the humidity eqn,
!                        containing the vertical derivative (SLNI).
!          PZO3Z9      - Interpolated quantity at O in the "O3" eqn,
!                        containing the vertical derivative (SLNI).
!          PZLZ9       - Interpolated quantity at O in the "ql" eqn,
!                        containing the vertical derivative (SLNI).
!          PZIZ9       - Interpolated quantity at O in the "qi" eqn,
!                        containing the vertical derivative (SLNI).
!          PZAZ9       - Interpolated quantity at O in the "qa" eqn,
!                        containing the vertical derivative (SLNI).
!          PZSVZ9      - Interpolated quantity at O in the
!                        passive scalars equations,
!                        containing the vertical derivative (SLNI).
! ===  end  of obsolete SLNI3TL scheme ========================================
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PQP9        - Interpolated quantity at O in q eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PO3P9       - Interpolated quantity at O in ozone eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PLP9        - Interpolated quantity at O in ql eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PIP9        - Interpolated quantity at O in qi eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PAP9        - Interpolated quantity at O in qa eqn
!                        for split physics (if LDSLPHY=.T. only).

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINB.
!        Is called by LAPINEB (3D model) 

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
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - Relaxation of thin layer hypothesis.
!         - Restore options using Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


! * INPUT:
LOGICAL,INTENT(IN)        :: LDFULLIMP
INTEGER_M,INTENT(IN)      :: KASLB1
INTEGER_M,INTENT(IN)      :: KPROMA
INTEGER_M,INTENT(IN)      :: KPROMVC
INTEGER_M,INTENT(IN)      :: KSTART
INTEGER_M,INTENT(IN)      :: KPROF
INTEGER_M,INTENT(IN)      :: KFLEV
INTEGER_M,INTENT(IN)      :: KFLDN
INTEGER_M,INTENT(IN)      :: KFLDX
INTEGER_M,INTENT(IN)      :: KHVI
LOGICAL,INTENT(IN)        :: LDHVSV
LOGICAL,INTENT(IN)        :: LDHVO3
LOGICAL,INTENT(IN)        :: LDFINDVSEP
LOGICAL,INTENT(IN)        :: LDADJO
LOGICAL,INTENT(IN)        :: LDVERCOR
LOGICAL,INTENT(IN)        :: LDADVFW
INTEGER_M,INTENT(IN)      :: KFPASS
INTEGER_M,INTENT(IN)      :: KBUF
INTEGER_M,INTENT(IN)      :: KVLAG
INTEGER_M,INTENT(IN)      :: KWLAG
INTEGER_M,INTENT(IN)      :: KTLAG
INTEGER_M,INTENT(IN)      :: KSVDLAG
INTEGER_M,INTENT(IN)      :: KSPDLAG
! === begin of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN)        :: LDVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
LOGICAL,INTENT(IN)        :: LDPLANE
LOGICAL,INTENT(IN)        :: LDNHDYN
LOGICAL,INTENT(IN)        :: LDQMW
LOGICAL,INTENT(IN)        :: LDQMHW
LOGICAL,INTENT(IN)        :: LDQMT
LOGICAL,INTENT(IN)        :: LDQMHT
LOGICAL,INTENT(IN)        :: LDQMP
LOGICAL,INTENT(IN)        :: LDQMHP
LOGICAL,INTENT(IN)        :: LDQMQ
LOGICAL,INTENT(IN)        :: LDQMHQ
LOGICAL,INTENT(IN)        :: LDQMV
LOGICAL,INTENT(IN)        :: LDQMHV
LOGICAL,INTENT(IN)        :: LDQMVD
LOGICAL,INTENT(IN)        :: LDQMHVD
LOGICAL,INTENT(IN)        :: LDQMPD
LOGICAL,INTENT(IN)        :: LDQMHPD
LOGICAL,INTENT(IN)        :: LDSLPHY
LOGICAL,INTENT(IN)        :: LDADVO3
LOGICAL,INTENT(IN)        :: LDADVL
LOGICAL,INTENT(IN)        :: LDADVI
LOGICAL,INTENT(IN)        :: LDADVA
LOGICAL,INTENT(IN)        :: LD2TLFF1
REAL_B,INTENT(IN)         :: PURL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVRL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PIL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PAL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PX(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PYL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVCRSSAL9(KASLB1,KFLDN:KFLDX,KBUF)
! === begin of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(IN)         :: PUZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3Z9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PIZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PAZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVZ9(KASLB1,KFLDN:KFLDX,KBUF)
! ===  end  of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(IN)         :: PULP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PILP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PALP9(KASLB1,KFLDN:KFLDX,KBUF)
INTEGER_M,INTENT(IN)      :: KSTTYP
REAL_B,INTENT(IN)         :: PDSTRET
REAL_B,INTENT(IN)         :: PC2M1
REAL_B,INTENT(IN)         :: PC2P1
REAL_B,INTENT(IN)         :: PI
REAL_B,INTENT(IN)         :: PDEPI
REAL_B,INTENT(IN)         :: PLOCEN
REAL_B,INTENT(IN)         :: PMUCEN
REAL_B,INTENT(IN)         :: PCOLON(KPROMA)
REAL_B,INTENT(IN)         :: PSILON(KPROMA)
REAL_B,INTENT(IN)         :: PGEMU(KPROMA)
REAL_B,INTENT(IN)         :: PGSQM2(KPROMA)
REAL_B,INTENT(IN)         :: PGECLO(KPROMA)
REAL_B,INTENT(IN)         :: PGESLO(KPROMA)
! === begin of obsolete SLNI3TL scheme ========================================
INTEGER_M,INTENT(IN)      :: KDLX(KFLEV)
! ===  end  of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(IN)         :: PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN)         :: PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN)         :: PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(IN)         :: PCOPHI(KPROMA,KFLEV)
INTEGER_M,INTENT(IN)      :: KL0(KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(IN)      :: KLH0(KPROMA,KFLEV,0:3)
REAL_B,INTENT(IN)         :: PDLO(KPROMA,KFLEV,0:3)
REAL_B,INTENT(IN)         :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(IN)         :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(IN)      :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(IN)         :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(IN)         :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(IN)         :: PVDERW(KPROMA,KFLEV,2*KHVI,2*KHVI)
REAL_B,INTENT(IN)         :: PHVW(KPROMA,KFLEV,4*KHVI)

! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT)   :: KVSEPC
INTEGER_M,INTENT(INOUT)   :: KVSEPL

! * OUTPUT:
REAL_B,INTENT(OUT)        :: PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PQ(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PDP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PU9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PV9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PT9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PQ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PO39(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PL9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PI9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PA9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PSV9(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(OUT)        :: PC9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PSVD9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PSPD9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PY9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PVCRSSA9(KPROMVC,KFLEV)
REAL_B,INTENT(OUT)        :: PZUZ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZVZ9(KPROMA,KFLEV)
! === begin of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(OUT)        :: PZTZ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZQZ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZO3Z9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZLZ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZIZ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZAZ9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PZSVZ9(KPROMA,KFLEV,KFPASS)
! ===  end  of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(OUT)        :: PUP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PVP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PTP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PQP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PO3P9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PLP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PIP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT)        :: PAP9(KPROMA,KFLEV)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IWISA(3)
INTEGER_M :: IXLAG(6)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IROT

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAINOR') CALL ABOR1('LAINOR: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (LDADJO) THEN
  IWISA(1)=4
ELSE
  IWISA(1)=3
ENDIF

! === begin of obsolete SLNI3TL scheme ========================================
IF (LDVENIN) THEN
  IWISA(3)=1
ELSE
  IWISA(3)=0
ENDIF
! ===  end  of obsolete SLNI3TL scheme ========================================

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG
IXLAG(5)=KSVDLAG
IXLAG(6)=KSPDLAG

IWISA(2)=3

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

CALL LARCINB(LDFULLIMP &
           &,KASLB1,KPROMA,KPROMVC,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
           &,KHVI,LDHVSV,LDHVO3,KFPASS,KBUF &
           &,LDFINDVSEP &
           &,LDVERCOR,LDADVFW &
           &,IWISA,IXLAG,IROT,LDPLANE,LDNHDYN &
           &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
           &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD &
           &,LDSLPHY,LDADVO3,LDADVL,LDADVI,LDADVA,LD2TLFF1 &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
           &,PLOCEN,PMUCEN &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI &
! === begin of obsolete SLNI3TL scheme ========================================
           &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
           &,PVDERW,PHVW &
           &,PURL,PVRL,PX &
           &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
           &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9 &
           &,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9 &
           &,PVCRSSAL9 &
! === begin of obsolete SLNI3TL scheme ========================================
           &,PUZ9,PVZ9,PTZ9,PQZ9 &
           &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
           &,KVSEPC,KVSEPL &
           &,PLON,PLAT &
           &,PO,PQ &
           &,PDP9 &
           &,PU9,PV9,PT9,PQ9 &
           &,PO39,PL9,PI9,PA9,PSV9,PC9,PSVD9,PSPD9,PY9 &
           &,PVCRSSA9 &
           &,PZUZ9,PZVZ9 &
! === begin of obsolete SLNI3TL scheme ========================================
           &,PZTZ9,PZQZ9 &
           &,PZO3Z9,PZLZ9,PZIZ9,PZAZ9,PZSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
           &,'LARCINB')


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINOR
