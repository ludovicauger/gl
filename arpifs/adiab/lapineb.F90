SUBROUTINE LAPINEB(LDFULLIMP &
 &,KSTART,KPROF,KASLB1,KPROMA,KPROMVC,KFLDN,KFLDX &
 &,KBUF,LDSLPHY &
 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PGNORDL,PGNORDM,POMVRL,POMVRM,PINDX,PINDY &
! === begin of obsolete SLNI3TL scheme ========================================
 &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW,PLEV &
 &,PVDERW,PHVW &
 &,PB2VCVWEI &
 &,PURL9,PVRL9 &
 &,PX9 &
 &,PUL9,PVL9,PTL9,PQL9 &
 &,PO3L9,PLL9,PIL9,PAL9 &
 &,PSVL9,PCL9,PSVDL9,PSPDL9,PYL9 &
 &,PVCRSSAL9 &
! === begin of obsolete SLNI3TL scheme ========================================
 &,PUZ9,PVZ9,PTZ9,PQZ9 &
 &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,PUL0,PVL0,PTL0,PSVDL0,PSPDL0 &
! === begin of obsolete SLNI3TL scheme ========================================
 &,PUZ0,PVZ0,PTZ0,PQZ0 &
 &,PO3Z0,PLZ0,PIZ0,PAZ0,PSVZ0 &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
 &,PUF,PVF &
 &,KVSEPC,KVSEPL &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI &
 &,PUT1,PVT1,PTT1,PQT1 &
 &,PO3T1,PLT1,PIT1,PAT1,PSVT1 &
 &,PSVDT1,PSPDT1,PYT1,PSPT1 &
 &,PQX,PQY &
 &,PDP9,PU9,PV9,PT9,PQ9 &
 &,PO39,PL9,PI9,PA9,PC9 &
 &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
 &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,&
            &NFLEVG   ,NFPASS   ,&
            &LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE  ,LVERCOR  ,&
! === begin of obsolete SLNI3TL scheme ========================================
            &LVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NVLAG    ,NWLAG     ,NTLAG    ,NSPDLAG  ,NSVDLAG  ,&
            &LADVFW   ,VESL     ,LADVAMV  ,LADVF    ,&
            &LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
            &LQMHP    ,LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,&
            &LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
            &L2TLFF   ,LHVSV    ,LHVO3    ,RW2TLFF
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,VETAF    ,&
            &NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,&
            &RC2P1    ,RC2M1    ,VBH      ,VAH      ,VC
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RTDT
USE YOMCVER  , ONLY : LVERTFE
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : LFINDVSEP

#ifdef DOC
!**** *LAPINEB* - semi-LAgrangian scheme(Interpolation):
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!       Grid point calculations in dynamics.

!       Does the interpolations at the origin point O of the SL-trajectory.
!       Then adds the interpolated quantities of the RHS of equations to
!       yield a provisional value for X(t+dt) for each prognostic variable X.

!**   Interface.
!     ----------
!        *CALL* *LAPINEB(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          LDFULLIMP   - predictor/corrector activated
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KASLB1      - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KFLDN       - number of the first field for semi-lag variables.
!          KFLDX       - number of the last field for semi-lag variables.
!          KBUF        - number of buffers.
!          LDSLPHY     - split physics in semi lagrangian mode.
!          PCOLON      - cos(computational sphere longitude).
!          PSILON      - sin(computational sphere longitude).
!          PGM         - mapping factor.
!          PGEMU       - sin(geographical latitude).
!          PGSQM2      - cos(geographical latitude).
!          PGECLO      - cos(geographical longitude).
!          PGESLO      - sin(geographical longitude).
!          PGNORDL     - zonal component of the vector directed towards the
!                        true North pole.
!          PGNORDM     - meridian component of the vector directed towards the
!                        true North pole.
!          POMVRL      - zonal component of "2 Omega vec a k".
!          POMVRM      - meridian component of "2 Omega vec a k".
!          PINDX       - x coordinate on the plane.
!          PINDY       - y coordinate on the plane.
! === begin of obsolete SLNI3TL scheme ========================================
!          KDLX        - for the package of latitudes considered and level JLEV:
!                         KDLX(JLEV)=0: all origin pts O' verify level(O')=JLEV.
!                         KDLX(JLEV)>0: level(O') may be different from JLEV.
! ===  end  of obsolete SLNI3TL scheme ========================================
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
!          PLEV        - vertical coordinate of the interpolation point.
!          PVDERW      - weights to compute vertical derivatives necessary for
!                        Hermite cubic vertical interpolation.
!          PHVW        - Hermite vertical cubic interpolation weights.
!          PB2VCVWEI   - weight for vertical integrals, at "t", on layers.
!          PURL9       - U-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PVRL9       - V-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PX9         - 2D quantity to interpolate at O in continuity eqn.
!          PUL9        - Quantity to interpolate at O in U-wind eqn.
!          PVL9        - Quantity to interpolate at O in V-wind eqn.
!          PTL9        - Quantity to interpolate at O in temperature eqn.
!          PQL9        - Quantity to interpolate at O in humidity eqn.
!          PO3L9       - Quantity to interpolate at O in "O3"-eqn.
!          PLL9        - Quantity to interpolate at O in "ql"-eqn.
!          PIL9        - Quantity to interpolate at O in "qi"-eqn.
!          PAL9        - Quantity to interpolate at O in "qa"-eqn.
!          PSVL9       - Quantity to interpolate at O in
!                        passive scalars equations.
!          PCL9        - 3D quantity to interpolate at O in continuity eqn.
!          PSVDL9      - 3D quantity to interpolate at O in "d-hat" equation.
!          PSPDL9      - 3D quantity to interpolate at O in "P-hat" equation.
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
!          PUL0        - Second quantity to interpolate at O
!                        (if NWLAG=3) in the U-wind equation.
!          PVL0        - Second quantity to interpolate at O
!                        (if NWLAG=3) in the V-wind equation.
!          PTL0        - Second quantity to interpolate at O
!                        in the temperature equation (if NTLAG=3).
!          PSVDL0      - Second quantity to interpolate at O in "d-hat" eqn.
!                        if NSVDLAG=3.
!          PSPDL0      - Second quantity to interpolate at O in "P-hat" eqn.
!                        if NSPDLAG=3.
! === begin of obsolete SLNI3TL scheme ========================================
!          PUZ0        - Part of the t term evaluated at F in U-wind eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PVZ0        - Part of the t term evaluated at F in V-wind eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PTZ0        - Part of the t term evaluated at F in temperature eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PQZ0        - Part of the t term evaluated at F in humidity eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PO3Z0       - Part of the t term evaluated at F in "O3" eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PLZ0        - Part of the t term evaluated at F in "ql" eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PIZ0        - Part of the t term evaluated at F in "qi" eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PAZ0        - Part of the t term evaluated at F in "qa" eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
!          PSVZ0       - Part of the t term evaluated at F in passive scal. eqn,
!                        containing the SL vertical advection in the case of
!                        non interpolating vertical scheme.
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
!          PUF         - U-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.
!          PVF         - V-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.

!        INPUT/OUTPUT:
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp.)
!          KVSEPL      - vertical separation (used in SL adjoint, linear interp)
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
!          PUT1        - t+dt U-wind.
!          PVT1        - t+dt V-wind.
!          PTT1        - t+dt temperature.
!          PQT1        - t+dt humidity.
!          PO3T1       - t+dt ozone mixing ratio "O3".
!          PLT1        - t+dt cloud liquid water "ql".
!          PIT1        - t+dt cloud ice "qi".
!          PAT1        - t+dt cloudiness "qa".
!          PSVT1       - t+dt passive scalars.
!          PSVDT1      - t+dt "d-hat".
!          PSPDT1      - t+dt "P-hat".
!          PYT1        - t+dt Y-term for the s.-i. n.-h. iterations.
!          PSPT1       - t+dt ground pressure term prehyds or ln(prehyds).

!        OUTPUT:
!          PQX         - first element of the wind displacement matrix (pt O).
!          PQY         - second element of the wind displacement matrix (pt O).
!          PDP9        - Interpolated 2D term at O for continuity equation.
!          PU9         - Interpolated quantity at O in the U-wind eqn.
!          PV9         - Interpolated quantity at O in the V-wind eqn.
!          PT9         - Interpolated quantity at O in the temperature eqn.
!          PQ9         - Interpolated quantity at O in the humidity eqn.
!          PO39        - Interpolated quantity at O in the "O3" eqn.
!          PL9         - Interpolated quantity at O in the "ql" eqn.
!          PI9         - Interpolated quantity at O in the "qi" eqn.
!          PA9         - Interpolated quantity at O in the "qa" eqn.
!          PC9         - Interpolated 3D quantity at O in the cont. eqn.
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

!     Externals.    LAINOR  - Computes the origin point coordinates then
!     ----------              interpolations at this point.
!                   LACONE  - Analytical computation of 2*Omega*Vec*r if
!                             LADVF=.T.
!                   LARCHE
!                   Some GP.. routines to compute "rs/a"(t+dt).
!                   Called by CALL_SL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine CPLGDY2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP).  22/11/1991.
!        K. YESSAD: FEBRUARY 1992.
!        K. YESSAD: MAY 1992.
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        M.HAMRUD: 94-01-31 Memory savings (use of "work-space")
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 94-10-17 M. Tolstykh: CUD interpolation, variable decentering
!        K. YESSAD (JAN 1995):
!             - Introduction of array RCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Constant part of decentering factor becomes VESLA for
!               explicit terms and vertical residual advections.
!        R. BUBNOVA (22 JAN 1995):
!             - Plane geometry, after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!             - Second-order decentering in two-time level SL scheme.
!             - DO loops updated according to F90 norms.
!        K. YESSAD (MARCH 1996):
!             - New option LCORAN=.T. (analytical computation of 2*Omega*Vec*r).
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified 96-04-17 by C. Temperton:
!             - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Removal of variable uncentering.
!        Modified 96-10-23 by C. Temperton / M. Hortal:
!             - Analytic treatment of Coriolis term in 2TL scheme for
!               option L2TLFF=T.
!        Modified 97-05-19 by C. Temperton: LCUTRA option added      
!               (only used for 2D model)
!        Modified by K. YESSAD (MAY 1998): adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - VESLA is replaced by VESL.
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!             - replace NDGSA,NDGEN by NDGSAG,NDGENG
!             - adaptation of L2TLFF to NSTTYP=2 (correction of residual bugs).
!             - LRPLANE version of L2TLFF.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call
!               and in calls to LARMES and LAINOR.
!        Modified 98-09-01 by N. Wedi, added parameters for SL-physics
!        Modified 98-12-02 by K. YESSAD: new option LRADVTORO.
!        Modified 98-12-18 by K. YESSAD and I. GOSPODINOV: option LELTRA.
!        Modified 99-11-16 by C. Temperton: added LLADJO in call to LAINOR;
!                                           allowed LSLAG+LSPO3.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-11 by C. Temperton: added KVSEP, LFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'nrlatx', 'nindlat' and 'rdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!           Remark: (PX0,PDP0) is now useless but has to be kept to make
!           easier a test of a pure 2D formulation of continuity equation.
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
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


IMPLICIT NONE


! * INPUT:
LOGICAL,INTENT(IN)        :: LDFULLIMP
INTEGER_M,INTENT(IN)      :: KSTART
INTEGER_M,INTENT(IN)      :: KPROF
INTEGER_M,INTENT(IN)      :: KASLB1
INTEGER_M,INTENT(IN)      :: KPROMA
INTEGER_M,INTENT(IN)      :: KPROMVC
INTEGER_M,INTENT(IN)      :: KFLDN
INTEGER_M,INTENT(IN)      :: KFLDX
INTEGER_M,INTENT(IN)      :: KBUF
LOGICAL,INTENT(IN)        :: LDSLPHY
REAL_B,INTENT(IN)         :: PCOLON(KPROMA)
REAL_B,INTENT(IN)         :: PSILON(KPROMA)
REAL_B,INTENT(IN)         :: PGM(KPROMA)
REAL_B,INTENT(IN)         :: PGEMU(KPROMA)
REAL_B,INTENT(IN)         :: PGSQM2(KPROMA)
REAL_B,INTENT(IN)         :: PGECLO(KPROMA)
REAL_B,INTENT(IN)         :: PGESLO(KPROMA)
REAL_B,INTENT(IN)         :: PGNORDL(KPROMA)
REAL_B,INTENT(IN)         :: PGNORDM(KPROMA)
REAL_B,INTENT(IN)         :: POMVRL(KPROMA)
REAL_B,INTENT(IN)         :: POMVRM(KPROMA)
REAL_B,INTENT(IN)         :: PINDX(KPROMA)
REAL_B,INTENT(IN)         :: PINDY(KPROMA)
! === begin of obsolete SLNI3TL scheme ========================================
INTEGER_M,INTENT(IN)      :: KDLX(NFLEVG)
! ===  end  of obsolete SLNI3TL scheme ========================================
INTEGER_M,INTENT(IN)      :: KL0(KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(IN)      :: KLH0(KPROMA,NFLEVG,0:3)
REAL_B,INTENT(IN)         :: PDLO(KPROMA,NFLEVG,0:3)
REAL_B,INTENT(IN)         :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(IN)      :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PVINTW(KPROMA,NFLEVG,2:4)
REAL_B,INTENT(IN)         :: PLEV(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PVDERW(KPROMA,NFLEVG,2,2)
REAL_B,INTENT(IN)         :: PHVW(KPROMA,NFLEVG,4)
REAL_B,INTENT(IN)         :: PB2VCVWEI(KPROMVC,NFLEVG)
REAL_B,INTENT(IN)         :: PURL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVRL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PX9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PIL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PAL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PCL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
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
REAL_B,INTENT(IN)         :: PUL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
! === begin of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(IN)         :: PUZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PVZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PTZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PQZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PO3Z0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PLZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PIZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PAZ0(KASLB1,NFLEVG)
REAL_B,INTENT(IN)         :: PSVZ0(KASLB1,NFLEVG+2,NFPASS)
! ===  end  of obsolete SLNI3TL scheme ========================================
REAL_B,INTENT(IN)         :: PULP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PTLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PQLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PLLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PILP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PALP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PUF(KPROMA,NFLEVG)
REAL_B,INTENT(IN)         :: PVF(KPROMA,NFLEVG)

! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT)   :: KVSEPC
INTEGER_M,INTENT(INOUT)   :: KVSEPL
REAL_B,INTENT(INOUT)      :: PCOSCO(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSINCO(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSINLA(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PCOPHI(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PLT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PIT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PAT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSVT1(KPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)      :: PSVDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSPDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PYT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)      :: PSPT1(KPROMA)

! * OUTPUT:
REAL_B,INTENT(OUT)        :: PQX(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PQY(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PDP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PU9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PV9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PT9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PQ9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PO39(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PL9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PI9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PA9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PC9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PUP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PVP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PTP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PQP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PO3P9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PLP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PIP9(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)        :: PAP9(KPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN)    :: CDLOCK

! * LOCAL INTEGER:
INTEGER_M :: IHVIO
INTEGER_M :: JLEV
INTEGER_M :: JROF
INTEGER_M :: JVAR

! * LOCAL LOGICAL:
LOGICAL :: LL2TLFFO
LOGICAL :: LLADJO
LOGICAL :: LLADVO3
LOGICAL :: LLADVA
LOGICAL :: LLADVI
LOGICAL :: LLADVL
LOGICAL :: LLCOMPUTE_OMVAK_O
LOGICAL :: LLHVSV
LOGICAL :: LLHVO3

! * LOCAL REAL ARRAYS:
! * interpolated quantities arrays.
REAL_B :: ZUT1(KPROMA,NFLEVG)
REAL_B :: ZVT1(KPROMA,NFLEVG)
REAL_B :: ZSV9(KPROMA,NFLEVG,NFPASS)
REAL_B :: ZUZ9(KPROMA,NFLEVG)
REAL_B :: ZVZ9(KPROMA,NFLEVG)
! === begin of obsolete SLNI3TL scheme ========================================
REAL_B :: ZTZ9(KPROMA,NFLEVG)
REAL_B :: ZQZ9(KPROMA,NFLEVG)
REAL_B :: ZO3Z9(KPROMA,NFLEVG)
REAL_B :: ZLZ9(KPROMA,NFLEVG)
REAL_B :: ZIZ9(KPROMA,NFLEVG)
REAL_B :: ZAZ9(KPROMA,NFLEVG)
REAL_B :: ZSVZ9(KPROMA,NFLEVG,NFPASS)
! ===  end  of obsolete SLNI3TL scheme ========================================
REAL_B :: ZSPT1(KPROMA,NFLEVG), ZSPTO(KPROMA,NFLEVG+1)
REAL_B :: ZVCRSSA9(KPROMVC,NFLEVG)
! * interpolated quantities arrays for NH:
REAL_B,ALLOCATABLE :: ZSVD0(:,:), ZSPD0(:,:)
REAL_B,ALLOCATABLE :: ZSVD9(:,:), ZSPD9(:,:), ZY9(:,:)
! * interpolated quantities for physics tendencies:
REAL_B ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)
! * t+dt quantities used only if lvercor=.true.:
REAL_B,ALLOCATABLE :: ZPREHYD1H(:,:)    ! "prehyd" on interlayers.
REAL_B,ALLOCATABLE :: ZPREHYD1F(:,:)    ! "prehyd" on layers.
REAL_B,ALLOCATABLE :: ZDELP1(:,:)       ! "delta prehyd" on layers.
REAL_B,ALLOCATABLE :: ZRDELP1(:,:)      ! "1/(delta prehyd)" on layers.
REAL_B,ALLOCATABLE :: ZLNPR1(:,:)       ! "delta" on layers.
REAL_B,ALLOCATABLE :: ZALPH1(:,:)       ! "alpha" on layers.
REAL_B,ALLOCATABLE :: ZRTGR1(:,:)       ! pressure gradient term on layers.
REAL_B,ALLOCATABLE :: ZRPRE1(:,:)       ! "1/prehyd" on layers.
REAL_B,ALLOCATABLE :: ZRPP1(:,:)        ! "1/(prehyd[lbar]*prehyd[lbar-1])".
REAL_B,ALLOCATABLE :: ZVCRSSA1F(:,:)    ! "rs/a" on layers.
REAL_B,ALLOCATABLE :: ZVCRSSA1H(:,:)    ! "rs/a" on interlayers.
REAL_B,ALLOCATABLE :: ZVCASRS1F(:,:)    ! "a/rs" on layers.
REAL_B,ALLOCATABLE :: ZVCASRS1H(:,:)    ! "a/rs" on interlayers.
! * other quantities (declared in alphabetical order).
REAL_B :: ZGMDTX(KPROMA)
REAL_B :: ZGMDTY(KPROMA)
REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZVWEI(KPROMA,NFLEVG)          ! weight for vertical integrations.

! * LOCAL REAL SCALARS:
REAL_B :: ZCOPHI
REAL_B :: ZDEPI
REAL_B :: ZDGUN
REAL_B :: ZDGUX
REAL_B :: ZDLUN
REAL_B :: ZDLUX
REAL_B :: ZDSTRET
REAL_B :: ZDV
REAL_B :: ZESGM
REAL_B :: ZESGP
REAL_B :: ZPHI
REAL_B :: ZPP
REAL_B :: ZPP1
REAL_B :: ZPP9
REAL_B :: ZQQ
REAL_B :: ZQQ1
REAL_B :: ZQQ9
REAL_B :: ZSINX
REAL_B :: ZTXO
REAL_B :: ZTYO

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEB') CALL ABOR1('LAPINEB: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR ALLOCATIONS AND INITIALISATIONS:
!              -------------------------------------------

ZDEPI=_TWO_*RPI

ZDSTRET=_TWO_*RSTRET

IF(LNHDYN) THEN
  ALLOCATE (ZSVD0(KPROMA,NFLEVG),ZSPD0(KPROMA,NFLEVG))
  ALLOCATE (ZSVD9(KPROMA,NFLEVG),ZSPD9(KPROMA,NFLEVG))
  ALLOCATE (ZY9(KPROMA,NFLEVG))
ENDIF

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=_ZERO_
  ZVP9(:,:)=_ZERO_
ENDIF

IF (LVERCOR.AND.LADVFW) THEN
  ALLOCATE (ZPREHYD1H(KPROMVC,0:NFLEVG))
  ALLOCATE (ZPREHYD1F(KPROMVC,NFLEVG))
  ALLOCATE (ZDELP1(KPROMVC,NFLEVG))
  ALLOCATE (ZRDELP1(KPROMVC,NFLEVG))
  ALLOCATE (ZLNPR1(KPROMVC,NFLEVG))
  ALLOCATE (ZALPH1(KPROMVC,NFLEVG))
  ALLOCATE (ZRTGR1(KPROMVC,NFLEVG))
  ALLOCATE (ZRPRE1(KPROMVC,NFLEVG))
  ALLOCATE (ZRPP1(KPROMVC,NFLEVG))
  ALLOCATE (ZVCRSSA1F(KPROMVC,NFLEVG))
  ALLOCATE (ZVCRSSA1H(KPROMVC,0:NFLEVG))
  ALLOCATE (ZVCASRS1F(KPROMVC,NFLEVG))
  ALLOCATE (ZVCASRS1H(KPROMVC,0:NFLEVG))
ENDIF

LLADVO3=.FALSE.
IF(LSPO3.OR.LGPO3) LLADVO3=.TRUE.
LLADVL=.FALSE.
LLADVI=.FALSE.
LLADVA=.FALSE.
IF(LADVAMV) THEN
  IF(LSPL.OR.LGPL) LLADVL=.TRUE.
  IF(LSPI.OR.LGPI) LLADVI=.TRUE.
  IF(LSPA.OR.LGPA) LLADVA=.TRUE.
ENDIF

LLHVO3=LLADVO3.AND.LHVO3
LLHVSV=(NFPASS > 0).AND.LHVSV
IF ((LLHVO3.OR.LLHVSV).AND.(.NOT.LVENIN)) THEN
  IHVIO=1
ELSE
  IHVIO=0
ENDIF

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.FALSE.      ! tells LAINOR it's being called from LAPINE 

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUNG,JPRB)
  ZDLUX=REAL(NDLUXG,JPRB)
  ZDGUN=REAL(NDGUNG,JPRB)
  ZDGUX=REAL(NDGUXG,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
     &(ZDLUX-PINDX(JROF))))*&
     &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
  ENDDO
! * Retrieve the origin point coordinates from LAPINEA
!   for "2 Omega vectorial a k" recalculation.
  ZLON(KSTART:KPROF,:)=PSINLA(KSTART:KPROF,:)
  ZLAT(KSTART:KPROF,:)=PCOPHI(KSTART:KPROF,:)
ENDIF

ZESGM=_ONE_-VESL
ZESGP=_ONE_+VESL

IF (LVERCOR) THEN
! * [vertical weight]_l =
!   {[delta B]_l (rs**2/a**2)_l} / {sum_k=1_to_k=L [delta B]_k (rs**2/a**2)_k}
  ZVWEI(KSTART:KPROF,1:NFLEVG)=PB2VCVWEI(KSTART:KPROF,1:NFLEVG)
ELSE
! * [vertical weight]_l = [delta B]_l
  DO JLEV=1,NFLEVG
    ZVWEI(KSTART:KPROF,JLEV)=VDELB(JLEV)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERPOLATIONS AT THE ORIGIN POINT
!              ----------------------------------

CALL LAINOR(LDFULLIMP &
 &,KASLB1,KPROMA,KPROMVC &
 &,KSTART,KPROF,NFLEVG,KFLDN,KFLDX &
 &,IHVIO,LHVSV,LHVO3,LFINDVSEP,LLADJO &
 &,LVERCOR,LADVFW &
 &,NFPASS,KBUF &
 &,NVLAG,NWLAG,NTLAG,NSVDLAG,NSPDLAG &
! === begin of obsolete SLNI3TL scheme ========================================
 &,LVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,LRPLANE,LNHDYN &
 &,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,LQMQ,LQMHQ &
 &,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD &
 &,LDSLPHY,LLADVO3,LLADVL,LLADVI,LLADVA,LL2TLFFO &
 &,PURL9,PVRL9 &
 &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
 &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PX9 &
 &,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9 &
 &,PVCRSSAL9 &
! === begin of obsolete SLNI3TL scheme ========================================
 &,PUZ9,PVZ9,PTZ9,PQZ9 &
 &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
 &,NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI &
 &,RLOCEN,RMUCEN &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
! === begin of obsolete SLNI3TL scheme ========================================
 &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,PCOSCO,PSINCO,PSINLA,PCOPHI &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW,PVDERW,PHVW &
 &,KVSEPC,KVSEPL &
 &,ZLON,ZLAT &
 &,PQX,PQY &
 &,PDP9,PU9,PV9,PT9,PQ9 &
 &,PO39,PL9,PI9,PA9,ZSV9,PC9,ZSVD9,ZSPD9,ZY9 &
 &,ZVCRSSA9 &
 &,ZUZ9,ZVZ9 &
! === begin of obsolete SLNI3TL scheme ========================================
 &,ZTZ9,ZQZ9 &
 &,ZO3Z9,ZLZ9,ZIZ9,ZAZ9,ZSVZ9 &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,ZUP9,ZVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
 &,'LAINOR')

!     ------------------------------------------------------------------

!*       3.    ADD QUANTITIES INTERPOLATED AT THE ORIGIN POINT
!              TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              -----------------------------------------------

!        3.1   ADD INTERPOLATED TERMS.

IF (NVLAG == 2) THEN
  IF(LVERTFE) THEN
    CALL ABOR1(' LVERTFE=.T. NOT COMPATIBLE WITH NVLAG == 2')
  ENDIF

! === begin of obsolete SLNI3TL scheme ========================================
  IF (LVENIN) THEN
    PDP9(KSTART:KPROF,1:NFLEVG)=_ZERO_
  ENDIF
! ===  end  of obsolete SLNI3TL scheme ========================================

  DO JLEV=1,NFLEVG
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
     &+ZVWEI(KSTART:KPROF,JLEV)*(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
  ENDDO

ELSEIF (NVLAG == 3.OR.NVLAG == 4) THEN
  IF(LVERTFE) THEN
!   * valid only for lvercor=.F.!!!
    DO JLEV=1,NFLEVG
      ZSPT1(KSTART:KPROF,JLEV)=VDELB(JLEV)/(VETAH(JLEV)-VETAH(JLEV-1))*&
       &(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
    PSPT1(KSTART:KPROF)=(PSPT1(KSTART:KPROF)+ZSPTO(KSTART:KPROF,NFLEVG+1))/&
      &VDELB(NFLEVG+1)
  ELSE
    DO JLEV=1,NFLEVG
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)*&
       &(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
    ENDDO
  ENDIF
ENDIF

!        3.3   COMPUTE "rs/a" AT t+dt.

IF (LVERCOR.AND.LADVFW) THEN
! * compute "prehyds"(t+dt):
  DO JROF=KSTART,KPROF
    ZPREHYD1H(JROF,NFLEVG)=EXP(PSPT1(JROF))
  ENDDO
! * compute "prehyd"(t+dt) on interlayers:
  CALL GPPREH(KPROMVC,KSTART,KPROF,NFLEVG,VAH,VBH,ZPREHYD1H)
! * compute "prehyd"(t+dt) on layers:
  CALL GPXYB(KPROMVC,KSTART,KPROF,NFLEVG,VDELB,VC &
   & ,ZPREHYD1H,ZDELP1(1,1),ZRDELP1,ZLNPR1,ZALPH1,ZRTGR1,ZRPRE1,ZRPP1)
  CALL GPPREF(KPROMVC,KSTART,KPROF,NFLEVG,VAH,VBH,ZALPH1,ZPREHYD1H,ZPREHYD1F)
! * compute "rs/a"(t+dt) on layers:
!   (actually only 'ZVCRSSA1F' is useful).
  CALL GPVCRS(KPROMVC,KSTART,KPROF,NFLEVG &
   & ,ZPREHYD1F,ZPREHYD1H,ZVCRSSA1F,ZVCRSSA1H,ZVCASRS1F,ZVCASRS1H &
   & ,'GPVCRS')
ENDIF

!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.
!              ----------------------------------------------------

!        4.1   ADD CONTRIBUTIONS COMMON TO SLI AND SLNI SCHEMES.

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
    ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
    IF( LDSLPHY ) THEN
      PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
      PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG) &
 &+PT9(KSTART:KPROF,1:NFLEVG)
PQT1(KSTART:KPROF,1:NFLEVG)=PQT1(KSTART:KPROF,1:NFLEVG) &
 &+PQ9(KSTART:KPROF,1:NFLEVG)
IF(LLADVO3) THEN
  PO3T1(KSTART:KPROF,1:NFLEVG)=PO3T1(KSTART:KPROF,1:NFLEVG) &
   &+PO39(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVL) THEN
  PLT1(KSTART:KPROF,1:NFLEVG)=PLT1(KSTART:KPROF,1:NFLEVG) &
   &+PL9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVI) THEN
  PIT1(KSTART:KPROF,1:NFLEVG)=PIT1(KSTART:KPROF,1:NFLEVG) &
   &+PI9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVA) THEN
  PAT1(KSTART:KPROF,1:NFLEVG)=&
   &PAT1(KSTART:KPROF,1:NFLEVG)+PA9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LNHDYN) THEN
  PSVDT1(KSTART:KPROF,1:NFLEVG)=PSVDT1(KSTART:KPROF,1:NFLEVG) &
   &+ZSVD9(KSTART:KPROF,1:NFLEVG)
  PSPDT1(KSTART:KPROF,1:NFLEVG)=PSPDT1(KSTART:KPROF,1:NFLEVG) &
   &+ZSPD9(KSTART:KPROF,1:NFLEVG)
  PYT1(KSTART:KPROF,1:NFLEVG)=&
   &PYT1(KSTART:KPROF,1:NFLEVG)+ZY9(KSTART:KPROF,1:NFLEVG)
ENDIF
PSVT1(KSTART:KPROF,1:NFLEVG,1:NFPASS)=&
 &PSVT1(KSTART:KPROF,1:NFLEVG,1:NFPASS)+ZSV9(KSTART:KPROF,1:NFLEVG,1:NFPASS)

!        4.2   SPECIAL TREATMENT OF CORIOLIS TERM:

LLCOMPUTE_OMVAK_O= &
 & (((.NOT.LVERCOR).AND.LADVF).OR.(LVERCOR.AND.(LADVF.OR.LADVFW)))

IF (LLCOMPUTE_OMVAK_O) THEN
! * Analytical computation of "2 Omega wedge a k" at "O":
  IF (LRPLANE) THEN
!   * calculation of LACONE done already in ELARCHE -> results are in
!     zlon, zlat tables.
    PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
    PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
  ELSE
    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
     &,ZLON,ZLAT,PU9,PV9)
  ENDIF
ENDIF

IF (LVERCOR.AND.LADVFW) THEN
  IF (LADVF) THEN
!   * Replace "2 Omega wedge a k" by "2 Omega wedge rs k".
    PU9(KSTART:KPROF,1:NFLEVG)= &
     & PU9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
    PV9(KSTART:KPROF,1:NFLEVG)= &
     & PV9(KSTART:KPROF,1:NFLEVG)*ZVCRSSA9(KSTART:KPROF,1:NFLEVG)
  ELSE
!   * Replace "2 Omega wedge a k" by "2 Omega wedge (rs-a) k".
    PU9(KSTART:KPROF,1:NFLEVG)= &
     & PU9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
    PV9(KSTART:KPROF,1:NFLEVG)= &
     & PV9(KSTART:KPROF,1:NFLEVG)*(ZVCRSSA9(KSTART:KPROF,1:NFLEVG)-_ONE_)
  ENDIF
ENDIF

IF (LLCOMPUTE_OMVAK_O) THEN
! * Add the content of "pu9,pv9" to "put1,pvt1":
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!        4.3   ADD CORIOLIS TERM AT "F" WHEN NOT DONE IN ROUTINE "LATTEX"

! * Involves the cases of lvercor=.true. when "rs/a" is needed at t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "rs/a"(t+dt) is not yet available.

IF (LVERCOR.AND.LADVFW) THEN
  IF (LADVF) THEN
!   * Substract "2 Omega wedge rs k" at F and t+dt to (put1,pvt1)
!     to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge rs k)(t+dt):
    DO JLEV=1,NFLEVG
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV) &
       & -POMVRL(KSTART:KPROF)*ZVCRSSA1F(KSTART:KPROF,JLEV)
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV) &
       & -POMVRM(KSTART:KPROF)*ZVCRSSA1F(KSTART:KPROF,JLEV)
    ENDDO
  ELSE
!   * Substract "2 Omega wedge (rs-a) k" at F and t+dt to (put1,pvt1)
!     to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge (rs-a) k)(t+dt):
    DO JLEV=1,NFLEVG
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV) &
       & -POMVRL(KSTART:KPROF)*(ZVCRSSA1F(KSTART:KPROF,JLEV)-_ONE_)
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV) &
       & -POMVRM(KSTART:KPROF)*(ZVCRSSA1F(KSTART:KPROF,JLEV)-_ONE_)
    ENDDO
  ENDIF
ENDIF

!        4.4   SPECIAL TREATMENT OF CORIOLIS TERM:
!              CASE "L2TLFF=T".

! * Refined calculation of the origin point.
!   Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!   Works for the following configurations:
!    - LVERCOR=.F.
!    - 3TL SLI scheme, LADVF=.T. or 2TL SL scheme, LADVF=.T.
!    - NWLAG=3.

IF (L2TLFF) THEN

! * valid only for lvercor=.F.!!!

  IF (LRPLANE) THEN

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
!       * old rotation and vector deplacement:
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
!       * new estimate of trajectory wind:
        ZUT1(JROF,JLEV)=RW2TLFF*_HALF_*(PUT1(JROF,JLEV) + ZUZ9(JROF,JLEV))&
         &+(_ONE_-RW2TLFF)*PUF(JROF,JLEV)
        ZVT1(JROF,JLEV)=RW2TLFF*_HALF_*(PVT1(JROF,JLEV) + ZVZ9(JROF,JLEV))&
         &+(_ONE_-RW2TLFF)*PVF(JROF,JLEV)
!       * subtract old estimate of advected Coriolis term:
        IF (L2TLFF) THEN
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
        ENDIF
!       * compute new origin point:
        ZTXO=PINDX(JROF)-_TWO_*ZUT1(JROF,JLEV)*ZGMDTX(JROF)
        ZTYO=PINDY(JROF)-_TWO_*ZVT1(JROF,JLEV)*ZGMDTY(JROF)
        ZLON(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
        ZLAT(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
        ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        PCOSCO(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
        PSINCO(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term at the new origin point.
    CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG &
     &,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PQX,PQY,ZLON,ZLAT)
    IF (L2TLFF) THEN
      PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
      PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
!     * add new estimate of advected Coriolis term:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ELSE

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        ZPP9=PQX(JROF,JLEV)
        ZQQ9=PQY(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
!       * new estimate of trajectory wind:
        ZUT1(JROF,JLEV)=RW2TLFF*_HALF_*(&
         &ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
         &+ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
         &+(_ONE_-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))
        ZVT1(JROF,JLEV)=RW2TLFF*_HALF_*(&
         &-ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
         &-ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
         &+(_ONE_-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))
!       * subtract old estimate of advected Coriolis term:
        IF (L2TLFF) THEN
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
        ENDIF
!       * compute new origin point:
        ZPHI=_HALF_*RTDT*SQRT(ZUT1(JROF,JLEV)*ZUT1(JROF,JLEV)&
         &+ZVT1(JROF,JLEV)*ZVT1(JROF,JLEV))/RA
        ZCOPHI=_ONE_-_HALF_*ZPHI*ZPHI
        ZSINX=ZCOPHI*RTDT*(_ONE_-ZPHI*ZPHI/6.0_JPRB)/RA
        PSINLA(JROF,JLEV)=PGEMU(JROF)*(_TWO_*ZCOPHI*ZCOPHI-_ONE_)&
         &-ZVT1(JROF,JLEV)*PGSQM2(JROF)*ZSINX
        PCOSCO(JROF,JLEV)=PGSQM2(JROF)*(_TWO_*ZCOPHI*ZCOPHI-_ONE_)&
         &+ZVT1(JROF,JLEV)*PGEMU(JROF)*ZSINX
        PSINCO(JROF,JLEV)=-ZUT1(JROF,JLEV)*ZSINX
        PCOPHI(JROF,JLEV)=_TWO_*ZCOPHI*ZCOPHI-_ONE_
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term at the new origin point.
    CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET &
     &,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,1,ZLON,ZLAT,PQX,PQY)
    IF (L2TLFF) THEN
      CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
       &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
       &,ZLON,ZLAT,PU9,PV9)
!     * add new estimate of advected Coriolis term:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ENDIF

ENDIF

! === begin of obsolete SLNI3TL scheme ========================================

!        4.5   ADD ADDITIONAL CONTRIBUTIONS FOR SLNI SCHEME.

IF (LVENIN) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       &+ZDV*(PUZ0(JROF,JLEV)*ZESGP &
       &+(ZPP*ZUZ9(JROF,JLEV)+ZQQ*ZVZ9(JROF,JLEV))&
       &*ZESGM)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       &+ZDV*(PVZ0(JROF,JLEV)*ZESGP &
       &+(-ZQQ*ZUZ9(JROF,JLEV)+ZPP*ZVZ9(JROF,JLEV))&
       &*ZESGM)
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))
      PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+ZDV*(ZTZ9(JROF,JLEV)&
       &*ZESGM+PTZ0(JROF,JLEV)*ZESGP)
      PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+ZDV*(ZQZ9(JROF,JLEV)&
       &*ZESGM+PQZ0(JROF,JLEV)*ZESGP )
      IF(LLADVO3) THEN
        PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)+ZDV*&
         &(ZO3Z9(JROF,JLEV)*ZESGM+PO3Z0(JROF,JLEV)*ZESGP)
      ENDIF
      IF(LLADVL) THEN
        PLT1(JROF,JLEV)=PLT1(JROF,JLEV)+ZDV*&
         &(ZLZ9(JROF,JLEV)*ZESGM+PLZ0(JROF,JLEV)*ZESGP)
      ENDIF
      IF(LLADVI) THEN
        PIT1(JROF,JLEV)=PIT1(JROF,JLEV)+ZDV*&
         &(ZIZ9(JROF,JLEV)*ZESGM+PIZ0(JROF,JLEV)*ZESGP)
      ENDIF
      IF(LLADVA) THEN
        PAT1(JROF,JLEV)=PAT1(JROF,JLEV)+ZDV*&
         &(ZAZ9(JROF,JLEV)*ZESGM+PAZ0(JROF,JLEV)*ZESGP)
      ENDIF
    ENDDO
  ENDDO

  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))
        PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)&
         &+ZDV*(ZSVZ9(JROF,JLEV,JVAR)*ZESGM &
         &+PSVZ0(JROF,JLEV,JVAR)*ZESGP )
      ENDDO
    ENDDO
  ENDDO

ENDIF

! ===  end  of obsolete SLNI3TL scheme ========================================

!     ------------------------------------------------------------------

!*       5.    DEALLOCATIONS
!              -------------

IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

IF(LNHDYN) THEN
  IF (ALLOCATED (ZSVD0)) DEALLOCATE (ZSVD0)
  IF (ALLOCATED (ZSPD0)) DEALLOCATE (ZSPD0)
  IF (ALLOCATED (ZSVD9)) DEALLOCATE (ZSVD9)
  IF (ALLOCATED (ZSPD9)) DEALLOCATE (ZSPD9)
  IF (ALLOCATED (ZY9)) DEALLOCATE (ZY9)
ENDIF

IF (LVERCOR.AND.LADVFW) THEN
  IF (ALLOCATED (ZPREHYD1H)) DEALLOCATE (ZPREHYD1H)
  IF (ALLOCATED (ZPREHYD1F)) DEALLOCATE (ZPREHYD1F)
  IF (ALLOCATED (ZDELP1))    DEALLOCATE (ZDELP1)
  IF (ALLOCATED (ZRDELP1))   DEALLOCATE (ZRDELP1)
  IF (ALLOCATED (ZLNPR1))    DEALLOCATE (ZLNPR1)
  IF (ALLOCATED (ZALPH1))    DEALLOCATE (ZALPH1)
  IF (ALLOCATED (ZRTGR1))    DEALLOCATE (ZRTGR1)
  IF (ALLOCATED (ZRPRE1))    DEALLOCATE (ZRPRE1)
  IF (ALLOCATED (ZRPP1))     DEALLOCATE (ZRPP1)
  IF (ALLOCATED (ZVCRSSA1F)) DEALLOCATE (ZVCRSSA1F)
  IF (ALLOCATED (ZVCRSSA1H)) DEALLOCATE (ZVCRSSA1H)
  IF (ALLOCATED (ZVCASRS1F)) DEALLOCATE (ZVCASRS1F)
  IF (ALLOCATED (ZVCASRS1H)) DEALLOCATE (ZVCASRS1H)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAPINEB
