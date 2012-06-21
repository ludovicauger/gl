SUBROUTINE LARCINB(CDCONF,&
 & KASLB1,KPROMA,KPROMVC,&
 & KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KHVI,&
 & LDFINDVSEP,&
 & LDVERCOR,LDADVFW,&
 & KWISA,KXLAG,KROT,LDPLANE,LDNHDYN,&
 & LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP,&
 & LDQMVD,LDQMHVD,LDQMPD,LDQMHPD,&
 & LDSLPHY,LD2TLFF1,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,&
 & PVDERW,PHVW,&
 & PURL0,PVRL0,PX,&
 & PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,&
 & PGFLSL,PGFLSPSL,PCSL,&
 & PSVDSL,PSVDSL2,PSVDAUXSL,PSPDSL,PSPDSL2,PYSL,&
 !-------- PC_NOTR arrays (jv 03/2002) --
 & PCUSL  , PCVSL  ,PCTSL,&
 & PCSPDSL, PCSVDSL,PCSPSL,&
 !---------------------------------------
 & PVCRSSASL,&
 & PUSLP,PVSLP,PTSLP,PGFLSLP,&
 & PDBBC,PDPHI,PGWS,&
 & POSC,&
 ! --- INPUT/OUTPUT --------------------------------------------------
 & KVSEPC,KVSEPL,&
 ! --- OUTPUT --------------------------------------------------------
 & PLON,PLAT,PO,PQ,&
 & PDP,&
 & PUF,PVF,PTF,&
 & PGFLF,PCF,PSVDF,PSVDAUXF,PSPDF,PYF,&
 !-------- PC_NOTR arrays (jv 03/2002) --
 & PCUF  , PCVF  ,PCTF,&
 & PCSPDF, PCSVDF,PCSPF,&
 !---------------------------------------
 & PVCRSSAF,&
 & PUFZ,PVFZ,&
 & PUPF,PVPF,PTPF,PGFLPF,&
 & PDBBCF,PDPHIF,PGWSF,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LARCINB    -  semi-LAgrangian scheme:(Interpolation)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINB(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - configuration of work (will be needed for impl. physics)
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field.
!          KFLDX       - number of the last field.
!          KHVI        - 1/0: Cubic Hermite vert. interp. are needed/not needed.
!          LDFINDVSEP  - compute KVSEPC, KVSEPL if .TRUE.
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          LDADVFW     - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                        formulation for "- 2 Omega Vec W k" Coriolis term.
!          KWISA       - switch :
!                        KWISA=3: origin point interp.
!                        KWISA=4: origin point interpolations, U and V only
!                                    (used in adjoint of semi-Lagrangian scheme)
!          KXLAG       - array containing switches concerning discretisations
!                        of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT        - KROT=1: computation of the elements po and pq
!                        of the wind displacement matrix.
!                        KROT=0: no computation.
!          LDPLANE     - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN     - switch: .T./.F.: NH/hydrostatic dynamics.
!          LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDSLPHY     - split physics in semi lagrangian mode.
!          LD2TLFF1    - .T./.F.: Refined treatement of (2*Omega Vec r) at
!                        the origin point when there is t-dt (or t in SL2TL)
!                        physics / Other cases.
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
!          PVINTWS     - Vertical spline interpolation weights.
!          PVDERW      - weights to compute vertical derivatives necessary for
!                        Hermite cubic vertical interpolation.
!          PHVW        - Hermite vertical cubic interpolation weights.
!          PURL0       - U-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PVRL0       - V-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PX          - 2D quantity to interpolate at O in continuity eqn.
!          PUSL        - Quantity to interpolate at O in U-wind eqn.
!          PVSL        - Quantity to interpolate at O in V-wind eqn.
!          PUSL2       - Second quantity to interpolate at O
!                        (if NWLAG=3) in the U-wind equation.
!          PVSL2       - Second quantity to interpolate at O
!                        (if NWLAG=3) in the V-wind equation.
!          PTSL        - Quantity to interpolate at O in temperature eqn.
!          PTSL2       - Second quantity to interpolate at O
!                        (if NTLAG=3) in the temperature equation.
!          PGFLSL      - Quantity to interpolate at O in 
!                         unified_treatment grid-point fields
!          PGFLSPSL    - Spline representation of above.
!          PCSL        - 3D quantity to interpolate at O in continuity eqn.
!          PSVDSL      - 3D quantity to interpolate at O in vert.div. eqn.
!          PSVDSL2     - Second quantity to interpolate at O
!                        (if NSVDLAG=3) in vert.div. equation.
!          PSVDAUXSL   - 3D quantity to interpolate at O in auxiliary
!                        vertical divergence equation (if NVDVAR==4).
!          PSPDSL      - 3D quantity to interpolate at O in pressure dep. eqn.
!          PSPDSL2     - Second quantity to interpolate at O
!                        (if NSPDLAG=3) in pressure dep. equation.
!          PYSL        - 3D quantity to interpolate at O in the Y-term.
!          PC[X]SL     - 3D quantity to interpolate at O in the PC_NOTR scheme
!          PVCRSSASL   - "rs/a" to interpolate at O.
!          PUSLP       - additional quantity in U-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PVSLP       - additional quantity in V-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PTSLP       - additional quantity in T eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PGFLSLP     - additional quantity in unified_treatment g.p. fields
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PDBBC       - (dgw_s/dt)/pressure depth (3D) to interpolate at O.
!          PDPHI       - (p/mRT) (3D) to interpolate at O.
!          PGWS        - 2D quantity (gw_s) to interpolate at O(L).
!          POSC        - kappa function controlling mergence in the SLHD scheme.

!        INPUT/OUTPUT:
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp.)
!          KVSEPL      - vertical separation (used in SL adjoint, linear interp)

!        OUTPUT:
!          PLON        - computational sphere longitude of interpolation point.
!          PLAT        - computational sphere latitude of interpolation point.
!          PO          - first element of the wind displacement matrix.
!          PQ          - second element of the wind displacement matrix.
!          PDP         - Interpolated 2D term at O for continuity equation.
!          PUF         - Interpolated quantity at O in the U-wind eqn.
!          PVF         - Interpolated quantity at O in the V-wind eqn.
!          PTF         - Interpolated quantity at O in the temperature eqn.
!          PGFLF       - Interpolated quantity at O in the 
!                          unified_treatment grid-point fields
!          PCF         - Interpolated 3D quantity at O in the cont. eqn.
!          PSVDF       - Interpolated 3D quantity at O in vert.div. eqn.
!          PSVDAUXF    - Interpolated 3D quantity at O in auxiliary
!                        vertical divergence equation (if NVDVAR=4).
!          PSPDF       - Interpolated 3D quantity at O in pressure dep. eqn.
!          PYF         - Interpolated 3D quantity at O in the Y-term.
!          PC[X]F      - Interpolated 3D quantity at O in PC_NOTR scheme
!          PVCRSSAF    - Interpolated "rs/a" at O.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ        - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ        - Interpolated V-wind at O for L2TLFF=.T. option.
!          PUPF        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVPF        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTPF        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PGFLPF      - Interpolated quantity at O in 
!                        unified_treatment grid-point fields.
!          PDBBCF      - interpolated (dgw_s/dt)/(pressure depth)_L at O.
!          PDPHIF      - interpolated (p/mRT)_L at O.
!          PGWSF       - interpolated (gw_s) at O(L).

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAINOR.
!        Calls LARCHE, LAITRI, LAITQMH, LAITQM, LAITLI,
!              LAIDDI, ELARCHE,
!              LAIHVT, LAIHVTQM, LAIHVTQMH.
!              LAITSLD.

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
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - Relaxation of thin layer hypothesis.
!         - Restore options using Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        D.Salmond (15-10-01) FULLIMP mods
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        Modified 02-09-30 by P. Smolikova : variable d4 in NH
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!        Modified 2003-08-19 by F. Vana: SL difusion.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LPC_OLD, LPC_NOTR
USE YOMDYNA  , ONLY : LGWADV  ,LRDBBC   ,NVDVAR   ,LSLHD
USE YOM_YGFL , ONLY : YGFL    ,YGFLC    ,YQ       ,YO3
USE YOMDYN   , ONLY : NSITER  ,NCURRENT_ITER

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
CHARACTER(LEN=1)                 :: CDCONF ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDFINDVSEP 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
LOGICAL           ,INTENT(IN)    :: LDADVFW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG(6) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDNHDYN 
LOGICAL           ,INTENT(IN)    :: LDQMW 
LOGICAL           ,INTENT(IN)    :: LDQMHW 
LOGICAL           ,INTENT(IN)    :: LDQMT 
LOGICAL           ,INTENT(IN)    :: LDQMHT 
LOGICAL           ,INTENT(IN)    :: LDQMP 
LOGICAL           ,INTENT(IN)    :: LDQMHP 
LOGICAL           ,INTENT(IN)    :: LDQMVD 
LOGICAL           ,INTENT(IN)    :: LDQMHVD 
LOGICAL           ,INTENT(IN)    :: LDQMPD 
LOGICAL           ,INTENT(IN)    :: LDQMHPD 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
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
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWS(KPROMA,KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDERW(KPROMA,KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHVW(KPROMA,KFLEV,4*KHVI) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KASLB1,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSPSL(KASLB1,KFLDN:KFLDX,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PYSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCTSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSPDSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSVDSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSPSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSASL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSLP(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLP(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSLP(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHI(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWS(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POSC(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDAUXF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PYF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSPDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSVDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSAF(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLPF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSF(KPROMA) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISEP (KPROMA)
REAL(KIND=JPRB) :: ZUF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZTF     (KPROMA,KFLEV)
REAL(KIND=JPRB),ALLOCATABLE :: ZSVDF(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPDF(:,:)

INTEGER(KIND=JPIM) :: ISPDLAG, &
 & ISVDLAG, ITLAG, IVLAG, IWLAG, JLEV, &
 & JROF, IMINSEP, IVSEP, JGFL  

LOGICAL :: LLDONE
LOGICAL :: LLSLHD_W                 ! for U and V
LOGICAL :: LLSLHD_T                 ! for T
LOGICAL :: LLSLHD_SPD               ! for NH pressure departure
LOGICAL :: LLSLHD_SVD               ! for NH vertical divergence
LOGICAL :: LLSLHD_GFL(YGFL%NUMFLDS) ! for GFL variables
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "elarche.intfb.h"
#include "laiddi.intfb.h"
#include "laidqm.intfb.h"
#include "laihvt.intfb.h"
#include "laihvtqm.intfb.h"
#include "laihvtqmh.intfb.h"
#include "laitli.intfb.h"
#include "laitqm.intfb.h"
#include "laitqmh.intfb.h"
#include "laitri.intfb.h"
#include "laitsld.intfb.h"
#include "laitvspcqm.intfb.h"
#include "larche.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LARCINB',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LARCINB') CALL ABOR1('LARCINB: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS + ALLOCATIONS.
!              ------------------------------------------

! * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IWLAG=KXLAG(4)
IF(LDNHDYN) THEN
  ISVDLAG=KXLAG(5)
  ISPDLAG=KXLAG(6)
ELSE
  ISVDLAG=0
  ISPDLAG=0
ENDIF

! * SL horizontal diffusion:
IF (NSITER == 0 ) THEN
  ! * GMV variables:
  LLSLHD_W = LSLHD 
  LLSLHD_T = LSLHD 
  LLSLHD_SPD = LSLHD 
  LLSLHD_SVD = LSLHD 
  ! * GFL variables (currently SLHD can be activated only for q and O3):
  LLSLHD_GFL(1:YGFL%NUMFLDS)=.FALSE.
  DO JGFL=1,YGFL%NUMFLDS
    IF(JGFL == YQ%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "q" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD
    ENDIF
    IF(JGFL == YO3%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "O3" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD
    ENDIF
  ENDDO
ELSE

  ! - In this case the PC scheme is activated and the SLHD interpolations
  !   are activated at the last iteration of the corrector step only.

  ! * GMV variables:
  LLSLHD_W = LSLHD .AND. (NSITER == NCURRENT_ITER)
  LLSLHD_T = LSLHD .AND. (NSITER == NCURRENT_ITER)
  LLSLHD_SPD = LSLHD .AND. (NSITER == NCURRENT_ITER)
  LLSLHD_SVD = LSLHD .AND. (NSITER == NCURRENT_ITER)
  ! * GFL variables (currently SLHD can be activated only for q and O3):
  LLSLHD_GFL(1:YGFL%NUMFLDS)=.FALSE.
  DO JGFL=1,YGFL%NUMFLDS
    IF(JGFL == YQ%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "q" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD .AND. (NSITER == NCURRENT_ITER)
    ENDIF
    IF(JGFL == YO3%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "O3" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD .AND. (NSITER == NCURRENT_ITER)
    ENDIF
  ENDDO
ENDIF

! * Allocations:
IF (LDNHDYN.AND.(.NOT.LGWADV).AND.(ISVDLAG == 3)) ALLOCATE (ZSVDF(KPROMA,KFLEV))
IF (LDNHDYN.AND.(ISPDLAG == 3)) ALLOCATE (ZSPDF(KPROMA,KFLEV))

! ===================================================================

! * Remark about this piece of code: it provides PLON,PLAT,PO,PQ
!   which has already been computed in the sequence
!   lapinea -> laidep -> larcina,
!   so the calculation has become useless here (this useless
!   extra-calculation adds at least a 2% overhead on the model cost
!   for ARPEGE with nsttyp=2).
!   A cleaning must be done in the future, with removing PLON,PLAT,PO,PQ
!   (and also some input arguments of ELARCHE and LARCHE,
!   i.e. KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,PLOCEN,PMUCEN,PCOLON,PSILON,
!   PGEMU,PGSQM2,PGECLO,PGESLO,PCOSCO,PSINCO,PSINLA,PCOPHI,KROT)+LDPLANE
!   from all the code of LARCINB.

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PO,PQ,PLON,PLAT)  
  ENDIF

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & KROT,PLON,PLAT,PO,PQ)  

ENDIF

! ===================================================================

! * calculation of KVSEPC and KVSEPL:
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
    CALL ABOR1('LARCINB: UNABLE TO COMPUTE NVSEPC')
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
    CALL ABOR1('LARCINB: UNABLE TO COMPUTE NVSEPL')
  ENDIF
  KVSEPL=MAX(KVSEPL,IVSEP)

ENDIF

!     ------------------------------------------------------------------

!*       2.    ORIGIN POINT INTERPOLATIONS FOR GMV VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.
!   Remark: the available "high order" interpolators are
!   LAITRI,LAITQM,LAITQMH and LAITSLD for these variables;
!   the trilinear interpolator is LAITLI.
!   For each quantity [X] which has to be interpolated by a
!   "high order" interpolation, the code is generally written as follows:
!     IF (LLSLHD_[X]) THEN
!       CALL LAITSLD
!     ELSEIF(LDQM[X]) THEN
!       CALL LAITQM
!     ELSEIF(LDQMH[X]) THEN
!       CALL LAITQMH
!     ELSE
!       CALL LAITRI
!     ENDIF

IF (KWISA == 3) THEN

  !
  ! * U-Momentum equation:
  !

  ! --- part of the RHS requiring a "high order" interpolation:
  IF(LLSLHD_W) THEN
    CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & POSC,PUSL,PUF)  
  ELSEIF(LDQMW) THEN
    CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PUSL,PUF)  
  ELSEIF(LDQMHW) THEN
    CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PUSL,PUF)  
  ELSE
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PUSL,PUF)  
  ENDIF

  ! --- save U in some cases:
  IF(IWLAG == 3.OR.IWLAG == 4) THEN
    ! remark: IWLAG == 4 is an obsolescent feature (lfullimp).
    IF (LD2TLFF1) THEN
      ! Interpolate U at the origin point and use PUFZ
      ! to store the interpolated quantities.
      IF(LLSLHD_W) THEN
        CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & POSC,PURL0,PUFZ)  
      ELSEIF(LDQMW) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PURL0,PUFZ)  
      ELSEIF(LDQMHW) THEN
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PURL0,PUFZ)  
      ELSE
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PURL0,PUFZ)  
      ENDIF
    ELSE
      ! Save PUF in case of refined treatment of
      ! Coriolis term and lagged physics in 2TL scheme:
      PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
    ENDIF
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  IF(IWLAG == 3) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PUSL2,ZUF)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  ! --- Split physics requiring a trilinear interpolation:
  IF(IWLAG == 3.OR.IWLAG == 4) THEN
    ! remark: IWLAG == 4 is an obsolescent feature (lfullimp).
    IF(LDSLPHY) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PUSLP,PUPF)                
    ENDIF
  ENDIF
   
  !
  ! * V-Momentum equation:
  !

  ! --- part of the RHS requiring a "high order" interpolation:
  IF(LLSLHD_W) THEN
    CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & POSC,PVSL,PVF)  
  ELSEIF(LDQMW) THEN
    CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PVSL,PVF)  
  ELSEIF(LDQMHW) THEN
    CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PVSL,PVF)  
  ELSE
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PVSL,PVF)  
  ENDIF

  ! --- save V in some cases:
  IF(IWLAG == 3.OR.IWLAG == 4) THEN
    ! remark: IWLAG == 4 is an obsolescent feature (lfullimp).
    IF (LD2TLFF1) THEN
      ! Interpolate V at the origin point and use PVFZ
      ! to store the interpolated quantities.
      IF(LLSLHD_W) THEN
        CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & POSC,PVRL0,PVFZ)  
      ELSEIF(LDQMW) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PVRL0,PVFZ)  
      ELSEIF(LDQMHW) THEN
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PVRL0,PVFZ)  
      ELSE
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PVRL0,PVFZ)  
      ENDIF
    ELSE
      ! Save PVF in case of refined treatment of
      ! Coriolis term and lagged physics in 2TL scheme:
      PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
    ENDIF
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  IF(IWLAG == 3) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PVSL2,ZVF)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  ! --- Split physics requiring a trilinear interpolation:
  IF(IWLAG == 3.OR.IWLAG == 4) THEN
    ! remark: IWLAG == 4 is an obsolescent feature (lfullimp).
    IF(LDSLPHY) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PVSLP,PVPF)                
    ENDIF
  ENDIF

  !
  ! * Temperature equation:
  !

  ! --- part of the RHS requiring a "high order" interpolation:
  IF(LLSLHD_T) THEN
    CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & POSC,PTSL,PTF)  
  ELSEIF(LDQMT) THEN
    CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PTSL,PTF)  
  ELSEIF(LDQMHT) THEN
    CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PTSL,PTF)  
  ELSE
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PTSL,PTF)  
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  IF(ITLAG == 3) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PTSL2,ZTF)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  ! --- Split physics requiring a trilinear interpolation:
  IF(ITLAG == 3 .OR. ITLAG == 4) THEN
    ! remark: ITLAG == 4 is an obsolescent feature (lfullimp).
    IF(LDSLPHY) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PTSLP,PTPF)  
    ENDIF
  ENDIF

  !
  ! * Pressure departure variable equation (NH model):
  !

  IF (LDNHDYN) THEN

    ! --- part of the RHS requiring a "high order" interpolation:
    IF(LLSLHD_SPD) THEN
      CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & POSC,PSPDSL,PSPDF)  
    ELSEIF(LDQMPD) THEN
      CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PSPDSL,PSPDF)  
    ELSEIF(LDQMHPD) THEN
      CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PSPDSL,PSPDF)  
    ELSE
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PSPDSL,PSPDF)  
    ENDIF

    ! --- part of the RHS requiring a trilinear interpolation:
    IF(ISPDLAG == 3) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PSPDSL2,ZSPDF)  
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PSPDF(JROF,JLEV)=PSPDF(JROF,JLEV)+ZSPDF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ENDIF

  !
  ! * Vertical divergence equation (NH model):
  !

  IF (LDNHDYN.AND.(.NOT.LGWADV)) THEN

    ! --- part of the RHS requiring a "high order" interpolation:
    IF(LLSLHD_SVD) THEN
      CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & POSC,PSVDSL,PSVDF)  
    ELSEIF(LDQMVD) THEN
      CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PSVDSL,PSVDF)  
    ELSEIF(LDQMHVD) THEN
      CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PSVDSL,PSVDF)  
    ELSE
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PSVDSL,PSVDF)  
    ENDIF

    ! --- auxiliary variable requiring a "high order" interpolation,
    !     present only if NVDVAR=4 (the SLHD interpolation is never
    !     applied to this quantity):
    IF (NVDVAR == 4) THEN
      IF(LDQMVD) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PSVDAUXSL,PSVDAUXF)  
      ELSEIF(LDQMHVD) THEN
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PSVDAUXSL,PSVDAUXF)  
      ELSE
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PSVDAUXSL,PSVDAUXF)  
      ENDIF
    ENDIF

    ! --- part of the RHS requiring a trilinear interpolation:
    IF(ISVDLAG == 3) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PSVDSL2,ZSVDF)  
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PSVDF(JROF,JLEV)=PSVDF(JROF,JLEV)+ZSVDF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    ORIGIN POINT INTERPOLATIONS FOR GFL VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.
!   Remark: the available "high order" interpolators are
!   LAIHVT,LAIHVTQM,LAIHVTQMH,LAITVSPCQM,LAITRI,LAITQM,LAITQMH and LAITSLD
!   for these variables; the trilinear interpolator is LAITLI.

IF (KWISA == 3) THEN
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN

      ! --- part of the RHS requiring a "high order" interpolation:
      IF(YGFLC(JGFL)%CSLINT == 'LAIHVT    ' ) THEN
        CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVDERW,&
         & PHVW,PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAIHVTQM  ' ) THEN
        CALL LAIHVTQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVDERW,&
         & PHVW,PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAIHVTQMH ' ) THEN
        CALL LAIHVTQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
         & KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVDERW,&
         & PHVW,PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAITVSPCQM' ) THEN
        CALL LAITVSPCQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),KLEV,PDVER,PVINTWS,&
         & PGFLSPSL(1,KFLDN,YGFLC(JGFL)%MP_SPL),PGFLF(1,1,JGFL),&
         & PGFLSL(1,KFLDN,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAITRI    ' ) THEN
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
         & KFLDN,KFLDX,&
         & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAITQM    ' ) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
         & KFLDN,KFLDX,&
         & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAITQMH   ' ) THEN
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
         & KFLDN,KFLDX,&
         & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
         & PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
      ELSEIF(YGFLC(JGFL)%CSLINT == 'LAITSLD   ' ) THEN
        IF (LLSLHD_GFL(JGFL)) THEN
          ! * is currently called for "q", or "O3", if nsiter=0
          !   or at the last step of the corrector step if nsiter>0.
          CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
           & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
           & POSC,PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
        ELSE
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
           & KFLDN,KFLDX,&
           & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
           & PGFLSL(1,KFLDN,JGFL),PGFLF(1,1,JGFL))  
        ENDIF
      ELSE
        CALL ABOR1('LARCINB: UNKNOWN INTERPOLATION TYPE')
      ENDIF

      ! --- Split physics requiring a trilinear interpolation:
      IF(LDSLPHY) THEN
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
         & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
         & PGFLSLP(1,KFLDN,JGFL),PGFLPF(1,1,JGFL))  
      ENDIF

    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.    ORIGIN POINT INTERPOLATIONS FOR GMVS VARIABLES.
!              -----------------------------------------------

! * The interpolations are tri-dimensional and 2D ones.
!   Remark: the available 3D "high order" interpolators are
!   LAITRI,LAITQM and LAITQMH for these variables;
!   the 3D trilinear interpolator is LAITLI;
!   the available 2D "high order" interpolators are
!   LAIDDI and LAIDQM.
!   The SLHD interpolator is never applied on continuity equation.

IF (KWISA == 3) THEN

  !
  ! * Continuity equation:
  !

  ! --- 3D part of the RHS requiring a "high order" interpolation:
  IF(IVLAG == 2) THEN
    IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
       & KFLDN,KFLDX,&
       & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PCSL,PCF)  
    ELSEIF(LDQMP) THEN
      CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
       & KFLDN,KFLDX,&
       & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PCSL,PCF)  
    ELSE
      CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
       & KFLDN,KFLDX,&
       & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PCSL,PCF)  
    ENDIF
  ENDIF
  IF(IVLAG == 4) THEN
    ! remark: IVLAG == 4 is an obsolescent feature (lfullimp).
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
     & PCSL,PCF)  
  ENDIF

  ! --- 3D part of the RHS requiring a trilinear interpolation:
  IF(IVLAG == 3) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PCSL,PCF)  
  ENDIF

  ! --- 2D part of the RHS requiring a "high order" interpolation:
  IF(.NOT.LDQMP.AND..NOT.LDQMHP) THEN
    CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KLH0(1,1,0),&
     & PX,PDP)  
  ELSE
    CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,KLH0(1,1,0),&
     & PX,PDP)  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    ORIGIN POINT INTERPOLATIONS FOR SOME MISCELLANEOUS VARIABLES.
!              -------------------------------------------------------------

! * The interpolations are tri-dimensional ones (excepted for
!   the horizontal quantity "GWD" which requires a horizontal
!   interpolation).
!   Remark: the available 3D "high order" interpolators are
!   LAITRI,LAITQM and LAITQMH for these variables;
!   the 3D trilinear interpolator is LAITLI;
!   the available 2D "high order" interpolators are
!   LAIDDI and LAIDQM.
!   The SLHD interpolator is never applied on these variables.

IF (KWISA == 3) THEN

  !
  ! * 3D term "Y" used in the "LPC_OLD" PC-scheme (NH only):
  !   It requires a trilinear interpolation.
  !
  IF( LPC_OLD.AND.LDNHDYN )THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PYSL,PYF)  
  ENDIF

  !
  ! * Additional GMV and GMVS 3D terms required in the "LPC_NOTR" PC-scheme:
  !   They require trilinear interpolations.
  !   Remark: the option "LPC_NOTR" is obsolescent.
  !
  IF( LPC_NOTR )THEN

    ! - U-momentum equation. 
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PCUSL,PCUF)  
    
    ! - V-momentum equation. 
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PCVSL,PCVF)  

    ! - Temperature equation. 
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PCTSL,PCTF)  

    ! - Pressure departure equation. 
    IF( LDNHDYN )THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PCSPDSL,PCSPDF)  
    ENDIF

    ! - Vertical divergence equation. 
    IF( LDNHDYN.AND.(.NOT.LGWADV) )THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
       & PCSVDSL,PCSVDF)  
    ENDIF

    ! - Continuity equation. 
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PCSPSL,PCSPF)  

  ENDIF

  !
  ! * Term "rs/a" used for the deep atmosphere formulation of equations:
  !   It requires a "high order" interpolation.
  !
  IF (LDVERCOR.AND.LDADVFW) THEN
    IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PVCRSSASL,PVCRSSAF)  
    ELSEIF(LDQMW) THEN
      CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PVCRSSASL,PVCRSSAF)  
    ELSE
      CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PVCRSSASL,PVCRSSAF)  
    ENDIF
  ENDIF

  !
  ! * Additional terms required for diagnostic BBC in NH model.
  !   - Quantity "GWS" requires a 2D horizontal "high order" interpolation.
  !   - If NSVDLAG=2, quantities "DBBC" and "DPHI" requires a "high order"
  !     interpolation (SLHD interpolations, vertical Hermite cubic and
  !     vertical spline cubic interpolations are not coded for these
  !     quantities).
  !   - If NSVDLAG=3, quantities "DBBC" and "DPHI" requires a trilinear
  !     interpolation.
  !   - Note that the calculation which is done for "DBBC" and "DPHI"
  !     only provides the interpolated value for the bottom full layer.
  !
  IF (LDNHDYN.AND.LRDBBC) THEN

    IF(.NOT.LDQMHVD.AND..NOT.LDQMVD) THEN
      CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
       & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
       & PDLO(1:KPROMA,KFLEV,0:3),KLH0(1:KPROMA,KFLEV,0:3),PGWS,PGWSF)  
    ELSE
      CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
       & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
       & PDLO(1:KPROMA,KFLEV,0:3),KLH0(1:KPROMA,KFLEV,0:3),PGWS,PGWSF)  
    ENDIF

    IF (ISVDLAG == 2) THEN

      IF(.NOT.LDQMHVD.AND..NOT.LDQMVD) THEN
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
         & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
         & PDLO(1:KPROMA,KFLEV,0:3),KL0(1:KPROMA,KFLEV,0:3),&
         & PDVER(1:KPROMA,KFLEV),PVINTW(1:KPROMA,KFLEV,2:4),&
         & PDBBC,PDBBCF)  
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
         & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
         & PDLO(1:KPROMA,KFLEV,0:3),KL0(1:KPROMA,KFLEV,0:3),&
         & PDVER(1:KPROMA,KFLEV),PVINTW(1:KPROMA,KFLEV,2:4),&
         & PDPHI,PDPHIF)  
      ELSEIF(LDQMVD) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
         & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
         & PDLO(1:KPROMA,KFLEV,0:3),KL0(1:KPROMA,KFLEV,0:3),&
         & PDVER(1:KPROMA,KFLEV),PVINTW(1:KPROMA,KFLEV,2:4),&
         & PDBBC,PDBBCF)  
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
         & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
         & PDLO(1:KPROMA,KFLEV,0:3),KL0(1:KPROMA,KFLEV,0:3),&
         & PDVER(1:KPROMA,KFLEV),PVINTW(1:KPROMA,KFLEV,2:4),&
         & PDPHI,PDPHIF)  
      ELSE
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
         & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
         & PDLO(1:KPROMA,KFLEV,0:3),KL0(1:KPROMA,KFLEV,0:3),&
         & PDVER(1:KPROMA,KFLEV),PVINTW(1:KPROMA,KFLEV,2:4),&
         & PDBBC,PDBBCF)  
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
         & KFLDX,PDLAT(1:KPROMA,KFLEV),PCLA(1:KPROMA,KFLEV,2:4),&
         & PDLO(1:KPROMA,KFLEV,0:3),KL0(1:KPROMA,KFLEV,0:3),&
         & PDVER(1:KPROMA,KFLEV),PVINTW(1:KPROMA,KFLEV,2:4),&
         & PDPHI,PDPHIF)  
      ENDIF

    ELSEIF (ISVDLAG == 3) THEN

      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
       & KFLDX,PDLAT(1:KPROMA,KFLEV),PDLO(1:KPROMA,KFLEV,1:2),&
       & KL0(1:KPROMA,KFLEV,1:2),PDVER(1:KPROMA,KFLEV),&
       & PDBBC,PDBBCF)  
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN,&
       & KFLDX,PDLAT(1:KPROMA,KFLEV),PDLO(1:KPROMA,KFLEV,1:2),&
       & KL0(1:KPROMA,KFLEV,1:2),PDVER(1:KPROMA,KFLEV),&
       & PDPHI,PDPHIF)  

    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       6.    ORIGIN POINT INTERPOLATIONS FOR U AND V.
!              ----------------------------------------

!  (U and V only; used in adjoint of semi-Lagrangian. Assumes NWLAG=3,
!  simple cubic and linear interpolations)

IF (KWISA == 4) THEN

  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
   & PUSL,PUF)  
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
   & PVSL,PVF)  
  ! * Save PUF,PVF in case of refined treatment of
  !   Coriolis term and lagged physics in 2TL scheme:
  PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
  PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PUSL2,ZUF)  
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PVSL2,ZVF)  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
      PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       7.    DESALLOCATIONS.
!              ---------------

IF (ALLOCATED(ZSVDF)) DEALLOCATE(ZSVDF)
IF (ALLOCATED(ZSPDF)) DEALLOCATE(ZSPDF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINB',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINB
