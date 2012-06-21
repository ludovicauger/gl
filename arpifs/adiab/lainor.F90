SUBROUTINE LAINOR( &
 ! --- INPUT ---------------------------------------------------------
 & CDCONF,KASLB1,KPROMA,KPROMVC,&
 & KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KHVI,&
 & LDFINDVSEP,LDADJO,&
 & LDVERCOR,LDADVFW,&
 & KVLAG,KWLAG,KTLAG,KSVDLAG,KSPDLAG,&
 & LDPLANE,LDNHDYN,&
 & LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP,&
 & LDQMVD,LDQMHVD,LDQMPD,LDQMHPD,&
 & LDSLPHY,LD2TLFF1,&
 & PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,&
 & PGFLL9,PGFLSPL9,PCL9,PX,&
 & PSVDL9,PSVDL0,PSVDAUXL9,PSPDL9,PSPDL0,PYL9,&
 !--------- JV PC ---------------
 & PCUL9  , PCVL9  ,PCTL9,&
 & PCSPDL9, PCSVDL9,PCSPL9,&
 !-------------------------------  
 & PVCRSSAL9,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,PVDERW,PHVW,&
 & PDBBCL9,PDPHIL9,PGWSL9,&
 & POSC,&
 ! --- INPUT/OUTPUT --------------------------------------------------
 & KVSEPC,KVSEPL,&
 ! --- OUTPUT --------------------------------------------------------
 & PLON,PLAT,&
 & PO,PQ,&
 & PDP9,PU9,PV9,PT9,&
 & PGFL9,PC9,PSVD9,PSVDAUX9,PSPD9,PY9,&
 !--------- JV PC ---------------
 & PCU9  , PCV9  ,PCT9,&
 & PCSPD9, PCSVD9,PCSP9,&
 !-------------------------------  
 & PVCRSSA9,&
 & PZUZ9,PZVZ9,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & PDBBC9,PDPHI9,PGWS9,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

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
!          CDCONF      - config of work (will be needed for impl. physics)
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
!          LDFINDVSEP  - compute KVSEPC, KVSEPL if .TRUE.
!          LDADJO      - T: called from LAPINEAD: only U,V to be interpolated.
!                        F: called from LAPINEB, normal set of interpolations.
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          LDADVFW     - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                        formulation for "- 2 Omega Vec W k" Coriolis term.
!          KVLAG       - switch for discretization of continuity equation.
!          KWLAG       - switch for discretization of momentum equation.
!          KTLAG       - switch for discretization of temperature equation.
!          KSVDLAG     - switch for discretization of "d-hat" equation.
!          KSPDLAG     - switch for discretization of "P-hat" equation.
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
!          PGFLL9      - Quantity to interpolate at O in 
!                         unified_treatment grid-point fields
!          PGFLSPL9    - Spline representation of above.
!          PCL9        - 3D quantity to interpolate at O in continuity eqn.
!          PX          - 2D quantity to interpolate at O in continuity eqn.
!          PSVDL9      - 3D quantity to interpolate at O in vert.div. eqn.
!          PSVDL0      - Second quantity to interpolate at O in vert.div.
!                        eqn. if NSVDLAG=3.
!          PSVDAUXL9   - 3D quantity to interpolate at O in auxiliary 
!                        vertical divergence equation (if NVDVAR=4).
!          PSPDL9      - 3D quantity to interpolate at O in pressure dep. eqn.
!          PSPDL0      - Second quantity to interpolate at O in press.dep.
!                        eqn. if NSPDLAG=3.
!          PYL9        - 3D quantity to interpolate at O in the Y-term.
!          PC[X]L9      - 3D quantity to interpolate at O for LPC_NOTR scheme
!          PVCRSSAL9   - "rs/a" to interpolate at O.
!          PULP9       - additional quantity in U-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PVLP9       - additional quantity in V-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PTLP9       - additional quantity in T eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PGFLLP9     - additional quantity in unified_treatment grid-point fields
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
!          PDBBCL9     - (dgw_s/dt)/pressure depth (3D) to interpolate at O.
!          PDPHIL9     - (p/mRT) (3D) to interpolate at O.
!          PGWSL9      - 2D quantity (gw_s) to interpolate at O(L).
!          POSC        - kappa function controlling mergence in the SLHD scheme.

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
!          PGFL9       - Interpolated quantity at O in the 
!                          unified_treatment grid-point fields
!          PC9         - Interpolated 3D quantity at O in the cont. eqn.
!          PSVD9       - Interpolated 3D quantity at O in vert.div. eqn.
!          PSVDAUX9    - Interpolated 3D quantity at O in auxiliary
!                        vertical divergence equation (if NVDVAR=4).
!          PSPD9       - Interpolated 3D quantity at O in press.dep. eqn.
!          PY9         - Interpolated 3D quantity at O in the Y-term.
!          PC[X]9      - Interpolated 3D quantity at O for LPC_NOTR scheme
!          PVCRSSA9    - Interpolated "rs/a" at O.
!          PZUZ9 and PZVZ9 for SL2TL scheme:
!          PZUZ9       - Interpolated U-wind at O for L2TLFF=.T. option.
!          PZVZ9       - Interpolated V-wind at O for L2TLFF=.T. option.
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PGFLP9      - Interpolated quantity at O in unified_treatment grid-point fields
!          PDBBC9      - interpolated (dgw_s/dt)/(pressure depth)_L at O.
!          PDPHI9      - interpolated (p/mRT)_L at O.
!          PGWS9       - interpolated (gw_s) at O(L).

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
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        Modified 02-09-30 by P. Smolikova : variable d4 in NH
!        Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!        Modified 2003-08-19 by F. Vana: SL difusion.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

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
LOGICAL           ,INTENT(IN)    :: LDADJO 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
LOGICAL           ,INTENT(IN)    :: LDADVFW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSVDLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPDLAG 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSPL9(KASLB1,KFLDN:KFLDX,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KASLB1,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PYL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSPDL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSVDL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSPL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSAL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PULP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVLP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTLP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLLP9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHIL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWSL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POSC(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL9(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PC9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDAUX9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PY9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCU9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCV9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSPD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSVD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSA9(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZUZ9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZVZ9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLP9(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBC9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHI9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWS9(KPROMA) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)
INTEGER(KIND=JPIM) :: IROT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAINOR',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAINOR') CALL ABOR1('LAINOR: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (LDADJO) THEN
  IWISA=4
ELSE
  IWISA=3
ENDIF

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG
IXLAG(5)=KSVDLAG
IXLAG(6)=KSPDLAG

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

CALL LARCINB(CDCONF,&
 & KASLB1,KPROMA,KPROMVC,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KHVI,&
 & LDFINDVSEP,&
 & LDVERCOR,LDADVFW,&
 & IWISA,IXLAG,IROT,LDPLANE,LDNHDYN,&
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
 & PURL,PVRL,PX,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,&
 & PGFLL9,PGFLSPL9,PCL9,&
 & PSVDL9,PSVDL0,PSVDAUXL9,PSPDL9,PSPDL0,PYL9,&
 !--------- JV PC ---------------
 & PCUL9  , PCVL9  ,PCTL9,&
 & PCSPDL9, PCSVDL9,PCSPL9,&
 !-------------------------------   
 & PVCRSSAL9,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PDBBCL9,PDPHIL9,PGWSL9,&
 & POSC,&
 & KVSEPC,KVSEPL,&
 & PLON,PLAT,&
 & PO,PQ,&
 & PDP9,&
 & PU9,PV9,PT9,&
 & PGFL9,PC9,PSVD9,PSVDAUX9,PSPD9,PY9,&
 !--------- JV PC ---------------
 & PCU9  , PCV9  ,PCT9,&
 & PCSPD9, PCSVD9,PCSP9,&
 !-------------------------------   
 & PVCRSSA9,&
 & PZUZ9,PZVZ9,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & PDBBC9,PDPHI9,PGWS9,&
 & 'LARCINB')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAINOR',1,ZHOOK_HANDLE)
END SUBROUTINE LAINOR
