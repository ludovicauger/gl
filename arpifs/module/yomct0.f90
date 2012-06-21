MODULE YOMCT0


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the job - constant within job

!========== TECHNICAL SWITCHES ================================================

! ----- configuration:
! NCONF      : configuration of the job

!                0- 99 : 3-D integration job
!              100-199 : variational job
!              200-299 : 2-D integration job
!              300-349 : KALMAN filter
!              350-399 : predictability model
!              400-499 : test of the adjoint
!              500-599 : test of the tangent linear model
!              600-699 : eigenvalue/vector solvers
!              700-799 : optimal interpolation
!              800-899 : sensitivity
!              900-999 : miscellaneous other configurations.

!                    1 : 3-D primitive equation model

!                  101 : 4-D VAR with 3-D P.E. model
!                  121 : 4-D VAR with shallow-water model
!                  122 : 4-D VAR with vorticity equation model
!                  123 : 4-D VAR with linear gravity wave model
!                  131 : incremental 4-D VAR/3-D VAR
!                  151 : 3-D VAR with 3-D P.E. model

!                  201 : shallow-water model
!                  202 : vorticity equation model
!                  203 : linear gravity wave model

!                  301 : KALMAN filter with 3-D P.E. model
!                  321 : KALMAN filter with shallow-water model
!                  322 : KALMAN filter with vorticity equation model
!                  323 : KALMAN filter with linear gravity wave model

!                  351 : local predictability with 3-D P.E. model
!                  371 : local predictability with shallow-water model
!                  372 : local predictability with vorticity equation model
!                  373 : local predictability with linear gravity wave model

!                  401 : test of adjoint with 3-D P.E. model
!                  421 : test of adjoint with shallow-water model
!                  422 : test of adjoint with vorticity equation model
!                  423 : test of adjoint with linear gravity wave model

!                  501 : test of tangent linear with 3-D P.E. model
!                  521 : test of tangent linear with shallow-water model
!                  522 : test of tangent linear with vorticity equation model
!                  523 : test of tangent linear with linear gravity wave model

!                  601 : eigenvalue/vector solver for 3-D P.E. model
!                  621 : eigenvalue/vector solver for shallow-water model
!                  622 : eigenvalue/vector solver for vorticity equation model
!                  623 : eigenvalue/vector solver for linear gravity wave model

!                  701 : optimal interpolation with CANARI

!                  801 : sensitivity with 3-D P.E. model

!                  901 : set up initial conditions (CPREP1)
!                  903 : set up initial conditions (CPREP5)
!                  911 : computes dilatation matrices for spectral space
!                  912 : computes rotation matrices for spectral space
!                  923 : initialisation of climatologic files
!                  940 : corrects the dry surface pressure in an ARPEGE file
!                        to keep total mass constant compared to a reference
!                        ARPEGE file (CORMASS)
!                  951 : difference between 2 model states (CPREP2)
!                  952 : computes wind and gridpoint fields (CPREP3)
!                  953 : computes gridpoint gradient fields (CPREPAD)

! ----- multitasking:
! LMLTSK     : .T. = with multitasking
! NTASKS     : number of tasks for multitasking

! ----- variables linked with diagnostics and outputs:
! LMPLOT     : .T. = plotting requested
! NFRPLT     : plotting frequency
! LALLOPR    : .T. = print information about all allocations/deallocations
! NPRINTLEV  : 0 = "basic prints'; 1 = "more prints"; 2 = "debug prints"

! ----- type of file used:
! LFDBOP     : .T. = fields data base utilized
! LGRBOP     : .T. = output in GRIB (not ARPEGE)
! LFBDAP     : .T. = diagnostics written on trajectory files
! LCOORD     : .T. = model coordinates written on trajectory files
! LARPEGEF   : .T. = use ARPEGE files
! LAGHIS     : .T. = lagged physics output on history files
! CNDISPP    : directory of display files

! ----- variables linked to post-processing:
! LFPOS      : .T. = use of Full-POS rather than POS
! CFPNCF     : name of Full-POS control file (pseudo-configuration 927)
! LFPART2    : .T. = second part of interpolations for changing geometry
!              (pseudo-configuration 927)
! CFDIRLST   : path of postprocessing listing file
! CNPPATH    : directory of postprocessing namelist files

! ----- type of Fourier transforms:
! NFFTCR     : 1 = use of ECLIB FFT (FFT991), 2 = use of CRAY FFT (RFFTMLT).
! LNEWFFT    : .T. = use new routine FFT992 instead of FFT991

! ----- use of transmission coefficients stored in Fourier or spectral space:
! LRETC      : .T. = reading spectral transmission coefficients on file
!              for simplified physics.
! LRETCFOU   : .T. = reading Fourier transmission coefficients on file
!              for simplified physics.
! LWRTC      : .T. = writing spectral transmission coefficients on file.
! LWRTCFOU   : .T. = writing Fourier transmission coefficients on file.
! LRFOUTCNORM: activates diagnostics on Fourier transmission coefficients.
!              - LRFOUTCNORM(1)=.T.: global statistics.
!              - LRFOUTCNORM(2)=.T.: statistics per latitude.
!              - LRFOUTCNORM(3)=.T.: statistics per layer.
!              - LRFOUTCNORM(4)=.T.: statistics per wavenumber.
! LRGPTCNORM : activates diagnostics on grid-point transmission coefficients.
!              - LRGPTCNORM(1)=.T.: global statistics.
!              - LRGPTCNORM(2)=.T.: statistics per latitude.
!              - LRGPTCNORM(3)=.T.: statistics per layer.

! ----- IO scheme:
! LIOLPOL    : .TRUE. if IO for Legendre polynomials
! LIOFOU1    : .TRUE. if IO for first/second scan Fourier data
! LIOFOU15   : .TRUE. if IO for first/second scan Fourier data (trajectory)
! LIOFOU2    : .TRUE. if IO for second/third scan Fourier data
! LIOTMDT    : .TRUE. if IO for t-dt grid-point data
! LIODTND    : .TRUE. if IO for diabatic tendencies in NMI
! LIOGPP     : .TRUE. if IO for surface fields
! LIOGP5     : .TRUE. if IO for surface fields (trajectory)
! LIOCFU     : .TRUE. if IO for CFU diagnostics
! LIOXFU     : .TRUE. if IO for XFU diagnistics
! LIOHOU     : .TRUE. if IO for explicit NMI files
! LIOPIN     : .TRUE. if IO for implicit NMI help arrays
! LIOGAUX    : .TRUE. if IO for unfitted FULL-POS data
! LIOGPUA    : .TRUE. if IO for upper air grid-point fields
! LIOSPEC    : .TRUE. if IO for spectral arrays
! LIOSPBUF   : .TRUE. if IO for spectral arrays (incremental variational)
! LIOSSU     : .TRUE. if IO for saving surface fields before post-processing
! LIOSCF     : .TRUE. if IO for saving CFU fields before post-processing
! LIOSXF     : .TRUE. if IO for saving XFU fields before post-processing
! LIOSUA     : .TRUE. if IO for saving dynamical GP fields before post-proc.

! ----- other variables:
! LNF        : .T. = start, .F. = restart
! LNOR       : .T. = change of orography
! LSMSSIG    : .T. = send signals to SMS (ECMWF supervisor)
! LCRAYPVP   : .T. = running on CRAY PVP system (C90,YMP..)
! LOPDIS     : .T. = calls OPDIS
! NSPACE     : memory manager space for the model (NO LONGER USED!!)
! NTRALO     : changes from 0 to 1 when trajectory is allocated.
! NCYCLE     : cycle identifier
! CNMEXP     : name of the experiment
!              An experiment is identified by its name (16 characters)
!              and its cycle (typically same experiment but without a bug)
! CFCLASS    : class for use by FDB
! CTYPE      : type for use by FDB
! LBACKG     : ???
! LMINIM     : ???

!========== MODEL SWITCHES ====================================================
! Remark: this section containes some dynamical variables which cannot be
!         put in NAMDYN because they are used in routines called before SUDYN
!         and sometimes to allocate some arrays.

! ----- physics:
! LSEPPH    : .TRUE. = physics to be done in separate step

! ----- advection scheme, semi-Lagrangian scheme:
! LFROG     : .TRUE. = leap-frog (otherwise Matsuno)
! NTSPL     : time-splits (1 if leap-frog, 2 if Matsuno)
! LSLAG     : .TRUE. = semi-lagrangian on
! LTWOTL    : .TRUE. if two-time-level semi-Lagrangian scheme will be used
! LRDAORG   : .TRUE. if double averaging of orographic terms in SL scheme
! LRFRIC    : .TRUE. = Rayleigh friction in zonal wind (for p < 9.9hPa)
! LVENIN    : .T.: non interpolating vertical semi-Lagrangien scheme
!             .F.: interpolating vertical semi-Lagrangien scheme
! LCUD      : .F.: high-order horizontal interpolations are 12-points ones
!                  in the semi-lagrangian scheme.
!             .T.: high-order horizontal interpolations are CUD-5 ones 
!                  (Hermite cubic with CUD-5 horizontal derivatives)
!                  in the semi-lagrangian scheme.
! LRADVTORO : in the SL scheme, refined computation of the origin point, then
!             add a residual horizontal advection from 'O' (first position
!             of the origin point where interpolations are done) to 'ON'
!             (refined computation of the origin point).

! ----- vertical discretisation, vertical boundaries:
! LAPRXPK   : way of computing full-levels pressures in primitive equation
!             hydrostatic model.
!             .T.: full levels are computed by PK=(PK+1/2 + PK-1/2)*0.5
!             .F.: full levels are computed by a more complicated formula
!                  consistent with "alpha" in geopotential formula.
! LREGETA   : .T.: for the interlayer L, ETA(L)=L/NFLEV
!             .F.: for the interlayer L, ETA(L)=A(L)/P0+B(L)
! LRUBC     : .T.: if radiational upper boundary condition
! LVSLWBC   : .T.: if new formulation of lower boundary condition for vert. div.

! ----- numbering of timesteps:
! NSTART    : first timestep of model
! NSTOP     : last timestep of model

! ----- quadrature:
! NQUAD     : 1 ====> GAUSS, 2 ====> LOBATTO as quadrature

! ----- type of equations:
! LNHDYN    : .T. if 3-D non-hydrostatic dynamics is active
! L2DVE     : .T. if 2-D vorticity equation model (internal)
! L2DGW     : .T. if 2-D linear gravity wave model (internal)
! L2DSW     : .T. if 2-D shallow-water model (internal)

! ----- way of computing initial state:
! N2DINI    : 1 initialization for 2D with Haurwitz wave
!           : 2 initialization for 2D with real fields
! N3DINI    : 1 initialization for 3D with standard atmosphere
!             (not available since cycle 12)
!           : 0 initialization for 3D with real fields
! LGPOROG   : .T. orography to be initialised from grid-point input

! ----- semi-implicit scheme:
! LSIDG     : .F.: Semi-implicit-scheme with reduced divergence.
!             .T.: Semi-implicit scheme with not reduced divergence.
! LSITRIC   : .T.: if "tridiagonal" solver is used for the vertically
!             coupled semi-implicit equations

! ----- horizontal diffusion scheme:
! NOPGMR  : Order of the polynomial approximating (GM)**REXPDHU
!           in the horizontal diffusion unified scheme.

! ----- control of variables which are transformed in spectral space:
! LSPRT     : .T.: if R*T/Rd "virtual temperature" as spectral variable

! ----- diagnostics and frequencies:
! NSPPR     : 0: no spectrum printed in spnorm; only global norms averaged
!             on the vertical are printed
!           : 1: no spectrum printed in spnorm; only global norms averaged
!             on the vertical and global norms on each layer are printed
!           : 2: both total wavenumber spectrum and zonal wavenumber spectrum
!             are printed
! LMDYPP    : .T. = modern dynamical meteorology post-processing active
! NFRPOS    : frequency of post-processing events (time-steps)
! NFRISP    : frequency of isp (animation !) events (time-steps)
! NFRCO     : frequency of coupled fields (time-steps)
! NFRHIS    : frequency of history write_ups (time-steps)
! NFRMASSCON: frequency of mass conservation fixup (time-steps)
! NFRGDI    : frequency of grid-point space diagnostics
! NFRSDI    : frequency of spectral space diagnostics
! NFRDHFG   : write-up frequency of global DDH
! NFRDHFZ   : write-up frequency of zonal DDH
! NFRDHFD   : write-up frequency of "limited domain" DDH
! NFRDHP    : write-up frequency of DDH files
! NPOSTS    : array containing postprocessing steps
! NPISPS    : array containing isp (animation !) steps
! NHISTS    : array containing history write-up steps
! NMASSCONS : array containing mass conservation fixup steps
! NGDITS    : array containing grid point diagnostics steps
! NSDITS    : array containing spectral diagnostics steps
! NDHFGTS   : array containing write out steps for global DDH
! NDHFZTS   : array containing write out steps for zonal means DDH
! NDHFDTS   : array containing write out steps for limited areas DDH
! NDHPTS    : array containing write out steps for DDH
! Explanation for N[XXX]TS:
!             1) if N[XXX]TS(0)=0 action if MOD(JSTEP,NFR[XXX])=0
!             2) if N[XXX]TS(0)>0 N[XXX]TS(0) significant numbers in 
!                N[XXX]TS are then considered and:
!                action for JSTEP=N[XXX]TS(.)*NFR[XXX]
!             3) IF N[XXX]TS(0)<0
!                action for JSTEP=(N[XXX]TS(.)/DELTAT)*NFR[XXX]

!========== ASSIMILATION SWITCHES =============================================

! LNOBGON : .F. if eq. .T. no stop if unsuccessful reading of CMA files
! LSIMUL  : .F. = for subsurface data rejection and check on orography in
!                 observation simulation (don't mix with LSIMOB!)
! LCANARI : .T. = term to control French OI
! LCASIG  : .T. = interpolation of the model errors (French OI)
! LGUESS  : .T. = term of first guess included
! LCVROSS : .T. = restrict contributions to gradient to that of Rossby modes
! LOBS    : .T. = term of observations included
! LSIMOB  : .T. = if simulated observations
! LOBSC1  : .T. = term of observations included in configuration 1
! LSCREEN : .T. = observation screening for variational assimilation
! LOBSREF : .T. = comparison to observation for the trajectory (NCONF=131)
! LOBSIO  : .T. = if I/O scheme for observation
! LADJORO : .T. = if increments are initialised (incremental approach only)
! LTRAJ   : .T. = f trajectory is saved on file (for/in another job)
! LTRAJGG : .T. = if grid-point trajectory is not written but taken from SUGRIDF
! NCNTVAR : Definition of the control variable of a variational job.
!           = 1 ===> control variables are model variables
!           = 2 ===> control variables are normalized departures of
!                    model variables from the background field
!           = 3 ===> ..........
! NDISPL  : To print only once the memory mapping in SUALLT
! LOLDPP  : .T. use "old" p.p. of T,Q,U and V
! NSTEPINI: Initial step in hours for the initial conditions
!           at the beginning of 4D-Var trajectory (usually 3 hours).
!           It is used to update the step while saving the FCs along
!           the first trajectory.

!========== ALADIN SWITCHES ===================================================

! LELAM   : .T. = limited area model with coupling or fully biperiodic
!                 model (torus)
!           .F. = global model (sphere)
! LRPLANE : .T. = plane cartesian geometry
!           .F. = spherical geometry
! LBLEND  : .T. = ALADIN with spectral blending
! NI0     : Low edge total wavenumber for spectral blending in ALADIN
! NI1     : High edge total wavenumber for spectral blending in ALADIN

!========== DISTRIBUTED MEMORY SWITCHES =======================================

! LMESSP  : .T. = distributed memory message passing version used
!           .F. = shared memory (macro tasked) version used
! NMESSP  : 1 if LMESSP=.T.; 0 if LMESSP=.F.
! NPROC   : Total number of processors requested for this run
! NPRGPNS : Number of processors used during grid-point phase in North-South
!           direction (previously known as NPROCA)
! NPRGPEW : Number of processors used during grid-point phase in East-West
!           direction (previously known as NPROCB)
! NPRTRNS : Number of processors used during transform phase in North-South
!           direction (previously the same as NPROCA and now implemented
!           such that NPRTRNS=NPTRW)
! NPRTRM  : Number of processors used during spectral computations in
!           meridional wave direction (previously the same as NPROCA
!           and now implemented such that NPRTRM=NPTRW)
! NPRTRN  : Number of processors used during spectral computations in total
!           wave direction (previously the same as NPROCA and now implemented
!           such that NPRTRN=NPTRV)
! NPRTRW  : Number of processors used during transform phase in wave space
!           (previously the same as NPROCA)
! NPRTRV  : Number of processors used during transform phase in vertical
!           direction (previously known as NPROCB)
! NPROCK  : Number of processors to be used simultaneously
!           to execute NUMKF Kalman filter forecasts.
! NPROCNPH: Number of processors used in recursive transposition (default=1)
! LOUTPUT : .T. = diagnostic output requested on this PE
! NOUTPUT : 0 = No diagnostic output
!           1 = Only diagnostic output from PE1 ( default )
!           2 = Diagnostic output from all PEs into separate files
! NINSTR1 : Number of time steps instrumented
! NINSTR2 : Number of time steps instrumented
! LFAST   : .T. fastest possible run time (possibly at expense of extra memory)
! LREFOUT : .T. compare to reference run
! LREFGEN : .T. to generate reference file
! LMPDIAG : .T. = extensive message passing diagnostic output requested

!==============================================================================

! * Parameters:
INTEGER_M, PARAMETER :: JPNPST=240

! * Technical switches:
INTEGER_M :: NCONF
LOGICAL LMLTSK
INTEGER_M :: NTASKS
LOGICAL LMPLOT
INTEGER_M :: NFRPLT
LOGICAL LALLOPR
INTEGER_M :: NPRINTLEV
LOGICAL LFDBOP
LOGICAL LGRBOP
LOGICAL LFBDAP
LOGICAL LCOORD
LOGICAL LARPEGEF
LOGICAL LAGHIS
CHARACTER*120 CNDISPP
LOGICAL LFPOS
CHARACTER*6 CFPNCF
LOGICAL LFPART2
CHARACTER*120 CFDIRLST
CHARACTER*120 CNPPATH
INTEGER_M :: NFFTCR
LOGICAL LNEWFFT
LOGICAL LRETC
LOGICAL LRETCFOU
LOGICAL LWRTC
LOGICAL LWRTCFOU
LOGICAL LRFOUTCNORM(4)
LOGICAL LRGPTCNORM(3)
LOGICAL LIOLPOL
LOGICAL LIOFOU1
LOGICAL LIOFOU15
LOGICAL LIOFOU2
LOGICAL LIOTMDT
LOGICAL LIODTND
LOGICAL LIOGPP
LOGICAL LIOGP5
LOGICAL LIOCFU
LOGICAL LIOXFU
LOGICAL LIOHOU
LOGICAL LIOPIN
LOGICAL LIOGAUX
LOGICAL LIOGPUA
LOGICAL LIOSPEC
LOGICAL LIOSPBUF
LOGICAL LIOSSU
LOGICAL LIOSCF
LOGICAL LIOSXF
LOGICAL LIOSUA
LOGICAL LNF
LOGICAL LNOR
LOGICAL LSMSSIG
LOGICAL LCRAYPVP
LOGICAL LOPDIS
INTEGER_M :: NSPACE
INTEGER_M :: NTRALO
INTEGER_M :: NCYCLE=191
CHARACTER*16 CNMEXP
CHARACTER*2 CFCLASS
CHARACTER*2 CTYPE
LOGICAL LBACKG
LOGICAL LMINIM

! * Model switches:
LOGICAL LSEPPH
LOGICAL LFROG
INTEGER_M :: NTSPL
LOGICAL LSLAG
LOGICAL LTWOTL
LOGICAL LRDAORG
LOGICAL LRFRIC
LOGICAL LVENIN
LOGICAL LCUD
LOGICAL LRADVTORO
LOGICAL LAPRXPK
LOGICAL LREGETA
LOGICAL LRUBC
LOGICAL LVSLWBC
INTEGER_M :: NSTART
INTEGER_M :: NSTOP
INTEGER_M :: NQUAD
LOGICAL LNHDYN
LOGICAL L2DVE
LOGICAL L2DGW
LOGICAL L2DSW
INTEGER_M :: N2DINI
INTEGER_M :: N3DINI
LOGICAL LGPOROG
LOGICAL LSIDG
LOGICAL LSITRIC
INTEGER_M :: NOPGMR
LOGICAL LSPRT
INTEGER_M :: NSPPR
LOGICAL LMDYPP
INTEGER_M :: NFRPOS
INTEGER_M :: NFRISP
INTEGER_M :: NFRCO
INTEGER_M :: NFRHIS
INTEGER_M :: NFRMASSCON
INTEGER_M :: NFRGDI
INTEGER_M :: NFRSDI
INTEGER_M :: NFRDHFG
INTEGER_M :: NFRDHFZ
INTEGER_M :: NFRDHFD
INTEGER_M :: NFRDHP
INTEGER_M :: NPOSTS(0:JPNPST)
INTEGER_M :: NPISPS(0:JPNPST)
INTEGER_M :: NHISTS(0:JPNPST)
INTEGER_M :: NMASSCONS(0:JPNPST)
INTEGER_M :: NGDITS(0:JPNPST)
INTEGER_M :: NSDITS(0:JPNPST)
INTEGER_M :: NDHFGTS(0:JPNPST)
INTEGER_M :: NDHFZTS(0:JPNPST)
INTEGER_M :: NDHFDTS(0:JPNPST)
INTEGER_M :: NDHPTS(0:JPNPST)

! * Assimilation:
LOGICAL LNOBGON
LOGICAL LSIMUL
LOGICAL LCANARI
LOGICAL LCASIG
LOGICAL LGUESS
LOGICAL LCVROSS
LOGICAL LOBS
LOGICAL LSIMOB
LOGICAL LOBSC1
LOGICAL LSCREEN
LOGICAL LOBSREF
LOGICAL LOBSIO
LOGICAL LADJORO
LOGICAL LTRAJ
LOGICAL LTRAJGG
INTEGER_M :: NCNTVAR
INTEGER_M :: NDISPL
LOGICAL LOLDPP
INTEGER_M :: NSTEPINI

! * ALADIN:
LOGICAL LELAM
LOGICAL LRPLANE
LOGICAL LBLEND
INTEGER_M :: NI0
INTEGER_M :: NI1

! * Distributed memory:
LOGICAL LMESSP
INTEGER_M :: NMESSP
INTEGER_M :: NPROC
INTEGER_M :: NPRGPNS
INTEGER_M :: NPRGPEW
INTEGER_M :: NPRTRNS
INTEGER_M :: NPRTRM
INTEGER_M :: NPRTRN
INTEGER_M :: NPRTRW
INTEGER_M :: NPRTRV
INTEGER_M :: NPROCK
INTEGER_M :: NPROCNPH
LOGICAL LOUTPUT
INTEGER_M :: NOUTPUT
INTEGER_M :: NINSTR1
INTEGER_M :: NINSTR2
LOGICAL LFAST
LOGICAL LREFOUT
LOGICAL LREFGEN
LOGICAL LMPDIAG

!     ------------------------------------------------------------------
END MODULE YOMCT0
