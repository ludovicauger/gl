      MODULE YOMKAL

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*     YOMKAL
!     Author : F.Bouttier at GMAP 07 sept 1992 updated 26 nov 1992

! LEXPJB   : to use EKF explicit covariances in the Jb cost-function
! LVORCOV  : to restrict the covariances and hessian to vorticity
! LNHEMIS  : to restrict the covariances to the Northern Hemisphere
! LWRHESS  : to write the explicit hessian matrix of 3D/4D-Var

! NEVOCOV  : Configuration of covariance matrix prediction method :
!             0 : no prediction (may only be modified by the analysis)
!             1 : brute force prediction, integrate lines and columns
!             2 : build the explicit TL resolvent and its transpose
!             3 : stationary exponential variance growth
!             4 : elaborate parameterization of variances
!             5 : hypothesis of local sensitivity
!             6 : Monte Carlo on covariances
!             7 : Monte Carlo on the resolvent
! ERRDYN   : Adimensional speed of error growth for nevocov=3
!              (e-folding time = 1/ERRDYN days)
! NGROUP   : Number of simultaneous integrations for nevocov=5
! NCARLO   : Size of Monte Carlo sample for nevocov=6 or 7
! NLANCZ   : Number of Lanczos iterations for nevocov=7
! ERRMOD   : coefficient defining model error noise level
! ERRLARG  : Adimensional speed of model error growth at large scales
!              (e-folding time = 1/ERRLARG days)
! NCUTERR  : Cutoff wavenumber for small/large scale model error noise
! ERRSMAL  : Control exponent for small scale model error growth

! NSUCOV   : Configuration of covariance matrix initialization
!             0 : gaussian, uniform error
!             1 : gaussian, zonal error
!             2 : gaussian, user-specified grid point error field
!             3 : user-specified matrix
! RADINIT  : Initial radius a in correl.struct. exp(-r2/2a2) (meters)
! ERRSINI  : initial streamfunction error level for nsucov=0 (m2.s-1)
! ERRZNOR  : initial z500 northern error level for nsucov=1 (m)
! ERRZSOU  : initial z500 southern error level for nsucov=1 (m)
! ERRTROP  : limit of tropical latits for error reduction with nsucov=1 (deg)
! ERREQUA  : limit of equatorial latits for error reduc with nsucov=1 (deg)
! ERREDEQ  : coefficient of error reduction at the equator with nsucov=1
! NFITVAR  : number of variance-fitting iterations with nsucov=3 (1=no fit)

! NFRKAL   : frequency of interruptions,tsteps units (like NFRHIS in YOMCT0)
! NKALTS(100) : timesteps of interrupts (like NHISTS in YOMCT0)
!            with NKALTS(0) less than 100, inclusive
!            Beware no prediction cycle may last longer than NSTOP(YOMCT0)
!            To ensure space is available for the trajectory array.
!            Prediction cycle length may be zero to do several things
!            during one single interruption.

! NKALTY(100) : type of interruption :
!              0 : do nothing
!              1 : analysis according to NANALY
!             11 : write the covariance matrix on disk
!             12 : write the model state on disk
!             13 : write the standard error field on disk
!             14 : write the current trajectory on disk
!             21 : read the covariance matrix from disk
!             22 : read the model state from disk
!             24 : read the next trajectory from disk
!             31 : correlations sampling= write NCORREL fields
!             32 : correlations diagnostics according to NCORDIA
!             41 : predictability model = local covariance prediction
!             99 : debugging-oriented diagnostics and writeouts

! NANALY   : configuration of the analysis :
!              0 : no analysis
!              1 : Full Kalman Filter updating
!              2 : Simplified OI analysis
!              3 : Just write a small obs file
!              4 : covariance update using precomputed gain
! NLTRA    : work array dimension for covariance analysis
! LVERBAN  : switch for verbose analysis
! LCPROB   : switch to precompute obs operators

! NCORREL  : number of correlation fields (less than 100, inclusive)
! ALACORR  : latitudes of correlations (degrees, positive northwards)
! ALOCORR  : longitude of correlations (degrees, positive eastwards)

! NCORDIA  : configuration of the global correlation diagnostics :
!              0 : nothing
!              1 : influence radius according to THRESCO
!              2 : anisotropy (oblateness+preferred direction)
!              3 : number of connex components according to THRESCO
!              4 : global correlation composits (min,mean,max,stdev)
!              5 : inf.rad.+anis.
!              6 : inf.rad.+anis.+conn.comp
!              7 : inf.rad.+anis.+conn.comp+global composits
!              8 : composits on observation locations
! THRESCO  : threshold for influence radius definition

! NSTOPKF  : Total number of timesteps of the Kalman Filter
! LANOI,LOICR,LOICO,LOIER,LOIGA,LOIOB,LOIMO : debugging switches
! NKALTIM  : (internal) filter time
! NKALDT   : (internal) length of the prediction step
! NUMKF    : total number of kalman filter forecasts 

!------------------------------------------------------------------------
      INTEGER NSTOPKF 
      INTEGER NEVOCOV 
      INTEGER NSUCOV 
      INTEGER NANALY 
      INTEGER NCORREL 
      INTEGER NCORDIA 
      INTEGER NUMKF 
      REAL ERRDYN 
      REAL ERRMOD 
      REAL ERRLARG 
      REAL ERRSMAL 
      REAL RADINIT 
      REAL ERRSINI 
      REAL ERRZNOR 
      REAL ERRZSOU 
      REAL ERRTROP 
      REAL ERREQUA 
      REAL ERREDEQ 
      INTEGER NCUTERR 
      INTEGER NGROUP 
      INTEGER NFITVAR 
      INTEGER NCARLO 
      INTEGER NLANCZ 
      INTEGER NFRKAL 
      INTEGER NKALTS(0:100) 
      INTEGER NKALTY(0:100) 
      LOGICAL LVERBAN 
      LOGICAL LCPROB 
      LOGICAL LANOI 
      LOGICAL LOICR 
      LOGICAL LOICO 
      LOGICAL LOIER 
      LOGICAL LOIGA 
      LOGICAL LOIOB 
      LOGICAL LOIMO 
      LOGICAL LEXPJB
      LOGICAL LVORCOV
      LOGICAL LWRHESS
      LOGICAL LNHEMIS
      REAL ALACORR(100) 
      REAL ALOCORR(100) 
      REAL THRESCO 

      INTEGER NKALTIM 
      INTEGER NKALDT 
      INTEGER NLTRA 
!------------------------------------------------------------------------
      END MODULE YOMKAL
