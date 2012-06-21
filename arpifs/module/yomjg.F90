MODULE YOMJG

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*
!      /YOMJG/ - Jb RELEVANT PARAMETERS

!     BILL HECKLEY     *ECMWF*

!     --------- definition of Jb through namelist NAMJG --------------------

!     LCFCE  : .T. ===> Use horizontally constant background errors   T= YES
!     LSPFCE : .T. ===> background error normalization in spectral space
!     L3DBGERR:.T. ===> Use 3d (nonseperable) variances of background error
!     LJBTEST  To activate the technical test of Jb components
!     REDNMC   Rate of standard deviation reduction from the NMC covariances
!     LFACHRO: Increase climate variance in tropics using ad hoc factor
!     LCLMSFCE: Use climatalogical variances in error growth model
!     LRDQERR: T=Read background error for Q from file. F=Calculate it.
!     NGEOBAL:   1 ===> (default) spectral balance on work sphere
!                2 ===> balance on geographical sphere using TRAGEO
!                3 ===> approx. balance on geographical sphere without TRAGEO
!     NGEOCOR:   1 ===> (default) homogeneous correlations on work sphere
!                2 ===> homogeneous correls on geographical sphere using SPDICO
!     NJBVERB  level of diagnostics printouts in Jb setups : (default is 1)
!              0=terse  1=normal  2=verbose
!     LJBENER  make Jb equal to a total energy scalar product
!     RAMENER  amount of energy vs. standard Jb (LJBENER option)
!     RSCENER  scaling of the total energy Jb (LJBENER option)
!     LCORCOSU enforce compactly supported correlations
!     LJGNRSGP normalize forecast gridpoint fields (q and o3) in spectral space
!     L_JBVCOORD:  .T. ===> correlations in "Jb vertical coordinates"
!     LJB_OMEGA_BALANCE: .T. => balance operator includes an omega equation
!     LJB_NONLINEAR_BALANCE: .T. => use the linearized nonlinear balance eqn.
!     LJB_NONLINEAR_CVHUM: .T. => use the nonlinearly normalized relative
!                                 humidity control variable
!                                 (linearized in the inner loops)
!     LJB_NONLINEAR_CVO3: .T. => use the nonlinearly normalized ozone
!                                 control variable
!                                 (linearized in the inner loops)
!     LJB_SPINDOWN: .T. => limit q-increments to reduce spindown
!     LJBBALBETA: .T. => use the beta-plane balance for Aladin Jb
!     NPSMAX: truncation of the bi-Fourier f for the beta-plane in Aladin Jb
!     TMEANUVER: Vertical profiles of std dev for Aladin mean wind components (U,V)

!     --------------------  Jb Internal arrays ------------------------

!     FGSCNM  : INVERSE HORIZONTAL PREDICTION ERROR CORRELATION MATRIX
!               IN SPECTRAL SPACE

!     SIBI    : INVERSE OF VERTICAL STRUCTURE MATRIX (B) - NEEDED FOR CVAR2...
!     FP2TPS  : P TO T,PS OPERATOR - NEEDED FOR CVAR2IN/AD

!     FCEMN   : Structure containing global mean profiles of bg errors
!         %PS : Global rms values of background errors (lnsp)
!         %PSU: Global rms values of background errors (unbalanced lnsp)
!         %VO : Global rms values of background errors (vorticity)
!         %U  : Global rms values of background errors (zonal wind component)
!         %Z  : Global rms values of background errors (height)
!         %Q  : Global rms values of background errors (specific humidity)
!         %T  : Global rms values of background errors (temperature)
!         %TU : Global rms values of background errors (unbalanced temperature)
!         %D  : Global rms values of background errors (divergence)
!         %O3 : Global rms values of background errors (ozone)
!     FCEIMN  : Global rms values of input background errors

!     FGEGVNS : MATRIX OF EIGENVALUES OF BALANCED PART (VORTICITY)
!     FGEDVNS : MATRIX OF EIGENVECTORS OF BALANCED PART (VORTICITY)
!     FGEGVNU : MATRIX OF EIGENVALUES OF UN-BALANCED MASS
!     FGEDVNU : MATRIX OF EIGENVECTORS OF UN-BALANCED MASS
!     FGEGVND : MATRIX OF EIGENVALUES OF DIVERGENCE
!     FGEDVND : MATRIX OF EIGENVECTORS OF DIVERGENCE
!     FGEGVNQ : MATRIX OF EIGENVALUES OF HUMIDITY
!     FGEDVNQ : MATRIX OF EIGENVECTORS OF HUMIDITY
!     FGEGVNO3: MATRIX OF EIGENVALUES OF UN-BALANCED OZONE
!     FGEDVNO3: MATRIX OF EIGENVECTORS OF UN-BALANCED OZONE

!     FGMWNE : MASS-WEIGHTED NORMALIZED FC ERRORS FROM OI

!     MAPMOCV(NGPTOT) : global mapping of the modification operators on grid.
!        On each point JJ the matrices to use are FMOCVx(:,:,:,MAPMOCV(JJ))

!     STPS(:,:,:),SDIV(:,:,:),SO3(:,:,:),BFACT1(:),BFACT2(:) : coefficients
!        of the generalized statistical balance operator (J. Derber)
!     SHUM(:,:,:),BFACT(:) - extension of new JB for ALADIN
!     SCORI_R(:),SCORI_I(:) : bi-Fourier f for JB in ALADIN

!     --------------- Jb internal variables ----------------------------

!     LSUBBG   .T. ===> CHAVAR subtracts background
!              .F. ===> CHAVAR assumes background already subtracted
!              This is an internal switch used to control the
!              operation of routines CVAR2, CVAR3, CVARBL, FLTRG and
!              their inverses and adjoints.

!     NOFCEF : Number of fields on forecast error file

!     EPSBALW,
!     EPSBALM: Relative weight given to Gravity mode terms compared to
!              Rossby in Jg cost function. For Mass and for Wind.

LOGICAL :: L3DBGERR
LOGICAL :: LCFCE
LOGICAL :: LSUBBG
LOGICAL :: LRDQERR
LOGICAL :: LJBTEST
LOGICAL :: LSPFCE
LOGICAL :: LJBENER
LOGICAL :: LFACHRO
LOGICAL :: LCLMSFCE
LOGICAL :: LCORCOSU
LOGICAL :: LJGNRSGP
LOGICAL :: L_JBVCOORD
LOGICAL :: LJB_OMEGA_BALANCE
LOGICAL :: LJB_NONLINEAR_BALANCE
LOGICAL :: LJB_NONLINEAR_CVHUM
LOGICAL :: LJB_NONLINEAR_CVO3
LOGICAL :: LJB_SPINDOWN
LOGICAL :: LJBBALBETA

INTEGER(KIND=JPIM) :: NGEOBAL
INTEGER(KIND=JPIM) :: NGEOCOR
INTEGER(KIND=JPIM) :: NJBVERB
INTEGER(KIND=JPIM) :: NPSMAX

REAL(KIND=JPRB) :: REDNMC
REAL(KIND=JPRB) :: RAMENER
REAL(KIND=JPRB) :: RSCENER

REAL(KIND=JPRB),ALLOCATABLE:: SIBI(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FP2TPS(:,:,:)

TYPE FGSCNM_STRUCT
REAL(KIND=JPRB), POINTER :: VOR(:,:)
REAL(KIND=JPRB), POINTER :: DIV(:,:)
REAL(KIND=JPRB), POINTER :: TU (:,:)
REAL(KIND=JPRB), POINTER :: Q  (:,:)
REAL(KIND=JPRB), POINTER :: O3 (:,:)
REAL(KIND=JPRB), POINTER :: PSU(:)
END TYPE FGSCNM_STRUCT
TYPE (FGSCNM_STRUCT) :: FGSCNM

REAL(KIND=JPRB),ALLOCATABLE:: FGEDVNS(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEGVNS(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEDVNU(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEGVNU(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEDVND(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEGVND(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEDVNQ(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEGVNQ(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEDVNO3(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: FGEGVNO3(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: EPSBALM(:)
REAL(KIND=JPRB),ALLOCATABLE:: EPSBALW(:)
REAL(KIND=JPRB),ALLOCATABLE:: TMEANUVER(:,:)

TYPE FCEMN_STRUCT
REAL(KIND=JPRB) :: PS
REAL(KIND=JPRB) :: PSU
REAL(KIND=JPRB), POINTER :: VO(:)
REAL(KIND=JPRB), POINTER :: U (:)
REAL(KIND=JPRB), POINTER :: Z (:)
REAL(KIND=JPRB), POINTER :: Q (:)
REAL(KIND=JPRB), POINTER :: T (:)
REAL(KIND=JPRB), POINTER :: TU(:)
REAL(KIND=JPRB), POINTER :: D (:)
REAL(KIND=JPRB), POINTER :: O3(:)
END TYPE FCEMN_STRUCT
TYPE (FCEMN_STRUCT) :: FCEMN

REAL(KIND=JPRB),ALLOCATABLE:: FCEIMN(:)
REAL(KIND=JPRB),ALLOCATABLE:: FGMWNE(:)
REAL(KIND=JPRB),ALLOCATABLE:: STPS(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SDIV(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SO3(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: BFACT1(:)
REAL(KIND=JPRB),ALLOCATABLE:: BFACT2(:)
REAL(KIND=JPRB),ALLOCATABLE:: SHUM(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: BFACT(:)
REAL(KIND=JPRB),ALLOCATABLE:: SCORI_R(:)
REAL(KIND=JPRB),ALLOCATABLE:: SCORI_I(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MAPMOCV(:)

INTEGER(KIND=JPIM) :: NOFCEF

!     ------------------------------------------------------------------

END MODULE YOMJG
