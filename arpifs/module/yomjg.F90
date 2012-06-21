MODULE YOMJG


#include "tsmbkind.h"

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

!     --------------- Jb internal variables ----------------------------

!     LNOQ     .T. ===> Q variable will be transformed
!              .F. ===> Q variable will not be transformed
!              This is an internal switch used to control the
!              operation of routines CVAR2, CVAR2IN, CVARBL and adjoints
!     LSUBFG   .T. ===> CHAVAR subtracts first guess
!              .F. ===> CHAVAR assumes first guess already subtracted
!              This is an internal switch used to control the
!              operation of routines CVAR2, CVAR3, CVARBL, FLTRG and
!              their inverses and adjoints.

!     NOFCEF : Number of fields on forecast error file

!     EPSBALW,
!     EPSBALM: Relative weight given to Gravity mode terms compared to
!              Rossby in Jg cost function. For Mass and for Wind.


LOGICAL L3DBGERR
LOGICAL LCFCE
LOGICAL LNOQ
LOGICAL LSUBFG
LOGICAL LRDQERR
LOGICAL LJBTEST
LOGICAL LSPFCE
LOGICAL LJBENER
LOGICAL LFACHRO
LOGICAL LCLMSFCE
LOGICAL LCORCOSU
LOGICAL LJGNRSGP
LOGICAL L_JBVCOORD
LOGICAL LJB_OMEGA_BALANCE
LOGICAL LJB_NONLINEAR_BALANCE

INTEGER_M :: NGEOBAL
INTEGER_M :: NGEOCOR
INTEGER_M :: NJBVERB

REAL_B :: REDNMC
REAL_B :: RAMENER
REAL_B :: RSCENER

REAL_B,ALLOCATABLE:: SIBI(:,:)
REAL_B,ALLOCATABLE:: FP2TPS(:,:,:)

TYPE FGSCNM_STRUCT
  REAL_B, POINTER :: VOR(:,:)
  REAL_B, POINTER :: DIV(:,:)
  REAL_B, POINTER :: TU (:,:)
  REAL_B, POINTER :: Q  (:,:)
  REAL_B, POINTER :: O3 (:,:)
  REAL_B, POINTER :: PSU(:)
END TYPE FGSCNM_STRUCT
TYPE (FGSCNM_STRUCT) :: FGSCNM

REAL_B,ALLOCATABLE:: FGEDVNS(:,:,:)
REAL_B,ALLOCATABLE:: FGEGVNS(:,:)
REAL_B,ALLOCATABLE:: FGEDVNU(:,:,:)
REAL_B,ALLOCATABLE:: FGEGVNU(:,:)
REAL_B,ALLOCATABLE:: FGEDVND(:,:,:)
REAL_B,ALLOCATABLE:: FGEGVND(:,:)
REAL_B,ALLOCATABLE:: FGEDVNQ(:,:,:)
REAL_B,ALLOCATABLE:: FGEGVNQ(:,:)
REAL_B,ALLOCATABLE:: FGEDVNO3(:,:,:)
REAL_B,ALLOCATABLE:: FGEGVNO3(:,:)
REAL_B,ALLOCATABLE:: EPSBALM(:)
REAL_B,ALLOCATABLE:: EPSBALW(:)

TYPE FCEMN_STRUCT
  REAL_B :: PS
  REAL_B :: PSU
  REAL_B, POINTER :: VO(:)
  REAL_B, POINTER :: U (:)
  REAL_B, POINTER :: Z (:)
  REAL_B, POINTER :: Q (:)
  REAL_B, POINTER :: T (:)
  REAL_B, POINTER :: TU(:)
  REAL_B, POINTER :: D (:)
  REAL_B, POINTER :: O3(:)
END TYPE FCEMN_STRUCT
TYPE (FCEMN_STRUCT) :: FCEMN

REAL_B,ALLOCATABLE:: FCEIMN(:)
REAL_B,ALLOCATABLE:: FGMWNE(:)
REAL_B,ALLOCATABLE:: STPS(:,:,:)
REAL_B,ALLOCATABLE:: SDIV(:,:,:)
REAL_B,ALLOCATABLE:: SO3(:,:,:)
REAL_B,ALLOCATABLE:: BFACT1(:)
REAL_B,ALLOCATABLE:: BFACT2(:)
REAL_B,ALLOCATABLE:: SHUM(:,:,:)
REAL_B,ALLOCATABLE:: BFACT(:)
INTEGER_M,ALLOCATABLE:: MAPMOCV(:)

INTEGER_M :: NOFCEF


!     ------------------------------------------------------------------

END MODULE YOMJG
