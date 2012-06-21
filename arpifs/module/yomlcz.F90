MODULE YOMLCZ


#include "tsmbkind.h"

USE YOM_DISTRIBUTED_VECTORS, ONLY : distributed_vector


IMPLICIT NONE

SAVE

!     -----------------------------------------------------------------
!*    ** *YOMLCZ* - CONTROL PARAMETERS FOR LANCZOS ALGORITHM
!     -----------------------------------------------------------------

TYPE (DISTRIBUTED_VECTOR) :: VAZX0, VAZG0
REAL_B,ALLOCATABLE:: RLANBUF(:,:)
REAL_B,ALLOCATABLE:: GPFORCEU(:,:,:,:),GPFORCEV(:,:,:,:)
REAL_B,ALLOCATABLE:: GPFORCET(:,:,:,:),GPFORCEQ(:,:,:,:)
REAL_B,ALLOCATABLE:: GPFORCESP(:,:,:) ,RSPFORCE(:)
REAL_B,ALLOCATABLE:: GPFU(:,:),GPFV(:,:),GPFT(:,:),GPFQ(:,:)
CHARACTER CFLAN*128
INTEGER_M :: MEMBFGS
INTEGER_M :: NITERL
INTEGER_M :: NWEIGL
INTEGER_M :: NLANCOUNT
INTEGER_M :: NLANTYPE
INTEGER_M :: NLANNORM
INTEGER_M :: NEIGEVO
INTEGER_M :: NLEVMIN
INTEGER_M :: NLEVMAX
INTEGER_M :: NWTRMIN0
INTEGER_M :: NWTRMAX0
INTEGER_M :: NWTRMIN1
INTEGER_M :: NWTRMAX1
INTEGER_M :: NFLAN
INTEGER_M :: NBLLAN
INTEGER_M :: NEWNORMT0
INTEGER_M :: NINNER
INTEGER_M :: NJDSTOP
INTEGER_M :: NOPMSTOP
REAL_B :: GREDBFGS
REAL_B :: XKAPA
REAL_B :: ALAT1
REAL_B :: ALON1
REAL_B :: ALAT3
REAL_B :: ALON3
REAL_B :: COEQTERM
REAL_B :: COENEWQTERM
LOGICAL LANCZOS
LOGICAL LEVOLC
LOGICAL LSCALC
LOGICAL LOCNORM
LOGICAL LSPTRLC0
LOGICAL LSPTRLC1
LOGICAL LSELU
LOGICAL LSELV
LOGICAL LSELT
LOGICAL LSELQ
LOGICAL LSELSP
LOGICAL LNEWNORMT0
LOGICAL LJACDAV
LOGICAL LCHSYMEIG
LOGICAL LFORCE
LOGICAL LFORCEWR
!     ------------------------------------------------------------------

!*     Variables for eigensystem evaluation with Lanczos code

!      LANCZOS : .T. to compute the unstable perturbations, false to
!                 read them from an input file and compute the TL evolution
!      LJACDAV : .T. to compute unstable perturbations with 
!                     the Jacobi-Davidson code
!      LFORCE  : .T. to compute Forcing SVs: unstable perturbations for
!                     model tendencies
!      LEVOLC   : .T. to write the evolution of the basic state and
!                 of some eigenvectors (TL evol)
!      LSCALC   : .T. to write in the unit NULUSR3 the scalar product
!                 weight factors SCALP
!      LOCNORM   : .T. to localize the norm computation in gg space
!      LSPTRLC   : .T. to truncate the state vector in the spectral space
!                           0 = at initial time
!                           1 = at final time
!      LNEWNORMT0: .T. to re-define the norm at initial time t0
!      LCHSYMEIG:  .T. to check eigenvectors and the symmetry of the Hessian
!      NITERL    : maximum number of Lanczos/Jacobi-Davidson(outer) iterations
!      NINNER    : number of Jacobi-Davidson inner iterations
!      NJDSTOP   : value of NSTOP used for TL/AD integrations
!      NOPMSTOP  : value of NSTOP used in Hessian calculation
!      NWEIGL    : maximum number of wanted eigenvalues
!      NLANCOUNT : counter for the Lanczos iteration
!      XKAPA     : acceptable precision for the eigenvalues
!      COEQTERM  : multiplication coefficient in front of the q-term
!                  in the total energy norm scalar weights
!      NLANTYPE  : type of integration:
!                           1 = for TL and AD integration
!                           2 = for TL and AD with covariance matrix constraint
!                           3 = multiply by covariance matrix only
!      NLANNORM  : norm control: 1 = for Total Energy
!                                2 = for Kinetic Energy
!      ALAT1,ALON1,ALAT3,ALON3 : coordinate of the local area used for
!                                norm computation
!      NLEVMIN, NLEVMAX : min and max level for the local area norm comp
!      NEWNORMT0: control the re-definition of the norm at t0:
!             1 to re-define the norm at initial time to be total-energy
!             2                                             kin-energy
!             3                                             vor-2
!             4                                             psi-2
!             5                                             rot-kin-energy
!      COENEWQTERM:multiplication coefficient in front of the q-term
!                  in the total energy norm scalar weights
!      NWTRMIN, NWTRMAX : min and max total wavenumber of the spectral
!                 components not to be set to zero by the spectral truncation
!                           0 = at initial time
!                           1 = at final time
!      LSELU  : .T. to select the U-wind in the local norm
!      LSELV  : .T. to select the V-wind in the local norm
!      LSELT  : .T. to select the temperature in the local norm
!      LSELQ  : .T. to select the humidity in the local norm
!      LSELSP : .T. to select the surface pressure in the local norm
!      CFLAN  : pathname for Lanczos workfile
!      NFLAN  : MIO reference number for Lanczos workfile
!      NBLLAN : buffer length for IO on  Lanczos workfile
!      RLANBUF: memory buffer used by Lanczos alg.
!      MEMBFGS: maximum number of (y,s) pairs used to form the BFGS
!               preconditioner
!      GREDBFGS:required reduction in gradient norm for PCGBFGS
!      VAZX0  : Control variable at reference point (used in OPM).
!      VAZG0  : Gradient at reference point (used in OPM).

END MODULE YOMLCZ
