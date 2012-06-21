MODULE YOMWAVELET

!     ------------------------------------------------------------------

!*     Wavelet transform

!         LJBWAVELET        =  Global switch to turn on wavelet Jb
!         N_WAVELET_CUTOFFS =  Largest wavenumber for each scale
!         N_WAVELET_SCALES  =  Number of scales in the wavelet transform
!         WAVELET_FILTER    =  Lowpass filter coefficients

!         MSCALE            =  Internal - used to communicate between
!                              JGCOR and JBVCORG

!         VCORVO         =  vertical correlations for vorticity
!         VCORTPS        =  vertical correlations for unbalanced (T,ps)
!         VCORD          =  vertical correlations for divergence
!         VCORQ          =  vertical correlations for Q
!         VCORO3         =  vertical correlations for ozone

!         LJBWSTATS      =  .T. => calculate and output covariance
!                           matrices, rather than reading them. 
!         LJBWFDMEM      =  .T. => read forecast differences once and store
!                           in memory. .F. => reduce memory at the expense
!                           of more I/O.
!         CINFCDF        =  file name for input forecast differences
!         CINREF         =  file name for reference state. (The reference
!                           state defines the Jb vertical coordinate when
!                            L_JBVCOORD==.true. .)
!         N_FCDIFFS      =  number of forecast differences used to
!                           calculate the covariances.
!         N_DIFFS_PER_REF = number of forecast differences for each reference
!                           state (when L_JBVCOORD==.true.).

!      WAVELET_VCOR_STRUCT        = derived type for correlation matrices
!      ---------"---------%NLATSG = number of latitudes (all processors)
!      ---------"---------%NLATS  = number of latitudes (this processor)
!      ---------"---------%NLONSG = longitudes for each row (all PEs)
!      ---------"---------%NLONS  = longitudes for each row (this PE)
!      ---------"---------%NPTOTG = number of horizontal points (all PEs)
!      ---------"---------%NPTOT  = number of horizontal points (this PE)
!      ---------"---------%NLEVS  = first dimension of a matrix
!      ---------"---------%LON0G  = first longitude of each row (all PEs)
!      ---------"---------%LON0   = first longitude of each row (this PE)
!      ---------"---------%DLON   = longitudinal gridpacing each row (this PE)
!      ---------"---------%LATSG  = latitudes of rows (all processors)
!      ---------"---------%LATS   = latitudes of rows (this processor)
!      ---------"---------%NPELIST= processor responsible for writing each
!                                   matrix.
!      ---------"---------%INDEXG2L = converts global matrix number to
!                                     local matrix number
!      ---------"---------%MATS   = square roots of correlation matrices
!      ---------"---------%MATINVS  = inverse square roots of matrices
!      ---------"---------%NSAMPS  = sample size for covariance calc'n
!      ---------"---------%SAMPAV  = sample mean for covariance calc'n
!      ---------"---------%EVALS   = eigenvalues of the covariance matrices

!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

LOGICAL LJBWAVELET, LJBWSTATS, LJBWFDMEM
INTEGER_M :: N_WAVELET_SCALES,MSCALE, N_WAVELET_CUTOFFS(100), &
           & N_FCDIFFS, N_DIFFS_PER_REF
REAL_B, ALLOCATABLE :: WAVELET_FILTERS(:,:)

CHARACTER*16 CINFCDF, CINREF

TYPE WAVELET_VCOR_STRUCT
INTEGER_M                            :: NLATSG, NLATS, NPTOTG, NPTOT, NLEVS
INTEGER_M, POINTER, DIMENSION(:)     :: NLONSG, NLONS, NSAMPS, NPELIST, &
                                      & INDEXG2L
REAL_B,    POINTER, DIMENSION(:)     :: LON0G,  LON0,  DLON,   LATSG,  LATS
REAL_B,    POINTER, DIMENSION(:,:)   :: SAMPAV, EVALS
REAL_B,    POINTER, DIMENSION(:,:,:) :: MATS,  MATINVS
END TYPE WAVELET_VCOR_STRUCT

TYPE (WAVELET_VCOR_STRUCT), ALLOCATABLE, DIMENSION(:) :: VCORVO,&
                                                         &VCORTPS,&
                                                         &VCORD,&
                                                         &VCORQ,&
                                                         &VCORO3

END MODULE YOMWAVELET
