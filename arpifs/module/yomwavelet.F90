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
!                           matrices. (Note: if LJBWREAD is also .T.,
!                           then the input covariance matrices will be
!                           updated. )
!         LJBWREAD       =  .T. => read covariance matrices
!         LJBWFDMEM      =  .T. => read forecast differences once and store
!                           in memory. .F. => reduce memory at the expense
!                           of more I/O.
!         CINFCDF        =  file name for input forecast differences
!         N_FCDIFFS      =  number of forecast differences used to
!                           calculate the covariances.

!      WAVELET_VCOR_STRUCT       = derived type for correlation matrices
!      ---------"---------%NLATS = number of latitudes
!      ---------"---------%NPTOT = total number of horizontal points
!      ---------"---------%NLEVS = first dimension of a matrix
!      ---------"---------%LON0  = first longitude of each row
!      ---------"---------%LATS  = latitudes of rows
!      ---------"---------%MATS  = square roots of correlation matrices
!      ---------"---------%MATINVS  = inverse square roots of matrices
!      ---------"---------%NSAMPS  = sample size for covariance calc'n
!      ---------"---------%SAMPAV  = sample mean for covariance calc'n

!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

LOGICAL LJBWAVELET, LJBWSTATS, LJBWREAD, LJBWFDMEM
INTEGER_M :: N_WAVELET_SCALES,MSCALE,N_WAVELET_CUTOFFS(100),N_FCDIFFS
REAL_B, ALLOCATABLE :: WAVELET_FILTERS(:,:)

CHARACTER*16 CINFCDF

TYPE WAVELET_VCOR_STRUCT
INTEGER_M                            :: NLATS, NPTOT, NLEVS
INTEGER_M, POINTER, DIMENSION(:)     :: NLONS, NSAMPS
REAL_B,    POINTER, DIMENSION(:)     :: LON0,  LATS
REAL_B,    POINTER, DIMENSION(:,:)   :: SAMPAV
REAL_B,    POINTER, DIMENSION(:,:,:) :: MATS,  MATINVS
END TYPE WAVELET_VCOR_STRUCT

TYPE (WAVELET_VCOR_STRUCT), ALLOCATABLE, DIMENSION(:) :: VCORVO,&
                                                         &VCORTPS,&
                                                         &VCORD,&
                                                         &VCORQ,&
                                                         &VCORO3

END MODULE YOMWAVELET
