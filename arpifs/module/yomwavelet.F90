MODULE YOMWAVELET

!     ------------------------------------------------------------------

!*     Wavelet transform

!         LJBWAVELET        =  Global switch to turn on wavelet Jb
!         N_WAVELET_CUTOFFS =  Largest wavenumber for each scale
!         N_WAVELET_SCALES  =  Number of scales in the wavelet transform
!         WAVELET_FILTER    =  Lowpass filter coefficients
!         NMAX_RESOL        =  Maximum number of spectral resoutions for
!                              which spherical transforms are required
!                              (Set in namelist NAMTRANS.)
!         NSMIN_WAVELET     =  Minimum spherical transform resolution
!                              (The transform package insists on having
!                               more wavenumbers than processors.)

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
!      ---------"---------%NLON_OFFSET offset to this PE's zeroth longitude
!      ---------"---------%NLAT_OFFSET = offset to this PE's zeroth latitude
!      ---------"---------%LON0G  = first longitude of each row (all PEs)
!      ---------"---------%DLON   = longitudinal gridpacing each row (this PE)
!      ---------"---------%LATSG  = latitudes of rows (all processors)
!      ---------"---------%LPELIST= flags showing which PEs update which
!                                   matrices
!      ---------"---------%MASTERPE = master PE for each matrix.
!      ---------"---------%INDEXG2L = converts global matrix number to
!                                     local matrix number
!      ---------"---------%MATS   = square roots of correlation matrices
!      ---------"---------%MATINVS  = inverse square roots of matrices
!      ---------"---------%NSAMPS  = sample size for covariance calc'n
!      ---------"---------%SAMPAV  = sample mean for covariance calc'n
!      ---------"---------%EVALS   = eigenvalues of the covariance matrices

!      WAVELET_GRID_STRUCT        = derived type for grid definitions
!      ---------"---------%NDGLG       = Number of Gaussian latitudes
!      ---------"---------%NLOENG      = Number of points in each row
!      ---------"---------%NRESOL_ID   = Resolution id for transform package
!      ---------"---------%NGPTOT      = Number of gridpoints on this PE
!      ---------"---------%NGPTOTG     = Global number of gridpoints
!      ---------"---------%NGPTOTMX    = max(NGPTOT) over all PEs
!      ---------"---------%NSMAX       = Spectral truncation
!      ---------"---------%NSPEC2      = Number of spectral coeffs on this PE
!      ---------"---------%GELAM       = Longitudes of gridpoints on this PE
!      ---------"---------%GELAT       = Latitudes  of gridpoints on this PE
!      ---------"---------%NSTA        = KSTA      array returned by TRANS_INQ
!      ---------"---------%NONL        = KONL      array returned by TRANS_INQ
!      ---------"---------%NPTRFRSTLAT = KPTRFRSTLAT returned by TRANS_INQ
!      ---------"---------%NFRSTLAT    = KFRSTLAT  array returned by TRANS_INQ
!      ---------"---------%NLSTLAT     = KLSTLAT   array returned by TRANS_INQ
!      ---------"---------%NPTRFLOFF   = KPTRFLOFF array returned by TRANS_INQ
!      ---------"---------%NUMP        = KUMP      Number of m's on this PE
!      ---------"---------%MYMS        = MYMS      List of m's on this PE
!      ---------"---------%NASM0       = KASM0     array returned by TRANS_INQ

!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

LOGICAL LJBWAVELET, LJBWSTATS, LJBWFDMEM
INTEGER_M :: N_WAVELET_SCALES, N_FCDIFFS, N_DIFFS_PER_REF, &
      &      NMAX_RESOL, NSMIN_WAVELET
INTEGER_M, ALLOCATABLE :: N_WAVELET_CUTOFFS(:)
REAL_B, ALLOCATABLE :: WAVELET_FILTERS(:,:)

CHARACTER*16 CINFCDF, CINREF

TYPE WAVELET_VCOR_STRUCT
  INTEGER_M                            :: NLATSG, NLATS, NPTOTG, NPTOT, &
                                        & NLEVS, NLAT_OFFSET
  INTEGER_M, POINTER, DIMENSION(:)     :: NLONSG, NLONS, NSAMPS, INDEXG2L, &
                                        & MASTERPE, NLON_OFFSET
  LOGICAL,   POINTER, DIMENSION(:,:)   :: LPELIST
  REAL_B,    POINTER, DIMENSION(:)     :: LON0G,  DLON,   LATSG
  REAL_B,    POINTER, DIMENSION(:,:)   :: SAMPAV, EVALS
  REAL_B,    POINTER, DIMENSION(:,:,:) :: MATS,  MATINVS
END TYPE WAVELET_VCOR_STRUCT

TYPE (WAVELET_VCOR_STRUCT), ALLOCATABLE, DIMENSION(:) :: VCORVO,&
                                                         &VCORTPS,&
                                                         &VCORD,&
                                                         &VCORQ,&
                                                         &VCORO3

TYPE WAVELET_GRID_STRUCT
  INTEGER_M                            :: NDGLG, NRESOL_ID, NGPTOT, NGPTOTG, &
                                        & NGPTOTMX, NSPEC2, NSMAX, &
                                        & NPTRFLOFF, NUMP
  INTEGER_M, POINTER, DIMENSION(:)     :: NLOENG, NPTRFRSTLAT, NFRSTLAT, &
                                        & NLSTLAT, MYMS, NASM0
  INTEGER_M, POINTER, DIMENSION(:,:)   :: NSTA, NONL
  REAL_B,    POINTER, DIMENSION(:)     :: GELAM, GELAT
END TYPE WAVELET_GRID_STRUCT

TYPE (WAVELET_GRID_STRUCT), ALLOCATABLE, DIMENSION(:) :: GRID_DEFINITION


END MODULE YOMWAVELET
