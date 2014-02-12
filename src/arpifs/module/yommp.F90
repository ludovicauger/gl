MODULE YOMMP

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------
!*    variables describing distributed memory parallelization

! ---------------------------------------

!  n_regions_ns:  number of regions (LEQ_REGIONS=T) or NPRGPNS (LEQ_REGIONS=F)
!  n_regions_ew:  maximum number of partitions for all regions
!  n_regions   :  number of partitions in each region
!  my_region_ns:  own processor set a (is in the range 1 to n_regions_ns)
!  my_region_ew:  own processor set b (is in the range 1 to n_regions_ew)
!  ngpset2pe   :  grid point space processor mapping array (n_regions_ns,n_regions_ew)

INTEGER(KIND=JPIM), POINTER :: NGPSET2PE(:,:) => NULL()
INTEGER(KIND=JPIM) :: N_REGIONS_NS
INTEGER(KIND=JPIM) :: N_REGIONS_EW
INTEGER(KIND=JPIM), POINTER :: N_REGIONS(:) => NULL()
INTEGER(KIND=JPIM) :: MY_REGION_NS
INTEGER(KIND=JPIM) :: MY_REGION_EW

! ----------------------------------------------------------------------

!*    common block describing the partitioning of data

!     Abbreviation DM-ARR stands for "DM distribution for arrival geometry"
!     Abbreviation DM-DEP stands for "DM distribution for departure geometry"

! ----------------------------------------------------

!  nprocm(0:ncmax) :  gives process which is responsible for Legendre
!             transforms, and spectral space calculations for a
!             certain wave number m
!  numprocfp(nfprgpg) : gives process which is responsible for FULL-POS
!             horizontal interpolation point. This is only used in
!             FULL-POS (DM-ARR).
!  numprocfp_dep(nfprgpg) : gives process which is responsible for FULL-POS
!             horizontal interpolation point. This is only used in
!             FULL-POS (DM-DEP).
!  numpp(n_regions_ns) : the number of wave numbers each a-set is responsible
!             for. As aspecial case NUMP = NUMPP(MYSETA).
!  nallms(0:max(nsmax,nmsmax)) :  wave numbers for all a-set concate-
!             nated together to give all wave numbers in a-set order.
!             Used when global spectral norms have to be gathered.
!  nptrms(n_regions_ns)  :  pointer to the first wave number of a given a-set
!             in nallms array.
!  mylats(1:ndgenl) if LMESSP else mylats(ndgsag:ndgeng) : mapping
!             between physical latitude number and local latitude number
!             in grid point space on this process. This is identical
!             for all processes within an a-set
!  nptrls(n_regions_ns) : pointer to first global latitude of each a-set
!             for which it performs the Fourier calculations
!  nptrlsf(n_regions_ns) : pointer to first global latitude of each a-set
!             for which it performs the Fourier calculations
!  nfrstlat(n_regions_ns) : first lat of each a-set in grid-point space
!  nfrstloff: offset for first lat of own a-set in grid-point space,
!             i.e. nfrstloff=nfrstlat(my_region_ns)-1
!  nlstlat(n_regions_ns) : last lat of each a-set in grid-point space
!  nptrfrstlat(n_regions_ns) : pointer to the first latitude of each a-set in
!             NSTA and NONL arrays
!  nptrlstlat(n_regions_ns) : pointer to the last latitude of each a-set in
!             NSTA and NONL arrays
!  nptrfloff    : offset for pointer to the first latitude of own a-set
!               NSTA and NONL arrays, i.e. nptrfrstlatf(my_region_ns)-1
!  nptrlat      : pointer to start of latitude in grid-point space
!  lsplitlat(ndglg) : true if latitude is split in grid point space
!              over two a-sets
!  myfrstactlat : first actual lat on this PE in grid-point space,
!                 it is nfrstlat(my_region_ns)
!  mylstactlat  : last actual lat on this PE in grid-point space,
!                 it is nlstlat(my_region_ns)
! ------------------------------------------------------------------
!  nptrsv(nprtrw+1) :  pointer to first spectral wave column to be
!             handled by each b-set. Used for semi-implicit calculations
!             and Jb vertical transforms, and only really if nprtrv>1.
!  nptrsvf(nprtrv+1) :  As nptrsv but for the case where full m-columns
!             have to be treated by one processor for the vertical
!             spectral calculations. This is the case if implicit
!             treatment of Coriolis terms is used and in other cases.
!  nptrmf(nprtrv+1)  :  Distribution of m-columns among b-sets used for
!             the full m-column cases where nptrsvf() is used.
!  nspstaf(0:nsmax) : pointer to where each m-column starts (used for
!             the full m-column cases where nptrsvf() is used.
!  numll(nprtrv+1) :  distribution of levels among b-sets for Legendre
!             transforms, FFT and horizontal diffusion.
!             To simplify coding numll(nprtrv+1) is defined to zero.
!  nptrll(nprtrv+1) :  defines the first level treated on each b-set
!             To simplify coding nptrll(nprtrv+1)=nptrll(nprtrv)
!  npsp    :  =1 if surface pressure is handled by this processor for
!             the Legendre Trasforms and FFT calculations. npsp is
!             the same for all processors within a b-set.
!  npsurf(nprtrv)  :  contains the npsp-values for each b-set
!  nbsetlev(nflevg) :  the b-set on which a level belongs. Please use
!              global indexing.
!  nbsetsp :  the b-set on which the surface pressure belongs.
!  mylevs(nflevl) :  mapping between local and global numbering for the
!             levels handled by this process.
!  nspec2v :  number of spectral columns treated by this process for
!             semi-implicit calculations and other vertical transforms
!  nspec2vf:  number of spectral columns treated by this process for
!             semi-implicit calculations for the full m-column cases.
!             See nptrsvf().
!  nspec2vddh: cf. nspec2v but for arrays only used in the DDH package
!  nspec2v_nh: cf. nspec2v but for arrays only used in the NH model
!  nspec2v_nhx: cf. nspec2v but for arrays only used in the NH model, linked with NHX.
!  nsta(ndgsag:ndgeng+n_regions_ns-1,n_regions_ew) :  Position of first grid column
!             for the latitudes on a processor. The information is
!             available for all processors. The b-sets are distinguished
!             by the last dimension of nsta(). The latitude band for
!             each a-set is addressed by nptrfrstlat(jaset),
!             nptrlstlat(jaset), and nptrfloff=nptrfrstlat(my_region_ns) on
!             this processors a-set. Each split latitude has two entries
!             in nsta(,:) which necessitates the rather complex
!             addressing of nsta(,:) and the overdimensioning of nsta by
!             n_regions_ns.
!  nonl(ndgsag:ndgeng+n_regions_ns-1,n_regions_ew)  :  number of grid columns for
!             the latitudes on a processor. Similar to nsta() in data
!             structure.
!             belong to it in fourier space. Available for all n_regions_ew
!             processors within this processors a-set.
!  nglobalindex : mapping of local grid points to global grid points
!               : used for debugging
!  nglobalat    : global latitude index (i.e. in NLOENG) for each local grid point
!  nglobalproc  : global data structure containing proc distribution
!                 an ngptotg array that maps owning proc
!  nlocalindex  : global data structure containing local index
!                 an ngptotg array that maps the local index into a
!                 ngptot array for the owning proc
! ------------------------------------------------------------------

INTEGER(KIND=JPIM), POINTER :: NUMPP(:)         => NULL()
INTEGER(KIND=JPIM), POINTER :: NPROCM(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NUMPROCFP(:)     => NULL()
INTEGER(KIND=JPIM), POINTER :: NUMPROCFP_DEP(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRMS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NALLMS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRSV(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRSVF(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRMF(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NSPSTAF(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NUMLL(:)         => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLL(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: MYLEVS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPSURF(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NSTA(:,:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NONL(:,:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRFRSTLAT(:)   => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLSTLAT(:)    => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLAT(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NFRSTLAT(:)      => NULL()
INTEGER(KIND=JPIM), POINTER :: NLSTLAT(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NBSETLEV(:)      => NULL()
INTEGER(KIND=JPIM), POINTER :: NGLOBALINDEX(:)  => NULL()
INTEGER(KIND=JPIM), POINTER :: NGLOBALAT(:)     => NULL()
INTEGER(KIND=JPIM), POINTER :: NGLOBALPROC(:)   => NULL()
INTEGER(KIND=JPIM), POINTER :: NLOCALINDEX(:)   => NULL()

LOGICAL, POINTER :: LSPLITLAT(:)                => NULL()

INTEGER(KIND=JPIM), POINTER :: MYLATS(:)        => NULL()

INTEGER(KIND=JPIM) :: NPSP
INTEGER(KIND=JPIM) :: NSPEC2V
INTEGER(KIND=JPIM) :: NSPEC2VF
INTEGER(KIND=JPIM) :: NSPEC2VDDH
INTEGER(KIND=JPIM) :: NSPEC2V_NH
INTEGER(KIND=JPIM) :: NSPEC2V_NHX
INTEGER(KIND=JPIM) :: NBSETSP
INTEGER(KIND=JPIM) :: NFRSTLOFF
INTEGER(KIND=JPIM) :: MYFRSTACTLAT
INTEGER(KIND=JPIM) :: MYLSTACTLAT
INTEGER(KIND=JPIM) :: NPTRFLOFF

!     ------------------------------------------------------------------

!*    Global view variables mainly used to handle reading and
!     writing of grib data

! NPOSSP    : Defines partitioning of global spectral fields among PEs
! NDIM0G    : Defines partitioning of global spectral fields among PEs 

INTEGER(KIND=JPIM), POINTER :: NPOSSP(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NDIM0G(:)        => NULL()

! ----------------------------------------------------------------------


TYPE :: TYPE_YOMMP
PRIVATE
INTEGER(KIND=JPIM), POINTER :: NGPSET2PE(:,:)   => NULL()
INTEGER(KIND=JPIM) :: N_REGIONS_NS
INTEGER(KIND=JPIM) :: N_REGIONS_EW
INTEGER(KIND=JPIM), POINTER :: N_REGIONS(:)     => NULL()
INTEGER(KIND=JPIM) :: MY_REGION_NS
INTEGER(KIND=JPIM) :: MY_REGION_EW

INTEGER(KIND=JPIM), POINTER :: NUMPP(:)         => NULL()
INTEGER(KIND=JPIM), POINTER :: NPROCM(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NUMPROCFP(:)     => NULL()
INTEGER(KIND=JPIM), POINTER :: NUMPROCFP_DEP(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRMS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NALLMS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRSV(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRSVF(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRMF(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NSPSTAF(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NUMLL(:)         => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLL(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: MYLEVS(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPSURF(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NSTA(:,:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NONL(:,:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRFRSTLAT(:)   => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLSTLAT(:)    => NULL()
INTEGER(KIND=JPIM), POINTER :: NPTRLAT(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NFRSTLAT(:)      => NULL()
INTEGER(KIND=JPIM), POINTER :: NLSTLAT(:)       => NULL()
INTEGER(KIND=JPIM), POINTER :: NBSETLEV(:)      => NULL()
INTEGER(KIND=JPIM), POINTER :: NGLOBALINDEX(:)  => NULL()
INTEGER(KIND=JPIM), POINTER :: NGLOBALAT(:)     => NULL()
INTEGER(KIND=JPIM), POINTER :: NGLOBALPROC(:)   => NULL()
INTEGER(KIND=JPIM), POINTER :: NLOCALINDEX(:)   => NULL()

LOGICAL, POINTER :: LSPLITLAT(:)                => NULL()

INTEGER(KIND=JPIM), POINTER :: MYLATS(:)        => NULL()

INTEGER(KIND=JPIM) :: NPSP
INTEGER(KIND=JPIM) :: NSPEC2V
INTEGER(KIND=JPIM) :: NSPEC2VF
INTEGER(KIND=JPIM) :: NSPEC2VDDH
INTEGER(KIND=JPIM) :: NSPEC2V_NH
INTEGER(KIND=JPIM) :: NSPEC2V_NHX
INTEGER(KIND=JPIM) :: NBSETSP
INTEGER(KIND=JPIM) :: NFRSTLOFF
INTEGER(KIND=JPIM) :: MYFRSTACTLAT
INTEGER(KIND=JPIM) :: MYLSTACTLAT
INTEGER(KIND=JPIM) :: NPTRFLOFF

INTEGER(KIND=JPIM), POINTER :: NPOSSP(:)        => NULL()
INTEGER(KIND=JPIM), POINTER :: NDIM0G(:)        => NULL()
END TYPE TYPE_YOMMP

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMMP(T)
  
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YOMMP), INTENT(IN) :: T

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
  IF (LHOOK) CALL DR_HOOK('YOMMP:SET_YOMMP',0,ZHOOK_HANDLE)

  NGPSET2PE     => T%NGPSET2PE
  N_REGIONS_NS   = T%N_REGIONS_NS
  N_REGIONS_EW   = T%N_REGIONS_EW
  N_REGIONS     => T%N_REGIONS
  MY_REGION_NS   = T%MY_REGION_NS
  MY_REGION_EW   = T%MY_REGION_EW

  NUMPP         => T%NUMPP
  NPROCM        => T%NPROCM
  NUMPROCFP     => T%NUMPROCFP
  NUMPROCFP_DEP => T%NUMPROCFP_DEP
  NPTRMS        => T%NPTRMS
  NALLMS        => T%NALLMS
  NPTRLS        => T%NPTRLS
  NPTRSV        => T%NPTRSV
  NPTRSVF       => T%NPTRSVF
  NPTRMF        => T%NPTRMF
  NSPSTAF       => T%NSPSTAF
  NUMLL         => T%NUMLL
  NPTRLL        => T%NPTRLL
  MYLEVS        => T%MYLEVS
  NPSURF        => T%NPSURF
  NSTA          => T%NSTA
  NONL          => T%NONL
  NPTRFRSTLAT   => T%NPTRFRSTLAT
  NPTRLSTLAT    => T%NPTRLSTLAT
  NPTRLAT       => T%NPTRLAT
  NFRSTLAT      => T%NFRSTLAT
  NLSTLAT       => T%NLSTLAT
  NBSETLEV      => T%NBSETLEV
  NGLOBALINDEX  => T%NGLOBALINDEX
  NGLOBALAT     => T%NGLOBALAT
  NGLOBALPROC   => T%NGLOBALPROC
  NLOCALINDEX   => T%NLOCALINDEX

  LSPLITLAT     => T%LSPLITLAT

  MYLATS        => T%MYLATS

  NPSP           = T%NPSP
  NSPEC2V        = T%NSPEC2V
  NSPEC2VF       = T%NSPEC2VF
  NSPEC2VDDH     = T%NSPEC2VDDH
  NSPEC2V_NH     = T%NSPEC2V_NH
  NSPEC2V_NHX    = T%NSPEC2V_NHX
  NBSETSP        = T%NBSETSP
  NFRSTLOFF      = T%NFRSTLOFF
  MYFRSTACTLAT   = T%MYFRSTACTLAT
  MYLSTACTLAT    = T%MYLSTACTLAT
  NPTRFLOFF      = T%NPTRFLOFF

  NPOSSP        => T%NPOSSP
  NDIM0G        => T%NDIM0G

  IF (LHOOK) CALL DR_HOOK('YOMMP:SET_YOMMP',1,ZHOOK_HANDLE)

END SUBROUTINE SET_YOMMP

!     ------------------------------------------------------------------

SUBROUTINE SAVE_YOMMP(T)
  
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YOMMP), INTENT(INOUT) :: T

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
  IF (LHOOK) CALL DR_HOOK('YOMMP:SAVE_YOMMP',0,ZHOOK_HANDLE)

  T%NGPSET2PE     => NGPSET2PE
  T%N_REGIONS_NS   = N_REGIONS_NS
  T%N_REGIONS_EW   = N_REGIONS_EW
  T%N_REGIONS     => N_REGIONS
  T%MY_REGION_NS   = MY_REGION_NS
  T%MY_REGION_EW   = MY_REGION_EW

  T%NUMPP         => NUMPP
  T%NPROCM        => NPROCM
  T%NUMPROCFP     => NUMPROCFP
  T%NUMPROCFP_DEP => NUMPROCFP_DEP
  T%NPTRMS        => NPTRMS
  T%NALLMS        => NALLMS
  T%NPTRLS        => NPTRLS
  T%NPTRSV        => NPTRSV
  T%NPTRSVF       => NPTRSVF
  T%NPTRMF        => NPTRMF
  T%NSPSTAF       => NSPSTAF
  T%NUMLL         => NUMLL
  T%NPTRLL        => NPTRLL
  T%MYLEVS        => MYLEVS
  T%NPSURF        => NPSURF
  T%NSTA          => NSTA
  T%NONL          => NONL
  T%NPTRFRSTLAT   => NPTRFRSTLAT
  T%NPTRLSTLAT    => NPTRLSTLAT
  T%NPTRLAT       => NPTRLAT
  T%NFRSTLAT      => NFRSTLAT
  T%NLSTLAT       => NLSTLAT
  T%NBSETLEV      => NBSETLEV
  T%NGLOBALINDEX  => NGLOBALINDEX
  T%NGLOBALAT     => NGLOBALAT
  T%NGLOBALPROC   => NGLOBALPROC
  T%NLOCALINDEX   => NLOCALINDEX

  T%LSPLITLAT     => LSPLITLAT

  T%MYLATS        => MYLATS

  T%NPSP           = NPSP
  T%NSPEC2V        = NSPEC2V
  T%NSPEC2VF       = NSPEC2VF
  T%NSPEC2VDDH     = NSPEC2VDDH
  T%NSPEC2V_NH     = NSPEC2V_NH
  T%NSPEC2V_NHX    = NSPEC2V_NHX
  T%NBSETSP        = NBSETSP
  T%NFRSTLOFF      = NFRSTLOFF
  T%MYFRSTACTLAT   = MYFRSTACTLAT
  T%MYLSTACTLAT    = MYLSTACTLAT
  T%NPTRFLOFF      = NPTRFLOFF

  T%NPOSSP        => NPOSSP
  T%NDIM0G        => NDIM0G

  IF (LHOOK) CALL DR_HOOK('YOMMP:SAVE_YOMMP',1,ZHOOK_HANDLE)

END SUBROUTINE SAVE_YOMMP

END MODULE YOMMP
