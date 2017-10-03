MODULE YOMFESTAT

! Various parameters used in festat :

! NPROC  : total number of MPI tasks
! NPRTRK : number of MPI tasks for k* distribution
! NPRTRW : number of MPI tasks for spectral coefficients distribution
! NPRTRC : number of MPI tasks for members distribution
! NIOPRK : number of MPI tasks for I/Os inside a k* set
! MYSETK : MPL sub-rank of the current k* set
! MYSETW : MPL sub-rank of the current Waves set
! MYSETC : MPL sub-rank of the current file cases set
! NGSETK : MPL sub-rank of each global k* wave
! NIOSETK: MPL sub-rank in the k* distribution of the task responsible for I/Os
!          for each k* task
! NGSETC : MPL sub-rank of each global member
! MSETW  : MPL sub-rank of each global m wave
! MYKSTAR: global value of each local k*
! MYCASE : global value of each local member
! MYCLOC : local value of a global member
! MYSG   : global value of the local sp coeff
! MYKTASKIO : MPL sub-ranks in the k* distribution of the local tasks of a set (1 I/O + associated)
! MASTERK: MPL sub-rank mastering the k* distribution 
! MASTERW: MPL sub-rank mastering the spectral coefficient distribution
! MASTERC: MPL sub-rank mastering the members distribution
! MYPROC : MPL rank of the current task
! NKMP   : local number of k* waves
! NIOKMP : number of k* tasks in the local set of (1 I/O + associated) tasks
! NCMP   : local number of members
! MPE    : MPL rank for each triplet (W,K,C)
! NCPL4M : number of real coefficient for m given LAM
! NASM0  : Address in a spectral array of (m, n=m) global model
! NNMAX  : maximum number of spectral coefficient for a given m
! NCMP_INMEM : local number of members in memory per members task
! NSP2KDIS : local number of sp coefficients in the k* sets
! NSP2KOFF : offset of  k* sets in the local spectrum
! NSPEC2   : local number of sp coefficients (distributed spectrum)
! NSPEC2K  : local number of sp coefficients in the current k* set
! MYFRSTSPC : Address of the first local sp coeff in the global spectrum
! MYLASTSPC : Address of the last  local sp coeff in the global spectrum
! NPROMA  : length of segmentation for the sp coefficients in a k* set

! NGPTOTG: global number of gridpoints
! NSPEC2G: global number of spectral coefficients
! NVALUE : local n value
! NVALUEG: global n value
! MVALUE : local m value
! MVALUEG: global m value

! NULOUT: output logical unit number
! NULERR: error logical unit number
! NPRINTLEV : verbosity

! NCASES       : total number of cases
! NCASES_INMEM : number of cases stored in memory
! NFRGRP       : canonical group size
! NGRPTS(0)    : number of groups
! NGRPTS(i)    : number of members for each group
! JPGROUPS     : maximum number of groups
! if NFRGRP <= 0 then NFRGRP is set to NCASES
! if NGRPTS is used (ie its content is not zeros) then NFRGRP is not used.

! RPI   : Pi
! GZINK1 : normalization coefficient (global variable) used in regpdiv
! GZINK0 : normalization coefficient (global variable) used in other routine than regpdiv
! GMF    : ?
! RKSTAR : Total wave number (local variable)
! RLBKSTAR : Lower bound RKSTAR
! RUBKSTAR : Upper bound RKSTAR
! WT       : weight (= real(NCASES))
! RWT      : Reverse of weight (= 1/NCASES)
! OUTBAL   : filename for
! OUTCVT   : filename for
! OUTCVU   : filename for

! NFLEV    : number of vertical levels
! VALH     : *A* values on the half vertical levels
! VBH      : *B* values on the half vertical levels
! NSMAX    : truncation (m for global, n for LAM)
! NMSMAX   : truncation (m for LAM)

! Parameters of the associated grid for LAM :
! NDGL     : num ber of latitude C+I+E
! NDLON    : number of longitude C+I+E
! NDGUX    : number of latitude C+I
! NDLUX    : number of longitude C+I
! ELON1    : longitude of SW corner
! ELAT1    : latitude of SW corner
! ELON2    : longitude of NE corner
! ELAT2    : latitude of NE corner
! ELON0    : longitude of reference projection point
! ELAT0    : latitude of reference projection point
! ELONC    : longitude of center point
! ELATC    : latitude of center point
! EDELX    : mesh size, x direction
! EDELY    : mesh size, y direction

! LMODDIV  : .TRUE. to solve linear regression problem div=f(Pb) on denormalized spectral covariances
! LMODDT   : .TRUE. to solve linear regression problem (T,ps)=f(Pb,divu) on denormalized spectral covariances
! LMODDTQ  : .TRUE. to solve linear regression problem (q)=f(Pb,divu,Tpsu) on denormalized spectral covariances
! LMODNORM : .TRUE. to normalize the contribution of each kstar after the reductions
!            The keys LMODDIV, LMODDT, LMODDTQ and LMODNORM should improve the accuracy of the results
!            as the number of members increases. Impact on performance should be very slightly better.
! LMODBIAS : .TRUE. to normalize the bias fields after the reductions.
!            Improves both the accuracy and the performance.
! LBWRFIX : bitwise reproducibility workaround against memory mis-alignment in certain BLAS libraries
! LTRANS2 : .TRUE. to compute Vor,Div then make the differences
!           .FALSE. to comute the differences of U,V then compute the resulting
!           Vor,Div. This methods is cheaper because it needs less spectral transforms.

! LUVBAL : for now, used only to activate the reading of mean wind (LAM model)
! LSTABAL : to compute balance statistics
! LANAFBAL : to compute analytic f-plane horizontal balance for Vorticity
! LOZONE   : .TRUE. to process O3 covariances
! LOZBAL   : .TRUE. to put O3 covariances in the balance
! LELAM    : .True. for LAM model
! LNETCDF_IO : .True. if output in netcdf for bal/cv files

! NSTART : starting date
! NHOUR  : starting time
! CNAME  : file names without member stamp

! NGRIBFILE : whether the input files are GRIB or FA (mixture not possible)

! RLAPDI : laplacian direct
! GM     : map factor

! RMAXTIME : maximum time increment between two consecutive files (in seconds)

! LSPNORMS : .TRUE. to print spectral norms of fields differences
! LBIASCOR : .TRUE. to apply bias correction (useless if palin FA files in input)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
SAVE

INTEGER(KIND=JPIM), PARAMETER :: JPGROUPS=8760
INTEGER(KIND=JPIM) :: NFRGRP
INTEGER(KIND=JPIM) :: NGRPTS(0:JPGROUPS)
INTEGER(KIND=JPIM) :: NGRIBFILE
INTEGER(KIND=JPIM) :: NFLEV
INTEGER(KIND=JPIM) :: NSMAX
INTEGER(KIND=JPIM) :: NMSMAX
INTEGER(KIND=JPIM) :: NDGL
INTEGER(KIND=JPIM) :: NDLON
INTEGER(KIND=JPIM) :: NDGUX
INTEGER(KIND=JPIM) :: NDLUX
INTEGER(KIND=JPIM) :: NPROC
INTEGER(KIND=JPIM) :: NPRTRW
INTEGER(KIND=JPIM) :: NPRTRC
INTEGER(KIND=JPIM) :: NIOPRK
INTEGER(KIND=JPIM) :: MYPROC
INTEGER(KIND=JPIM) :: MYSETW
INTEGER(KIND=JPIM) :: MYSETC
INTEGER(KIND=JPIM) :: NSPEC2G
INTEGER(KIND=JPIM) :: NGPTOTG
INTEGER(KIND=JPIM) :: MASTERW
INTEGER(KIND=JPIM) :: MASTERK
INTEGER(KIND=JPIM) :: MASTERC
INTEGER(KIND=JPIM) :: NKMP
INTEGER(KIND=JPIM) :: NIOKMP
INTEGER(KIND=JPIM) :: NCMP
INTEGER(KIND=JPIM) :: NCMP_INMEM
INTEGER(KIND=JPIM) :: NPRTRK
INTEGER(KIND=JPIM) :: MYSETK
INTEGER(KIND=JPIM) :: NNMAX
INTEGER(KIND=JPIM) :: NSPEC2
INTEGER(KIND=JPIM) :: NSPEC2K
INTEGER(KIND=JPIM) :: MYFRSTSPC
INTEGER(KIND=JPIM) :: MYLASTSPC
INTEGER(KIND=JPIM) :: NPROMA
INTEGER(KIND=JPIM) :: NULOUT
INTEGER(KIND=JPIM) :: NULERR
INTEGER(KIND=JPIM) :: NPRINTLEV
INTEGER(KIND=JPIM) :: NCASES
INTEGER(KIND=JPIM) :: NCASES_INMEM
INTEGER(KIND=JPIM) :: NSTART
INTEGER(KIND=JPIM) :: NHOUR
INTEGER(KIND=JPIM) :: NHTYP
INTEGER(KIND=JPIM) :: NSTTYP
INTEGER(KIND=JPIM) :: NQUAD
INTEGER(KIND=JPIM), ALLOCATABLE :: NLIM(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NLOEN(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NMEN(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NVALUE(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NVALUEG(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MVALUE(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MVALUEG(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MSETW(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MYSG(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MYKSTAR(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MYKTASKIO(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MYCASE(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MYCLOC(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MPE(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NGSETK(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NIOSETK(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NGSETC(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NASM0(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NCPL4M(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NSP2KDIS(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NSP2KOFF(:)

REAL   (KIND=JPRB) :: ELON1
REAL   (KIND=JPRB) :: ELAT1
REAL   (KIND=JPRB) :: ELON2
REAL   (KIND=JPRB) :: ELAT2
REAL   (KIND=JPRB) :: ELON0
REAL   (KIND=JPRB) :: ELAT0
REAL   (KIND=JPRB) :: ELONC
REAL   (KIND=JPRB) :: ELATC
REAL   (KIND=JPRB) :: EDELX
REAL   (KIND=JPRB) :: EDELY
REAL   (KIND=JPRB) :: RPI
REAL   (KIND=JPRB) :: WT
REAL   (KIND=JPRB) :: RWT
REAL   (KIND=JPRB) :: RLOCEN
REAL   (KIND=JPRB) :: RMUCEN
REAL   (KIND=JPRB) :: RSTRET
REAL   (KIND=JPRB) :: VP00
REAL   (KIND=JPRB) :: RMAXTIME
REAL   (KIND=JPRB), ALLOCATABLE :: GZINK1(:)
REAL   (KIND=JPRB), ALLOCATABLE :: GZINK0(:)
REAL   (KIND=JPRB), ALLOCATABLE :: GMF(:)
REAL   (KIND=JPRB), ALLOCATABLE :: RKSTAR(:)
REAL   (KIND=JPRB), ALLOCATABLE :: RLBKSTAR(:)
REAL   (KIND=JPRB), ALLOCATABLE :: RUBKSTAR(:)
REAL   (KIND=JPRB), ALLOCATABLE :: VALH(:)
REAL   (KIND=JPRB), ALLOCATABLE :: VBH(:)
REAL   (KIND=JPRB), ALLOCATABLE :: RLAPDI(:)
REAL   (KIND=JPRB), ALLOCATABLE :: GM(:)
REAL   (KIND=JPRB), ALLOCATABLE :: GEMU(:)

LOGICAL :: LMODDIV
LOGICAL :: LMODDT
LOGICAL :: LMODDTQ
LOGICAL :: LMODBIAS
LOGICAL :: LMODNORM
LOGICAL :: LBWRFIX
LOGICAL :: LTRANS2
LOGICAL :: LUVBAL
LOGICAL :: LSTABAL
LOGICAL :: LANAFBAL
LOGICAL :: LELAM
LOGICAL :: LOZONE
LOGICAL :: LOZBAL
LOGICAL :: LSPNORMS
LOGICAL :: LNETCDF_IO
LOGICAL :: LBIASCOR

CHARACTER(LEN=40) :: OUTBAL
CHARACTER(LEN=40) :: OUTCVT
CHARACTER(LEN=40) :: OUTCVU
CHARACTER(LEN=256) :: CNAME

END MODULE YOMFESTAT


