MODULE YOMDIM


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays

! === COLLOCATION GRID OF THE DYNAMICS ===

! NDGL   : number of rows of latitudes
! NDGLG  : Global version of NDGL (identical to NDGL) to be removed !
! NDGLL  : number of rows of latitudes for which this process is
!          performing Fourier Space calculations
! NDGLLF : Should be the same as NDGLL - so not needed !
! NDGNH  : number of rows in the northern hemisphere
! NDGSUR : number of additional rows at each pole for semi-lagrangian
!          job or calculation of observation equivalents
! NDGSA  = -NDGSUR+1
! NDGSAG = Global version of NDGSA (to be removed !)
! NDGSAL = Local version of NDGSA (NDGSA in SM version, 1 in DM 
!          version)
! NDGSAH = NDGSA (in SM version), 1-NSLWIDE (in DM version)
! NDGSAFPH=NDGSA (in SM version), 1-NFPWIDE (in DM version)
! NDGEN  = NDGL+NDGSUR
! NDGENG = Global version of NDGEN (to be removed !)
! NDGENL = Number of latitude rows for which this process has grid
!          point calculations to perform (it is NDGEN in SM version)
! NDGENH = NDGEN (in SM version), NDGENL+NSLWIDE (in DM version)
! NDGENFPH=NDGEN (in SM version), NDGENL+NFPWIDE (in DM version)
! NDGUN  : first row of the area of interest in Aladin
!        = NDGSA in the global model
! NDGUX  : last  row of the area of interest in Aladin
!        = NDGEN in the global model
! NDGUNG : Global version of NDGUN (to be removed !)
! NDGUXG : Global version of NDGUX (to be removed !)
! NDGUNL : local first row in C+I zone in distributed memory Aladin
! NDGUXL : local last row in C+I zone in distributed memory Aladin

! NDLON  : length of a row of latitude near equator
! NDSUR1 : over dimensioning of NDLON for technical reasons (at least 2)
! NDLSUR = NDLON+NDSUR1
! NDLSM  = NDLSUR-1
! NDLUN  : first meridian of the area of interest in Aladin
!        = 1 in the global model
! NDLUX  : last  meridian of the area of interest in Aladin
!        = NDLON in the global model
! NDLUNG : Global version of NDLUN (to be removed !)
! NDLUXG : Global version of NDLUX (to be removed !)
! NDLUNL : local first meridian in C+I zone in distributed memory Aladin
! NDLUXL : local last meridian in C+I zone in distributed memory Aladin
! NPROMA : working dimension for grid-point computations
! NPROMAG: working dimension for Fourier space computations
! NPROMB : working dimension for a 2nd call to DMN physics
! NPROMC : working dimension for a 2nd call to DMN physics
! NPROMP : working dimension for physics computations
! NPROME : working dimension for ECMWF physics computations
! NPROMM : working dimension for DMN   physics computations
! NPROMV : working dimension for variational gridpoint fields
! NPROMNH: working dimension for non hydrostatic
! NPROMVC: working dimension for some additional grid-point arrays
!          used only when "lvercor=.T.".
! NGPBLKS: number of grid point blocks, i.e. the number of calls
!          to cpg and cpglag per scan2mdm call.It is only used in
!          DM version and defined as (NGPTOT-1)/NPROMA+1
! LOPTPROMA : .TRUE. NPROMA will be optimised
!           : .FALSE. NPROMA will not be optimised (forced by
!           : negative NPROMA in namelist)

! === NUMBER OF FIELDS ===

! NFLEV  : number of levels
! NFLEVG : number of levels in grid point space
! NFLEVL : number of levels in Fourier and Legendre space
! NFLEVLMX : maximum NFLEVL among all PEs
! NFTHER : number of spectral thermodynamic variables
! NFPASS : number of spectral passive scalar variables
! NFAUX  : number of auxillary variables in t+dt array
! NF3D   = number of 3D fields in the state of the model
! NFD2D  : number of 2d fields in the dynamics
! NFC2D  : number of 2d fields in the boundaries
! NFLSUR : over dimensioning of NFLEVL for technical reasons, always odd
! NFLSUL : number of additional levels for semi-lagrangian
! NFLSA  = 1    -NFLSUL
! NFLEN  = NFLEVG+NFLSUL
! NFPP3M : maximum number of extra 3-D fields in post-processing
! NPPM   : Number of interpolation methods in post-processing
! NFPPYX : Maximum number of modern dyn.met. post-processed fields
! NFPPYE : as long as SUPP is called after SUDIM/SUALLO,
!            NFPPYE = 1, if LMDYPP = .FALSE. (after SUALLO)
!            NFPPYE = NFPPYX if LMDYPP = .TRUE., but it could become more flex
! NFGPUA : number of (3D) fields in upper air gridpoint
! NFTHERG: number of thermodynamics variables in upper air gridpoint
! NFPASSG: number of passive scalar variables in upper air gridpoint
! NFGPNH : number of (3D) fields in non hydrostatic gridpoint
! NFTC1  : number of 'NFLSUR' transmission coefficients.
! NFTC2  : number of '(0:NFLEVG)*(0:NFLEVG)' transmission coefficients.
! NGTC   : equivalent total number of 2D fields to read or write or
!          transform for transmission coefficients.
! NFLPFLPSUR: odd number overdimension for (NFLEVG+1)*(NFLEVG+1).

! === GRID POINT ARRAYS ===

! NG2D0 :  number of 2D fields in the  t    array
! NG2D1 :  number of 2D fields in the t+dt array
! NG2D9 :  number of 2D fields in the t-dt array
! NG3D0 :  number of 3D fields in the  t   array
! NG3D1 :  number of 3D fields for the t+dt array dimensioning
! NG3D9 :  number of 3D fields in the t-dt array
! NG2C  :  number of 2D fields in the boundary array
! NG2D5 :  number of 2D fields in the trajectory array
! NG3D5 :  number of 3D fields in the  trajectory array
! NG3D1N:  number of 3D fields in the  t+dt  array
!          (NG3D1 and NG3D1N may be different as t+dt array also used
!          for post-processing)
! NFLILT0: total number of fields coming out from inverse Legendre
!          transform (t) (NG3D0*NFLEVL+NG2D0 minus E-W derivatives)
! NFLILT5: total number of fields coming out from inverse Legendre
!          transform (trajectory)
! NFLTGT : number of fields in the Fourier coefficient file GTxBUF
! NGT0   : maximum number of fields in t array
! NGT1   : maximum number of fields in t+dt array
! LVOR  : controls the allocation of vorticity
! LGRAQ : controls the allocation of thermodynamic variables other than T
! LADER : controls the allocation of vor div and derivatives
! LUVDER: controls the allocation of derivatives for u and v

! LSPT  : .TRUE. if temperature variable as spectral field
! LSPQ  : .TRUE. if q as spectral field
! LSPO3 : .TRUE. for ozone in data assimilation (need spectral ozone there)
! LSPL  : .TRUE. if liquid water spectral field
! LSPI  : .TRUE. if ice water as spectral field
! LSPA  : .TRUE. if cloud fraction as spectral field
! LOZSP : .TRUE. if ozone coefficients are read as spectral fields (.FALSE. if
!                they are read as grid-point fields)

! LGPUA : .TRUE. if any non-spectral upper air fields
! LGPQ  : .TRUE. if q as upper air grid-point field
! LGPO3 : .TRUE. for ozone as prognostic variable (only grid-point field) (ECMWF)
! LGPL  : .TRUE. if liquid water as upper air grid-point field
! LGPI  : .TRUE. if ice water as upper air grid-point field
! LGPA  : .TRUE. if cloud fraction as upper air grid-point field
! LGPE  : .TRUE. if TKE as upper air grid-point field

! LGPQIN : .TRUE. if Q grid-point upper air fields to be read on input
! LCLDPIN: .TRUE. if (L,I,A) grid-point upper air fields to be read on input

! === SPECTRAL SPACE (TRANSFORMED SPHERE) ===

! NSMAX  : truncation order
! NMSMAX  : truncation order in longitude
! NVARMAX: truncation order in 3d-var distributed direction
!          this is a priori longitude, so that nvarmax = nsmax in Arp/IFS
!          and nvarmax = nmsmax in Aladin
! NSEFRE : number of degrees of freedom in the spectral space
! NSPECG : number of complex spectral coefficients (global)
! NSPEC2G = 2*NSPECG
! NSPEC  : number of complex spectral coefficients (local, i.e. on
!          this PE)
! NSPEC2 = 2*NSPEC
! NSPEC2MX : maximun NSPEC2 among all PEs
! NS3D   : number of 3D fields in spectral space
! NS2D   : number of 2D fields in spectral space
! NSA    : number of antisymmetric Laplace coefficients
! NSS    :   "           symmetric    "        "
! NSAUX  : dimension of auxillary array ( MAX(NFAUX,NFPP3M) )
! NSMIN  : lower troncature for configurations 911 and 912.
! NSPOLEG: number of Legendre polynomials
! NSPOLEGL: number of legendre polynomials partitioned over wave numbers
!             belonging to the PE 
! NTCMAX : truncation order for transmission coefficients.
! NMTCMAX: truncation order for transmission coefficients
!          in longitude.
! NTCPEC2: 2*number of complex spectral coefficients
!          for transmission coefficients.
! NTCEFRE: number of degrees of freedom in the spectral space
!          for transmission coefficients.

! === SPECTRAL SPACE (REAL SPHERE) ===

! NCMAX  : truncation order
! NCPEC  : number of complex spectral coefficients (local)
! NCPEC2 : 2*NCPEC, where NCPEC (local)

! === SPECTRAL SPACE (EXPLICIT NMI TRUNCATION) ===

! NXMAX  : truncation order
! NXPECG : number of complex spectral coefficients (global)
! NXPEC  : number of complex spectral coefficients (local)

! === SPECTRAL SPACE (TENDENCIES, TRANSFORMED SPHERE) ===

! NTMAX  : truncation order for tendencies (on n, m<= NSMAX)
! NTPEC2 : 2*'number of complex spectral coefficients'

! === LEGENDRE TRANSFORM WORKING SPACE (INVERSE TRANSFORM) ===

! NLEI1  = first dimension of input array PIA
! NLEI2  = second    "          "     "    "   and PxOA1
! NLEI3  = first dimension of Legendre polynomials and PxOA1
! NLEI4  = second dimension of Legendre polynomials
! NLTI6  = offset for PIA and PxOA1
! NLTI7  = depth of work for MXMA
! NLEITC1= first dimension of input array PIATC
! NLEITC2= second    "          "     "    "   and PxOATC1
! NLEITC4= second dimension of Legendre polynomials (part used
!          to transform transmission coefficients).

! === LEGENDRE TRANSFORM WORKING SPACE (DIRECT TRANSFORM) ===

! NLED1  = first dimension of arrays PSIA and PAIA, second of PLEPO
! NLED2  = second dimension of arrays PSIA, PAIA and POA1
! NLED3  = first dimension of PLEPO
! NLED4  = first dimension of POA1 and POA2
! NLED5  = second dimension POA2
! NLTD1N = 2*NFLEVL*(2+NFTHER+NFPASS+NFAUX)+2  (FOR COMPUTATIONS)
! NLEDTC2= second dimension of arrays PSIATC, PAIATC and POATC1
! NLEDTC3= first dimension of PLEPOTC
! NLEDTC4= first dimension of POATC1 and POATC2

! === Full-POS DIMENSIONNING ====

! NFPXLEV: max. number of pp. levels
! NPMAX  : post-processing truncation

! NFPGT1 : max. number of fields to be vertically post-processed
! NFPAUXB: max. number of vertically post-processed fields to remain unfited
! NFPSPA : max. number of underived vertically pp. fields to be fited
! NFPSPD : max. number of derived vertically pp. fields to be fited, given one
!          horizontal subdomain.
! NFPSPB : max. number of derived vertically pp. fields to be fited, given the
!          max. number of horizontal subdomains.
! NFPGT0B: max. number of fields to be horizontally post-processed
! NFPDYNB: max. number of post-processed dynamic fields.
! NFPAVEC: max. number of vectorial underived vertically pp. fields to be fited
! NFPBVEC: max. number of vectorial derived vertically pp. fields to be fited,
!          given the max. number of horizontal subdomains.
! NFPASCA: max. number of scalar underived vertically pp. fields to be fited
! NFPBSCA: max. number of scalar derived vertically pp. fields to be fited,
!          given the max. number of horizontal subdomains.
! NFPLEI : max. number of useful fields in the working arrays for the inverse
!          Legendre transforms.
! NFPLED : max. number of useful fields in the working arrays for the direct
!          Legendre transforms on wind.
! NFPPHYB: max. number of post-processed physical fields.

! === DISTRIBUTED MEMORY DIMENSIONS ===

! NUMP  :  Number of spectral waves handled by this processor
!          If LMESSP=.F. then NUMP=NSMAX+1
! NUMXP :  Same as NUMP, but related to NXMAX
! NUMCP :  Same as NUMP, but related to NCMAX
! NUMTP :  Same as NUMP, but related to NTMAX

! === OTHER QUANTITIES ===

! NRLEVX: USED TO DIMENSION NVAUTF IN YOMGEM.
! NDIMDHU:DIMENSION FOR LOCAL ARRAYS IN SPC (UNIFIED HORIZONTAL DIFFUSION).
! NSTALB: LOWER BOUND OF BUFFER POINTER ARRAYS
! NSTAUB: UPPER BOUND OF BUFFER POINTER ARRAYS
! NUNDEFLD: index value for unused/undefined fields (default=-9999)
!         : should be set to 1 when using compiler subscript checking

! === POSITIONING IN THE BOUNDARY ARRAY ===


!  Position    Pointee         Description
!     0        GCS             generic
!     1        RCORI           CORIOLIS parameter
!     2        GEMU            Sine of latitude on the real earth
!     3        GSQM2           Cosine of latitude on the real earth
!     4        GELAM           longitude on the real earth
!     5        GELAT           latitude on the real earth
!     6        GECLO           cosinus of the longitude on the real earth
!     7        GESLO             sinus of the longitude on the real earth
!     8        GM              mapping factor
!     9        GOMVRL          2 omega vect. R E-0 component
!    10        GOMVRM          ................N-S..........
!    11        GNORDL          Real North E-O component
!    12        GNORDM          ...........N-S..........
!    13        OROG            orography
!    14        OROGL           orography  E-O Derivative
!    15        OROGM           orography  N-S Derivative
!    16        OROGLL          orography  E-O Second Order Derivative
!    17        OROGMM          orography  N-S Second Order Derivative
!    18        OROGLM          orography  Mixed Second Order Derivative

! === Positioning in the spectral array ===


! Position     Pointee         Description
!    0         SPA3            generic
!    1         SPVOR           vorticity
!    2         SPDIV           divergence
!    3         SPHV            generic name for thermodynamic variables
!    4         SPT             temperature
!    5         SPQ             vapour phase
!    6         SPO3            ozone
!    7         SPW             liquid phase
!    8         SPS             solid phase
!    9         SPSV            passive variables


! Position     Pointee         Description
!    0         SPA2            generic
!    1         SPD2D           2d dynamical fields
!    2         SPSP            surface pressure
!    3         SPC2D           2d boundaries
!    4         SPOR            orography


! Position     Pointee         Description
!    0         SPAUX           generic
!    1         SPR             energy or post-processed variables


INTEGER_M,ALLOCATABLE:: NDLUNL(:,:)
INTEGER_M,ALLOCATABLE:: NDLUXL(:,:)


INTEGER_M :: NDGL
INTEGER_M :: NDGLG
INTEGER_M :: NDGLL
INTEGER_M :: NDGNH
INTEGER_M :: NDGSUR
INTEGER_M :: NDGSA
INTEGER_M :: NDGSAG
INTEGER_M :: NDGSAL
INTEGER_M :: NDGEN
INTEGER_M :: NDGENG
INTEGER_M :: NDGENL
INTEGER_M :: NDLON
INTEGER_M :: NDSUR1
INTEGER_M :: NDLSUR
INTEGER_M :: NDLSM
INTEGER_M :: NDGUN
INTEGER_M :: NDGUX
INTEGER_M :: NDLUN
INTEGER_M :: NDLUX
INTEGER_M :: NFLEV
INTEGER_M :: NFLEVL
INTEGER_M :: NFLEVLMX
INTEGER_M :: NFLEVG
INTEGER_M :: NFTHER
INTEGER_M :: NFPASS
INTEGER_M :: NFAUX
INTEGER_M :: NF3D
INTEGER_M :: NDGSAH
INTEGER_M :: NDGENH
INTEGER_M :: NDGSAFPH
INTEGER_M :: NDGENFPH
INTEGER_M :: NFD2D
INTEGER_M :: NFC2D
INTEGER_M :: NPROMA
INTEGER_M :: NPROMAG
INTEGER_M :: NFGPUA
INTEGER_M :: NFTHERG
INTEGER_M :: NFPASSG
INTEGER_M :: NFLSUR
INTEGER_M :: NFGPNH
INTEGER_M :: NFLSUL
INTEGER_M :: NFLSA
INTEGER_M :: NFLEN
INTEGER_M :: NFPP3M
INTEGER_M :: NFLPFLPSUR
INTEGER_M :: NFTC1
INTEGER_M :: NFTC2
INTEGER_M :: NGTC
INTEGER_M :: NXXXXX
INTEGER_M :: NPPM
INTEGER_M :: NG2D0
INTEGER_M :: NG2D1
INTEGER_M :: NG2D9
INTEGER_M :: NG3D0
INTEGER_M :: NG3D1
INTEGER_M :: NG3D9
INTEGER_M :: NG2C
INTEGER_M :: NG2D5
INTEGER_M :: NG3D5
INTEGER_M :: NG3D1N
INTEGER_M :: NG3L0
INTEGER_M :: NG3L9
INTEGER_M :: NGT0
INTEGER_M :: NGT1
INTEGER_M :: NFLILT0
INTEGER_M :: NFLILT5
INTEGER_M :: NFLTGT
INTEGER_M :: NPROMB
INTEGER_M :: NPROMC
INTEGER_M :: NPROMP
INTEGER_M :: NPROME
INTEGER_M :: NPROMM
INTEGER_M :: NPROMV
INTEGER_M :: NPROMNH
INTEGER_M :: NPROMVC
INTEGER_M :: NVARMAX
INTEGER_M :: NMSMAX
INTEGER_M :: NSMAX
INTEGER_M :: NSEFRE
INTEGER_M :: NSPECG
INTEGER_M :: NSPEC
INTEGER_M :: NSPEC2G
INTEGER_M :: NSPEC2
INTEGER_M :: NSPEC2MX
INTEGER_M :: NS3D
INTEGER_M :: NS2D
INTEGER_M :: NSA
INTEGER_M :: NSS
INTEGER_M :: NSAUX
INTEGER_M :: NSMIN
INTEGER_M :: NSPOLEG
INTEGER_M :: NSPOLEGL
INTEGER_M :: NPMAX
INTEGER_M :: NCMAX
INTEGER_M :: NTCMAX
INTEGER_M :: NMTCMAX
INTEGER_M :: NTCEFRE
INTEGER_M :: NTCPEC2
INTEGER_M :: NDGUNL
INTEGER_M :: NDGUXL
INTEGER_M :: NDGUNG
INTEGER_M :: NDGUXG
INTEGER_M :: NDLUNG
INTEGER_M :: NDLUXG
INTEGER_M :: NCPEC
INTEGER_M :: NCPEC2
INTEGER_M :: NXMAX
INTEGER_M :: NXPECG
INTEGER_M :: NXPEC
INTEGER_M :: NTMAX
INTEGER_M :: NTPEC2
INTEGER_M :: NLEI1
INTEGER_M :: NLEI2
INTEGER_M :: NLEI3
INTEGER_M :: NLEI4
INTEGER_M :: NLEI6
INTEGER_M :: NLEI7
INTEGER_M :: NLED1
INTEGER_M :: NLED2
INTEGER_M :: NLED3
INTEGER_M :: NLEITC1
INTEGER_M :: NLEITC2
INTEGER_M :: NLEITC4
INTEGER_M :: NLEDTC2
INTEGER_M :: NLEDTC3
INTEGER_M :: NLEDTC4
INTEGER_M :: NLED4
INTEGER_M :: NLED5
INTEGER_M :: NLTD1N
INTEGER_M :: NFPPYX
INTEGER_M :: NFPPYE
INTEGER_M :: NRLEVX
INTEGER_M :: NDIMDHU
INTEGER_M :: NUMP
INTEGER_M :: NUMXP
INTEGER_M :: NUMCP
INTEGER_M :: NUMTP
INTEGER_M :: NGPBLKS
INTEGER_M :: NSTALB
INTEGER_M :: NSTAUB
INTEGER_M :: NDGLLF
INTEGER_M :: NUNDEFLD
LOGICAL LVOR
LOGICAL LGRAQ
LOGICAL LADER
LOGICAL LUVDER
LOGICAL LGPUA
LOGICAL LGPQ
LOGICAL LGPO3
LOGICAL LGPL
LOGICAL LGPI
LOGICAL LGPA
LOGICAL LGPE
LOGICAL LSPT
LOGICAL LSPQ
LOGICAL LSPO3
LOGICAL LSPL
LOGICAL LSPI
LOGICAL LSPA
LOGICAL LOZSP
LOGICAL LGPQIN
LOGICAL LCLDPIN
LOGICAL LOPTPROMA

INTEGER_M :: NFPXLEV
INTEGER_M :: NFPGT1
INTEGER_M :: NFPAUXB
INTEGER_M :: NFPSPA
INTEGER_M :: NFPSPD
INTEGER_M :: NFPSPB
INTEGER_M :: NFPGT0B
INTEGER_M :: NFPPHYB
INTEGER_M :: NFPDYNB
INTEGER_M :: NFPAVEC
INTEGER_M :: NFPBVEC
INTEGER_M :: NFPASCA
INTEGER_M :: NFPBSCA
INTEGER_M :: NFPLEI
INTEGER_M :: NFPLED

!     ------------------------------------------------------------------
END MODULE YOMDIM
