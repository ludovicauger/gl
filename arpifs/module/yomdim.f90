      MODULE YOMDIM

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

! NDLON  : length of a row of latitude near equator
! NDSUR1 : over dimensioning of NDLON for technical reasons (at least 2)
! NDLSUR = NDLON+NDSUR1
! NDLSM  = NDLSUR-1
! NDLUN  : first meridian of the area of interest in Aladin
!        = 1 in the global model
! NDLUX  : last  meridian of the area of interest in Aladin
!        = NDLON in the global model
! NPROMA : working dimension for grid-point computations
! NPROMAG: working dimension for Fourier space computations
! NPROMB : working dimension for a 2nd call to DMN physics
! NPROMC : working dimension for a 2nd call to DMN physics
! NPROMP : working dimension for physics computations
! NPROME : working dimension for ECMWF physics computations
! NPROMM : working dimension for DMN   physics computations
! NPROMV : working dimension for variational gridpoint fields
! NPROMNH: working dimension for non hydrostatic
! NGPBLKS: number of grid point blocks, i.e. the number of calls
!          to cpg and cpglag per scan2mdm call.It is only used in
!          DM version and defined as (NGPTOT-1)/NPROMA+1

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
! NRLATX: Used to dimension NINDLAT and RDLLAT in YOMGEM.
! NDIMDHU:DIMENSION FOR LOCAL ARRAYS IN SPC (UNIFIED HORIZONTAL DIFFUSION).
! NSTALB: LOWER BOUND OF BUFFER POINTER ARRAYS
! NSTAUB: UPPER BOUND OF BUFFER POINTER ARRAYS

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


      INTEGER,ALLOCATABLE:: NDLUNL(:,:) 
      INTEGER,ALLOCATABLE:: NDLUXL(:,:) 


      INTEGER NDGL 
      INTEGER NDGLG 
      INTEGER NDGLL 
      INTEGER NDGNH 
      INTEGER NDGSUR 
      INTEGER NDGSA 
      INTEGER NDGSAG 
      INTEGER NDGSAL 
      INTEGER NDGEN 
      INTEGER NDGENG 
      INTEGER NDGENL 
      INTEGER NDLON 
      INTEGER NDSUR1 
      INTEGER NDLSUR 
      INTEGER NDLSM 
      INTEGER NDGUN 
      INTEGER NDGUX 
      INTEGER NDLUN 
      INTEGER NDLUX 
      INTEGER NFLEV 
      INTEGER NFLEVL 
      INTEGER NFLEVLMX 
      INTEGER NFLEVG 
      INTEGER NFTHER 
      INTEGER NFPASS 
      INTEGER NFAUX 
      INTEGER NF3D 
      INTEGER NDGSAH 
      INTEGER NDGENH 
      INTEGER NDGSAFPH 
      INTEGER NDGENFPH 
      INTEGER NFD2D 
      INTEGER NFC2D 
      INTEGER NPROMA 
      INTEGER NPROMAG 
      INTEGER NFGPUA 
      INTEGER NFTHERG 
      INTEGER NFPASSG
      INTEGER NFLSUR 
      INTEGER NFGPNH 
      INTEGER NFLSUL 
      INTEGER NFLSA 
      INTEGER NFLEN 
      INTEGER NFPP3M 
      INTEGER NFLPFLPSUR 
      INTEGER NFTC1 
      INTEGER NFTC2 
      INTEGER NGTC 
      INTEGER NXXXXX 
      INTEGER NPPM 
      INTEGER NG2D0 
      INTEGER NG2D1 
      INTEGER NG2D9 
      INTEGER NG3D0 
      INTEGER NG3D1 
      INTEGER NG3D9 
      INTEGER NG2C 
      INTEGER NG2D5 
      INTEGER NG3D5 
      INTEGER NG3D1N 
      INTEGER NG3L0 
      INTEGER NG3L9 
      INTEGER NGT0 
      INTEGER NGT1 
      INTEGER NFLILT0 
      INTEGER NFLILT5 
      INTEGER NFLTGT 
      INTEGER NPROMB 
      INTEGER NPROMC 
      INTEGER NPROMP 
      INTEGER NPROME 
      INTEGER NPROMM 
      INTEGER NPROMV 
      INTEGER NMSMAX 
      INTEGER NSMAX 
      INTEGER NSEFRE 
      INTEGER NSPECG 
      INTEGER NSPEC 
      INTEGER NSPEC2G 
      INTEGER NSPEC2 
      INTEGER NSPEC2MX 
      INTEGER NS3D 
      INTEGER NS2D 
      INTEGER NSA 
      INTEGER NSS 
      INTEGER NSAUX 
      INTEGER NSMIN 
      INTEGER NSPOLEG 
      INTEGER NSPOLEGL 
      INTEGER NPMAX 
      INTEGER NCMAX 
      INTEGER NTCMAX 
      INTEGER NMTCMAX 
      INTEGER NTCEFRE 
      INTEGER NTCPEC2 
      INTEGER NDGUNL 
      INTEGER NDGUXL 
      INTEGER NDGUNG 
      INTEGER NDGUXG 
      INTEGER NDLUNG 
      INTEGER NDLUXG 
      INTEGER NCPEC 
      INTEGER NCPEC2 
      INTEGER NXMAX 
      INTEGER NXPECG 
      INTEGER NXPEC
      INTEGER NTMAX 
      INTEGER NTPEC2 
      INTEGER NLEI1 
      INTEGER NLEI2 
      INTEGER NLEI3 
      INTEGER NLEI4 
      INTEGER NLEI6 
      INTEGER NLEI7 
      INTEGER NLED1 
      INTEGER NLED2 
      INTEGER NLED3 
      INTEGER NLEITC1 
      INTEGER NLEITC2 
      INTEGER NLEITC4 
      INTEGER NLEDTC2 
      INTEGER NLEDTC3 
      INTEGER NLEDTC4 
      INTEGER NLED4 
      INTEGER NLED5 
      INTEGER NLTD1N 
      INTEGER NFPPYX 
      INTEGER NFPPYE 
      INTEGER NRLEVX 
      INTEGER NRLATX 
      INTEGER NDIMDHU 
      INTEGER NUMP 
      INTEGER NUMXP 
      INTEGER NUMCP 
      INTEGER NUMTP 
      INTEGER NPROMNH 
      INTEGER NGPBLKS 
      INTEGER NSTALB 
      INTEGER NSTAUB 
      INTEGER NDGLLF 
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

      INTEGER NFPXLEV 
      INTEGER NFPGT1 
      INTEGER NFPAUXB 
      INTEGER NFPSPA 
      INTEGER NFPSPD 
      INTEGER NFPSPB 
      INTEGER NFPGT0B 
      INTEGER NFPPHYB 
      INTEGER NFPDYNB 
      INTEGER NFPAVEC 
      INTEGER NFPBVEC 
      INTEGER NFPASCA 
      INTEGER NFPBSCA 
      INTEGER NFPLEI 
      INTEGER NFPLED 

!     ------------------------------------------------------------------
      END MODULE YOMDIM
