      MODULE YOMGEM

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------


!*    Number of grid points

!     NGPTOT   : Total number of grid columns on a PE
!     NGPTOTA  : Size of grid points arrays for ALADIN
!     NGPTOTMX : Maximum number of grid columns on any of the PEs
!     NGPTOTG  : Total number of grid columns on the Globe
!     NBDYSZ : Size of boundary field array ( NGPTOT + possible EW halo of 3)

!*    Defining the transformed sphere

!     RMUCEN : MU OF THE POLE OF STRETCHING
!     RLOCEN : LONGITUDE OF THE POLE OF STRETCHING
!     RSTRET : STRETCHING FACTOR
!     NSTTYP : 1 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!                 AT THE NORTHERN POLE OF THE REAL EARTH.
!              2 = THE POLE OF STRETCHING IS ANYWHERE ON THE REAL EARTH
!             AND ON THE EQUATOR OF THE COLLOCATION GRID ON THE MERIDIAN PI.
!                  THE EQUATOR OF THE COLLOCATION GRID IS TANGENT
!             TO A PARALLEL OF THE EARTH.

!     NHTYP  : 0 = regular grid
!            : 1 = number of points proportional to sqrt(1-mu**2)
!            : 2 = number of points read on namelist namrgri

!     RNLGINC: increment to get non-linear grid

!     R4JP    inverse de delta(teta) approche a l'ordre 1
!     RC2P1   RSTRET*RSTRET+1.
!     RC2M1   RSTRET*RSTRET-1.
!     RCOR0   COMPONENT (0,0) OF CORIOLIS
!     RCOR1   COMPONENT (0,1) OF CORIOLIS
!     RCOR2   COMPONENT (1,1) OF CORIOLIS

!     RCOLON(NBDYSZ) cosine of longitude on transformed sphere
!     RSILON(NBDYSZ)   sine        "             "         "
!     RINDX (NBDYSZ) Longitude index
!     RINDY (NBDYSZ) Latitude index
!     RATATH(NBDYSZ) RA*TAN(THETA) on real sphere
!     RATATX(NBDYSZ) Curvature term for LAM (for u eq.)

!     NLOEN(NDGSA:NDGEN)  : number of active points on a parallel
!     NLOENG(NDGSAG:NDGENG) : global version of NLOEN
!     NMEN(NDGSA:NDGEN)   : associated cut-off wave number
!     NMENTC(NDGSA:NDGEN) : same as NMEN but for truncation NTCMAX.
!     NMENG(NDGSAG:NDGENG)   : global version of NMEN
!     NDGLU(0:MAX(NSMAX,NMSMAX)) : number of active points in an hemisphere
!                          for a given wave number m
!     NSTAGP(NBDYSZ)     : start position of latitude data for boundary fields

!*  DEFINING THE VERTICAL COORDINATE


!     VP00  : REFERENCE PRESSURE FOR DEFINING VERTICAL COORDINATE
!     VALH  : (0:NFLEVG)
!     VBH   : (0:NFLEVG)
!     VETAH : (0:NFLEVG) ; VERTICAL COORDINATE = VALH+VBH
!     VETAF : (0:NFLEVG+1) ; VERTICAL COORDINATE ON LAYERS.
!     VCUICO: (4,0:NFLEVG-1) ; USED TO COMPUTE DENOMINATORS OF WEIGHTS
!                             FOR SEMI-LAGRANGIAN VERTICAL INTERPOLATIONS.
!     VRLEVX: REAL(NRLEVX)
!     NVAUTF: (0:NRLEVX)  ;  NVAUTF(VRLEVX*ETA) IS THE NUMBER OF THE LAYER
!                            IMMEDIATELY ABOVE ETA.
!     NVAUTN: (0:NRLEVX)  ;  NVAUTN(VRLEVX*ETA) IS THE NUMBER OF THE CLOSEST
!                            LAYER.
!     NINDLAT(NRLATX) - Closest latitude number
!     RDLLAT(NRLATX)  - Relative position of a point with respect to the grid
!      point ( >-0.5 and <0.5). NINDLAT and RDLLAT are mutually corresponding.
!     VAH   : (0:NFLEVG) ;  =VALH*VP00
!     VC    : (NFLEVG)   ;  =VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     VDELB : (NFLEVG)   ;  =VB(J)-VB(J-1)

! WE HAVE THEN FOR THE HALF LEVEL PRESSURE : VAH + VBH*(SURFACE PRESSURE)

! NOTE THAT THE HALF LEVEL VALUE AT K+.5 IS VXXX(K)
! (THE FULL LEVEL VALUES ARE FROM 1 TO NFLEVG)

!*    Defining the transformed sphere

!
!  REFLKUO:  reference length for KUO-type closure in deep Convection
!  REFLCAPE: reference length for CAPE-type closure in deep Convection
!
!  REFLKUO, REFLCAPE are ONLY to be used in the SETUP of TEQK and TEQC
!
!  TEQK : ratio between REFLKUO and the model equivalent mesh size
!  TEQC : ratio between REFLCAPE and the model equivalent mesh size
!
!  TEQK, TEQC are to be used in the PHYSICS.
!

      REAL,ALLOCATABLE:: RCOLON(:) 
      REAL,ALLOCATABLE:: RSILON(:) 
      REAL,ALLOCATABLE:: RINDX(:) 
      REAL,ALLOCATABLE:: RINDY(:) 
      REAL,ALLOCATABLE:: RATATH(:) 
      REAL,ALLOCATABLE:: RATATX(:) 

      INTEGER,ALLOCATABLE:: NLOEN(:) 
      INTEGER,ALLOCATABLE:: NLOENG(:) 
      INTEGER,ALLOCATABLE:: NMEN(:) 
      INTEGER,ALLOCATABLE:: NMENTC(:) 
      INTEGER,ALLOCATABLE:: NMENG(:) 
      INTEGER,ALLOCATABLE:: NDGLU(:) 
      INTEGER,ALLOCATABLE:: NSTAGP(:) 
      INTEGER,ALLOCATABLE:: NESTAGP(:) 

      REAL,ALLOCATABLE:: VALH(:) 
      REAL,ALLOCATABLE:: VBH(:) 
      REAL,ALLOCATABLE:: VETAH(:) 
      REAL,ALLOCATABLE:: VAH(:) 
      REAL,ALLOCATABLE:: VC(:) 
      REAL,ALLOCATABLE:: VDELB(:) 
      REAL,ALLOCATABLE:: VETAF(:) 
      REAL,ALLOCATABLE:: VCUICO(:,:) 
      INTEGER,ALLOCATABLE:: NVAUTF(:) 
      INTEGER,ALLOCATABLE:: NVAUTN(:) 
      INTEGER,ALLOCATABLE:: NINDLAT(:) 
      REAL,ALLOCATABLE:: RDLLAT(:) 

      INTEGER NSTTYP 
      INTEGER NHTYP 
      INTEGER NGPTOT 
      INTEGER NGPTOTA 
      INTEGER NGPTOTG 
      INTEGER NGPTOTMX 
      INTEGER NBDYSZ 
      INTEGER NBDYSZG 
      INTEGER NBEEGP 
      INTEGER NBNEGP 
      REAL RMUCEN 
      REAL RLOCEN 
      REAL RSTRET 
      REAL R4JP 
      REAL RC2P1 
      REAL RC2M1 
      REAL RCOR0 
      REAL RCOR1 
      REAL RCOR2 
      REAL REFLKUO
      REAL REFLCAPE
      REAL TEQK
      REAL TEQC
      REAL VP00 
      REAL VRLEVX 
      REAL RNLGINC 





!     ------------------------------------------------------------------
      END MODULE YOMGEM
