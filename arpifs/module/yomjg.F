      MODULE YOMJG

      IMPLICIT NONE
      SAVE

!*
!      /YOMJG/ - Jb RELEVANT PARAMETERS

!     BILL HECKLEY     *ECMWF*


!     --------- definition of Jb through namelist NAMJG --------------------

!     LBEQLTL: .T. ===> Background covar matrix is identity in chi space
!     LMVCHV:  .T. ===> Multivariate change of variable (.F. => univariate).
!     LCFCE  : .T. ===> Use horizontally constant background errors   T= YES
!     LSPFCE : .T. ===> background error normalization in spectral space
!     LUVPAT : .F. ===> Horiz. pattern of bg errs = vorticity pattern T= YES
!     L3DBGERR:.T. ===> Use 3d (nonseperable) variances of background error
!     LNONSEP: .T. ===> Use non-separable str. functions              T= YES
!     LVTPEC : .T. ===> Include vertical prediction error correlations = YES
!     LFGNMI : .T. ===> Normal Mode Initialization of first guess= YES
!     LJGFLT : .T. ===> Hough filtering of increments prior to Jo and Jg
!                       computations so as to improve conditioning
!     LJGBAL : .T. ===> Jg Cost Function computation in terms of Rossby
!                       and gravity components - see also EPSBALM/W
!     LINBAL:  .T. ===> Use Lin. Bal. Eq. instead of FLTMODE
!              .F. ===> Use FLTMODE
!     LJGTROP  .T. Special jb for balance in Tropics
!     LJGUTRP  .T. Univariate Jb in Tropics
!     LSTABAL  Statistical balance formulation of statistics
!     LGSA     To read Jb covs from GSA file, not binary files (default)
!     LSAMPL   To do the sampling of one Jb structure function
!     LMOCV    To activate the modification of vertical correlations
!     LJBTEST  To activate the technical test of Jb components
!     RLJGMV : Latitude (deg N) at which Jg is fully multivariate
!     RLJGUV : Latitude (deg N) at which Jg is maximally univariate
!     RJGMUR : Ratio multivariate/univariate sigma_b at latitude RLJGUV
!     REDNMC   Rate of standard deviation reduction from the NMC covariances
!     SMAEPSM, SMAEPSW     values of EPSBAL at small scales for mass and wind
!     BIGEPSM, BIGEPSW     values of EPSBAL at large scales for mass and wind
!     SAMPLAT, SAMPLON     lat and lon (degrees) at which to sample
!     SAMPPRE              pressure (hPa) at which to sample
!     LFACHR : Increase background errors in tropics using ad hoc factor
!     LFACHRO: Increase climate variance in tropics using ad hoc factor
!     LCLMSFCE: Use climatalogical variances in error growth model
!     LRDQERR: T=Read background error for Q from file. F=Calculate it.
!     NFGM   : 1 If P is to be used as mass variable in Jg computations
!              any other value if T and Ps are to be used
!     NFGMASS: Wavenumber limit up to which the mass term in the
!              multivariate Jg has appreciable weight.
!     NFGGRAV: Meridional wavenumber limit for analysing gravity modes
!              with same weight as Rossby modes (zonal modes 0,1,2).
!     NSUSIG:  choice of forecast error (0=ECMWF, 1=CANARI, 2=FRENCH VAR)
!     NGEOBAL:   1 ===> (default) spectral balance on work sphere
!                2 ===> balance on geographical sphere using TRAGEO
!                3 ===> approx. balance on geographical sphere without TRAGEO
!     NGEOCOR:   1 ===> (default) homogeneous correlations on work sphere
!                2 ===> homogeneous correls on geographical sphere using SPDICO
!     NJBVERB  level of diagnostics printouts in Jb setups : (default is 1)
!              0=terse  1=normal  2=verbose
!     NBIGEPS  limit of large wavenumbers in EPSBAL
!     NSMAEPS  limit of small wavenumbers in EPSBAL
!     NSAMPVA  variable for which sampling is done (1=U 2=V 3=z 4=T 5=q 6=O3 7=Ps)
!     LJBENER  make Jb equal to a total energy scalar product
!     RAMENER  amount of energy vs. standard Jb (LJBENER option)
!     RSCENER  scaling of the total energy Jb (LJBENER option)
!     LCORCOSU enforce compactly supported correlations
!     LINVJGNRI exact inverse of multiplication by bg errors.

!     --------------------  Jb Internal arrays ------------------------

!     FGSCNM  : INVERSE HORIZONTAL PREDICTION ERROR CORRELATION MATRIX
!               IN SPECTRAL SPACE

!     SIBI    : INVERSE OF VERTICAL STRUCTURE MATRIX (B) - NEEDED FOR CVAR2...
!     FP2TPS  : P TO T,PS OPERATOR - NEEDED FOR CVAR2IN/AD

!     FCEMN   : Global rms values of background errors (upper-air)
!     FCEMNP  : Global rms values of background errors (lnsp)
!     FCEMNPU : Global rms values of background errors (unbalanced lnsp)
!     FCEIMN  : Global rms values of input background errors
!     NFCEMVO : location of vorticity errors in FCEMN
!     NFCEMU  : location of u errors in FCEMN
!     NFCEMZ  : location of geopotential errors in FCEMN
!     NFCEMQ  : location of Q errors in FCEMN
!     NFCEMT  : location of temperature errors in FCEMN
!     NFCEMTU : location of unbalanced temperature errors in FCEMN
!     NFCEMD  : location of divergence errors in FCEMN
!     NFCEMO3 : location of unbalanced ozone errors in FCEMN
!     FGTVR   : VERTICAL GUESS TEMPERATURE VARIANCES
!     FGSPR   : SURFACE PRESSURE REFERENCE VALUES USED TO FOR THE VERTICAL
!               PREDICTION ERROR CORRELATIONS.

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

!     FMOCVx(NFLEV,NFLEV,2,NBMOCV) operators to modify vertical correlations :
!        FMOCVV = vorticity
!        FMOCVD = divergence
!        FMOCVP = mass
!        FMOCVQ = humidity
!          FMOCVx(:,:,1,IMAT) = modification matrix number IMAT
!          FMOCVx(:,:,2,IMAT) = its inverse
!     NBMOCV : total number of modification operators available
!     MAPMOCV(NBDYSZ) : global mapping of the modification operators on grid.
!        On each point JJ the matrices to use are FMOCVx(:,:,:,MAPMOCV(JJ))

!     STPS(:,:,:),SDIV(:,:,:),SO3(:,:,:),BFACT1(:),BFACT2(:) : coefficients
!        of the generalized statistical balance operator (J. Derber)
!     SHUM(:,:,:),BFACT(:) - extension of new JB for ALADIN

!     --------------- Jb internal variables ----------------------------

!     LGRBTER: .T. ===> Temp. prediction errors found on GRIB file
!              .F. ===> Temp. prediction errors not found on GRIB file,
!                       will be estimated from climatolgical error file.
!     LNOQ     .T. ===> Q variable will be transformed
!              .F. ===> Q variable will not be transformed
!              This is an internal switch used to control the
!              operation of routines CVAR2, CVAR2IN, CVARBL and adjoints
!     LSUBFG   .T. ===> CHAVAR subtracts first guess
!              .F. ===> CHAVAR assumes first guess already subtracted
!              This is an internal switch used to control the
!              operation of routines CVAR2, CVAR3, CVARBL, FLTRG and
!              their inverses and adjoints.
!     LJGG     .T. Now normalizing Gravity part
!     LJGR     .T. Now normalizing Rossby part
!     LJGU     .T. Now normalizing Univariate part

!     LIOFCE : .T. if IO on forecast error
!     NIOFCE : Data set reference for forecast error file (MIO package)
!     NOFCEF : Number of fields on forecast error file
!     NPCKFFCE : Packing factor
!     NEXPBFCE : Number of bits for exponent

!     EPSBALW,
!     EPSBALM: Relative weight given to Gravity mode terms compared to
!              Rossby in Jg cost function. For Mass and for Wind.

!     CIOFCE:  Name of forecast error file (internal only)

      LOGICAL LIOFCE 
      LOGICAL LEXPRI 
      LOGICAL LVTPEC 
      LOGICAL LJGBAL 
      LOGICAL LINBAL 
      LOGICAL LUVPAT 
      LOGICAL L3DBGERR 
      LOGICAL LGRBTER 
      LOGICAL LJGFLT 
      LOGICAL LCFCE 
      LOGICAL LNONSEP 
      LOGICAL LNOQ 
      LOGICAL LSUBFG 
      LOGICAL LBEQLTL 
      LOGICAL LMVCHV 
      LOGICAL LJGTROP 
      LOGICAL LJGUTRP 
      LOGICAL LJGG 
      LOGICAL LJGR 
      LOGICAL LJGU 
      LOGICAL LFACHR 
      LOGICAL LRDQERR 
      LOGICAL LGSA 
      LOGICAL LSAMPL 
      LOGICAL LMOCV 
      LOGICAL LSTABAL 
      LOGICAL LJBTEST 
      LOGICAL LSPFCE 
      LOGICAL LJBENER 
      LOGICAL LFACHRO 
      LOGICAL LCLMSFCE 
      LOGICAL LCORCOSU 
      LOGICAL LINVJGNRI

      INTEGER NFGMASS 
      INTEGER NFGGRAV 
      INTEGER NSUSIG 
      INTEGER NGEOBAL 
      INTEGER NGEOCOR 
      INTEGER NJBVERB 
      INTEGER NSAMPVA 
      INTEGER NBIGEPS 
      INTEGER NSMAEPS 
      INTEGER NBMOCV 
      INTEGER NFCEMVO 
      INTEGER NFCEMU 
      INTEGER NFCEMZ 
      INTEGER NFCEMQ 
      INTEGER NFCEMT 
      INTEGER NFCEMTU 
      INTEGER NFCEMD 
      INTEGER NFCEMO3

      REAL REDNMC 
      REAL SMAEPSM 
      REAL SMAEPSW 
      REAL BIGEPSM 
      REAL BIGEPSW 
      REAL SAMPLAT 
      REAL SAMPLON 
      REAL SAMPPRE 
      REAL RAMENER 
      REAL RSCENER 

      REAL,ALLOCATABLE:: SIBI(:,:) 
      REAL,ALLOCATABLE:: FP2TPS(:,:,:) 
      REAL,ALLOCATABLE:: FGSCNM(:,:) 
      REAL,ALLOCATABLE:: FGTVR(:) 

      REAL,ALLOCATABLE:: FGEDVNS(:,:,:) 
      REAL,ALLOCATABLE:: FGEGVNS(:,:) 
      REAL,ALLOCATABLE:: FGEDVNU(:,:,:) 
      REAL,ALLOCATABLE:: FGEGVNU(:,:) 
      REAL,ALLOCATABLE:: FGEDVND(:,:,:) 
      REAL,ALLOCATABLE:: FGEGVND(:,:) 
      REAL,ALLOCATABLE:: FGEDVNQ(:,:,:) 
      REAL,ALLOCATABLE:: FGEGVNQ(:,:) 
      REAL,ALLOCATABLE:: FGEDVNO3(:,:,:) 
      REAL,ALLOCATABLE:: FGEGVNO3(:,:) 
      REAL,ALLOCATABLE:: EPSBALM(:) 
      REAL,ALLOCATABLE:: EPSBALW(:) 
      REAL,ALLOCATABLE:: FGSPR(:) 
      REAL,ALLOCATABLE:: FCEMN(:,:) 
      REAL,ALLOCATABLE:: FCEIMN(:) 
      REAL,ALLOCATABLE:: FGMWNE(:) 
      REAL,ALLOCATABLE:: STPS(:,:,:) 
      REAL,ALLOCATABLE:: SDIV(:,:,:) 
      REAL,ALLOCATABLE:: SO3(:,:,:) 
      REAL,ALLOCATABLE:: BFACT1(:) 
      REAL,ALLOCATABLE:: BFACT2(:) 
      REAL,ALLOCATABLE:: SHUM(:,:,:)
      REAL,ALLOCATABLE:: BFACT(:)
      REAL,ALLOCATABLE:: FMOCVV(:,:,:,:) 
      REAL,ALLOCATABLE:: FMOCVD(:,:,:,:) 
      REAL,ALLOCATABLE:: FMOCVP(:,:,:,:) 
      REAL,ALLOCATABLE:: FMOCVQ(:,:,:,:) 
      INTEGER,ALLOCATABLE:: MAPMOCV(:) 

      CHARACTER*128 CIOFCE 
      INTEGER NFGM 
      INTEGER NIOFCE 
      INTEGER NOFCEF 
      INTEGER NPCKFFCE 
      INTEGER NEXPBFCE 
      INTEGER NKDIM 
      REAL FCEMNP 
      REAL FCEMNPU 
      REAL RLJGMV 
      REAL RLJGUV 
      REAL RJGMUR 
      LOGICAL LFGNMI 





!     ------------------------------------------------------------------

      END MODULE YOMJG
