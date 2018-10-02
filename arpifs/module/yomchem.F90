!****  YOMCHEM
!
!     PURPOSE.
!     --------
!       MODULE CONTAINING VARIABLES FOR CHEMISTRY 
!
!     PARAMETER        DESCRIPTION                                  
!     ---------         -----------                                  !      
!     CHEM_SCHEME      Name of chemistry scheme
!
!     REFERENCE.
!     ----------
!                   
!     AUTHOR.
!     -------
!     2009-08-20   J. Flemming

!     MODIFICATIONS.
!     --------------
!     2012-12-01   M. Diamantakis  Move LTRCMFIX_PS to YOM_YGFL to allow use by other GFL fields 
!     2014-12-01   M. Diamantakis  Move all mass fixers to YOM_YGFL to allow use by other 
!                                  GFL fields
!     2015-12-22   S. Massart      Add the linear carbon monoxide (CO) scheme
!     2018-09      M. Michou       Add key to ARPEGE-Climat 6.3 chemistry scheme  

MODULE YOMCHEM

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE
SAVE

! minimum value for chemistry tracer  
     REAL(KIND=JPRB), PARAMETER :: REPSCHEM = 1.0E-25_JPRB 

!   pointer to mass budget fields in extra array 

    INTEGER(KIND=JPIM),PARAMETER:: IEXTR_EM=1, IEXTR_DD=2, IEXTR_WD=3, IEXTR_CH=4, IEXTR_CHTR=5, IEXTR_NG=6, IEXTR_FE=7
    INTEGER(KIND=JPIM),PARAMETER:: IEXTR_ROH=8,IEXTR_PH=9, IEXTR_ROH_TROP=10, IEXTR_CHEMX=11

TYPE :: TCHEM
     CHARACTER(LEN=20)    :: CHEM_SCHEME 
!  mass diagnostics switch  
     LOGICAL    :: LCHEM_DIA
!  mass diagnostics switch for specific chemistry budget  (OH PHOTO OH_TROP PHOTO_trop ) 
     LOGICAL    :: LCHEM_DIAC
!  output of photolysis rates in extra ) 
     LOGICAL    :: LCHEM_JOUT
!  Lightning emissions active  
     LOGICAL    :: LCHEM_LIGHT
!  Air craft emissions active  
     LOGICAL    :: LCHEM_ACNOX
!  NOX Family advection  
     LOGICAL    :: LCHEM_NOXADV
!    apply both O3 CBM4 and Cariolle in Stratopshere
     LOGICAL    :: LCHEM_STMA
!    use analysed ozone of ic in startosphere 
     LOGICAL    :: LCHEM_ANAO3
!   mass change in SL pressure fixer
    ! 1: after MF 2: before MF 3: troposphere after 4: troposphere before MF        
    REAL(KIND=JPRB)        :: SMASSCOR (300,4)  
!  surpress NOx in Stratopshere by setting it to zero  
    LOGICAL     :: LCHEM_0NOX
!  use CH4 analysis as IC for methane   
    LOGICAL     :: LCHEM_ANACH4
!  apply scvangening in convection, but not removal   
    LOGICAL     :: LCHEM_CONVSCAV
!  apply C-SHAPE NOx LI profile   
    LOGICAL     :: LCHEM_CSHAPE 
!  apply grid scaling in wet deposition   
    LOGICAL     :: LCHEM_WDFR 
!  apply htap setting   
    LOGICAL     :: LCHEM_HTAP 
!  year if pre-historic application (pre 2000)    
    INTEGER(KIND=JPIM) :: KCHEM_YEARPI 
! fixed CH4 value 
    REAL(KIND=JPRB) :: RCH4CONST  
! variable to select the solver type (CB05-chemistry)
    INTEGER(KIND=JPIM) :: KCHEM_SOLVE
! variable use chemistry o3 in radiation (need NGHGRAD=20,  LEPO3RA=true )
    LOGICAL :: LCHEM_O3RAD
! variable use prognostic aersol for photolysis and heterogenous uptake
    LOGICAL :: LCHEM_AEROI
!   arrays with of unused fields in extra arrays for IEXTR_EM, IEXTR_DD and IEXTR_WD 
    INTEGER(KIND=JPIM) :: IEXTR_FREE(3,160) 

!     NUCOCH1:   unit number for reading the carbon monoxide coefficient file 1
!     NUCOCH2:   unit number for reading the carbon monoxide coefficient file 2

    INTEGER(KIND=JPIM) :: NUCOCH1
    INTEGER(KIND=JPIM) :: NUCOCH2

!   number of coeficients for the linco scheme
    INTEGER(KIND=JPIM) :: NCHEM_LCOCOEF
!   version of the coeficient to read
    CHARACTER(LEN=5)   :: CHEM_LCOVERS
!   TRUE to have a mesospheric source
    LOGICAL             :: LCHEM_LCOMESO
!   climatological (True) or derived from the scheme coeficients (False) values for the  source 
    LOGICAL             :: LCHEM_LCOCSTCLIM
!   climatological relaxation time (in days)
    REAL(KIND=JPRB)     :: RCHEM_LCOTAUTOP
!   climatological relaxation value (in kg/kg)
    REAL(KIND=JPRB)     :: RCHEM_LCOCLIMTOP
!   TRUE to limit the CO tendency and concentration
    LOGICAL             :: LCHEM_LCOLIMIT
!   Coeficient to apply to the A1 coeficient of the scheme
    REAL(KIND=JPRB)     :: RCHEM_LCOCOEFA1

!     GRID POINT ARRAYS FOR CARBON MONOXYDE: DM-GLOBAL VERSIONS

    !REAL(KIND=JPRB),ALLOCATABLE:: TCO1D(:)
    REAL(KIND=JPRB),ALLOCATABLE:: TCO2DG(:,:)
    !REAL(KIND=JPRB),ALLOCATABLE:: TCO3DBG(:,:,:)
    REAL(KIND=JPRB),ALLOCATABLE:: TCOTOP(:)

!   apply ARPEGE-Climat chemistry specificities    
    LOGICAL             :: LCHEM_ARPCLIM
    
END TYPE TCHEM

!!TYPE(TCHEM), POINTER :: YRCHEM => NULL()

END MODULE YOMCHEM
