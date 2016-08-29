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
MODULE YOMCHEM

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE
SAVE

! minimum value for chemistry tracer  
     REAL(KIND=JPRB), PARAMETER :: REPSCHEM = 1.0E-25_JPRB 

!   pointer to mass budget fields in extra array 

    INTEGER(KIND=JPIM),PARAMETER:: IEXTR_EM=1, IEXTR_DD=2, IEXTR_WD=3, IEXTR_CH=4, IEXTR_NG=5, IEXTR_FE=6
    INTEGER(KIND=JPIM),PARAMETER:: IEXTR_ROH=7,IEXTR_PH=8, IEXTR_ROH_TROP=9, IEXTR_CHEMX=10

TYPE :: TCHEM
     CHARACTER(LEN=10)    :: CHEM_SCHEME 
!  mass diagnostics switch  
     LOGICAL    :: LCHEM_DIA
!  mass diagnostics switch for specific chemistry budget  (OH PHOTO OH_TROP PHOTO_trop ) 
     LOGICAL    :: LCHEM_DIAC
!  output of photolysis rates in extra ) 
     LOGICAL    :: LCHEM_JOUT
!  depostion as part of diffusion flux  
     LOGICAL    :: LCHEM_DDFLX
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
    REAL(KIND=JPRB)        :: SMASSCOR (300)  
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
! fixed CH4 value 
    REAL(KIND=JPRB) :: RCH4CONST  
! variable tropopause (humidity)
    LOGICAL :: LCHEM_TROPO
!   arrays with of unused fields in extra arrays for IEXTR_EM, IEXTR_DD and IEXTR_WD 
    INTEGER(KIND=JPIM) :: IEXTR_FREE(3,160) 


END TYPE TCHEM

TYPE(TCHEM), POINTER :: YRCHEM => NULL()

END MODULE YOMCHEM
