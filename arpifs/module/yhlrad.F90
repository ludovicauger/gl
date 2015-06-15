! Library:phys $Id: yhlrad.F90 6365 2008-11-10 15:30:00Z towil $

MODULE YHLRAD

USE PARKIND1  ,ONLY : JPIM, JPRB 

IMPLICIT NONE
SAVE

!     Purpose:
!     --------

!     VARIABLES FOR THE HIRLAM RADIATION SCHEME.
!     THIS MODULE REPLACES HIRLAM'S COMRAD.inc.

!     IT CONTAINS THE FORMER COMMON BLOCKS
!        - COMRAD
!        - COMRAD2
!        - COMREFF


!     Modifications:
!     --------------
!     02-Jun-2005 S.Niemela       Original version for ARPEGE/IFS/ALADIN.      
!                              a) mtabm moved to SUHLRAD
!                              b) csur2  not used --> removed.
!                                 cetyp  not used --> removed.
!                                 chybcr not used --> removed.
!                                 remx   not used --> removed. 
!                                 cemc1  not used --> removed.
!                                 cemc2  not used --> removed.

!     03-Oct-2005 S.Niemela    a) ceqt not needed in YHLRAD
!                                 ---> removed.
!                              b) Some parameters not used by HLRADIA.
!                                 List of removed:
!                                 c10e,cem1,cem2,cem3,cem4,ctrmin

!     19-Oct-2005 S.Niemela    a) sa,cosd,sind removed from YHLRAD
!     End modifications
!     ------------------------------------------------------

! ntabm         :
! cqpmin        :  Minimum water path length.
! cpat          :  Scaling factor involved in calculating water
!                  path in cm of precipitable water.
! ckilgr        :  Conversion factor from kilo to gram.
! csur1,csur3   :  Emission constants for surface flux calculations. 
! cosmin        :  constant used in shortwave radiation.
! cdegr         :  constant used in shortwave radiation.
! cpatsh        :  constant used in shortwave radiation.
! caadry        :  constant used in shortwave radiation.
! caahum        :  constant used in shortwave radiation.
! cbbdry        :  constant used in shortwave radiation.
! cbbhum        :  constant used in shortwave radiation.
! csac          :  constant used in shortwave radiation.
! cfrac1        :  emissivity constant.
! cfrac2        :  emissivity constant.
! caak          :
! cask          :
! cpf           :
! cpc           :  Coefficient associated with cooling rate below clouds.
! cpsref        :  Reference pressure (Pa).
! cdpsur        :
! crefrad       :
! shtab(1:NLEV) :  Table applied in humid clear air absorbtion.

! cqco2         :  Carbon dioxide mass mixing ratio.
! ceml[1-4]     :  Water vapor line (&p-type continuum). 
!                  emissivity parameters.
! cpate and,
! ceme[1-5][a-b]:  Water vapor e-type continuum emissivity parameters.
! cpatc and,
! cemc[1-4][a-b]:  Carbon dioxide emissivity parameters.
! ca[1-5]       :  Coefficients for water vapour line and 
!                  continuum absorption overlap factor.
! cb[1-5]       :  Coefficients for water vapour and carbon dioxide 
!                  overlap factor.
! cemadd        :  Contribution of other factors than H2O line absorption
!                  to single-layer clear-sky emissivity.


! Following parameters are needed in definition of 
! the effective radius parameterization.

! cmmy, remn, creland, cresea, b10a, b10b, b11, b12, b13a, b13b,
! b14, a1, a2, a3

! ---------------
! HIRLAM'S COMRAD
! ---------------
INTEGER(KIND=JPIM) :: NTABM
REAL(KIND=JPRB) :: CQPMIN
REAL(KIND=JPRB) :: CPAT
REAL(KIND=JPRB) :: CKILGR
REAL(KIND=JPRB) :: CSUR1
REAL(KIND=JPRB) :: CSUR3
REAL(KIND=JPRB) :: COSMIN
REAL(KIND=JPRB) :: CDEGR
REAL(KIND=JPRB) :: CPATSH
REAL(KIND=JPRB) :: CAADRY
REAL(KIND=JPRB) :: CAAHUM
REAL(KIND=JPRB) :: CBBDRY
REAL(KIND=JPRB) :: CBBHUM
REAL(KIND=JPRB) :: CSAC
REAL(KIND=JPRB) :: CFRAC1
REAL(KIND=JPRB) :: CFRAC2
REAL(KIND=JPRB) :: CAAK
REAL(KIND=JPRB) :: CASK
REAL(KIND=JPRB) :: CPF
REAL(KIND=JPRB) :: CPC
REAL(KIND=JPRB) :: CPSREF
REAL(KIND=JPRB) :: CDPSUR
REAL(KIND=JPRB) :: CREFRAD
REAL(KIND=JPRB),ALLOCATABLE :: SHTAB(:)

! ----------------
! HIRLAM'S COMRAD2
! ----------------
REAL(KIND=JPRB) :: CQCO2
REAL(KIND=JPRB) :: CEML1
REAL(KIND=JPRB) :: CEML2
REAL(KIND=JPRB) :: CEML3
REAL(KIND=JPRB) :: CEML4
REAL(KIND=JPRB) :: CPATE
REAL(KIND=JPRB) :: CEME1A
REAL(KIND=JPRB) :: CEME2A
REAL(KIND=JPRB) :: CEME1B
REAL(KIND=JPRB) :: CEME2B
REAL(KIND=JPRB) :: CEME3B
REAL(KIND=JPRB) :: CEME4B
REAL(KIND=JPRB) :: CEME5B
REAL(KIND=JPRB) :: CPATC
REAL(KIND=JPRB) :: CEMC1A
REAL(KIND=JPRB) :: CEMC2A
REAL(KIND=JPRB) :: CEMC3A
REAL(KIND=JPRB) :: CEMC1B
REAL(KIND=JPRB) :: CEMC2B
REAL(KIND=JPRB) :: CEMC3B
REAL(KIND=JPRB) :: CEMC4B
REAL(KIND=JPRB) :: CA1
REAL(KIND=JPRB) :: CA2
REAL(KIND=JPRB) :: CA3
REAL(KIND=JPRB) :: CA4
REAL(KIND=JPRB) :: CA5
REAL(KIND=JPRB) :: CB1
REAL(KIND=JPRB) :: CB2
REAL(KIND=JPRB) :: CB3
REAL(KIND=JPRB) :: CB4
REAL(KIND=JPRB) :: CB5
REAL(KIND=JPRB) :: CEMADD

! ----------------
! HIRLAM'S COMREFF
! ----------------
REAL(KIND=JPRB) :: CMMY
REAL(KIND=JPRB) :: REMN
REAL(KIND=JPRB) :: CRELAND
REAL(KIND=JPRB) :: CRESEA
REAL(KIND=JPRB) :: B10A
REAL(KIND=JPRB) :: B10B
REAL(KIND=JPRB) :: B11
REAL(KIND=JPRB) :: B12
REAL(KIND=JPRB) :: B13A
REAL(KIND=JPRB) :: B13B
REAL(KIND=JPRB) :: B14
REAL(KIND=JPRB) :: A1
REAL(KIND=JPRB) :: A2
REAL(KIND=JPRB) :: A3

END MODULE YHLRAD
