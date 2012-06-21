MODULE FULLPOS_TYPES

! Purpose :
! -------
!    To define the user type "FULLPOS_TYPE" for the post-processing control :
!     - %CLNAME : the ARPEGE field name,
!     - %LLSRF  : the kind of field : surface (.T.) or upper air (.F.)
!     - %IGRIB  : the GRIB code,
!     - %IBITS  : the number of bits for packing before writing out to file,
!     - %INTER  : the kind of horizontal interpolation
!                 (quadratic, bilinear, nearest point)
!     - %IORDR  : the horizontal derivative order of the field 
!                  0=scalar, 
!                  1=vector/U component,
!                 -1=vector/V component,
!                  2=horizontal derivative on vector quantity
!     - %CLPAIR : keyworkd for a pair of vector components or for a pair of
!                 any fields which cannot be computed independantly
!     - %LLGP   : the horizontal representation of the field :
!                  gridpoint (T) or spectral (F)
!     - %ISF    : Indicator for spectral computation :
!                 1 = spectral fit only
!                 2 = spectral fit + gaussian filter in the model spectral
!                     space
!                 3 = spectral fit + gaussian filter in the spectral space
!                     of homogenous resolution (stretched model only)
!     - %ZFK    : tuning coefficient for the gaussian filter in the model
!                 spectral space
!     - %ICOD   : an INTERNAL code number to localize a specific field among
!                 all fields
!     - %CLNIL  : the INTERNAL list of STEPO(5:5) configurations not working
!                 for this field
!     - %ILMOD  : an INTERNAL code number telling whether or not the field is
!                 primitive or not for the post-processing, and if so : 
!                 whether it is a surface field or not.
         
! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------
!    Fullpos technical & users guide.

! Author :
! ------
!    Ryad El Khatib *METEO-FRANCE* thanks to Mike Fisher *ECMWF*

! Modifications :
! -------------
! Original : 2000-08-18
! R. El Khatib : 01-03-28 Redefinition of QFPTYPE%ILED
! R. El Khatib : 03-02-05 Split module into FULLPOS_TYPEs + type_fprqdyns
!-----------------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC FULLPOS_TYPE, TFP_SU, CTRL_TFP

TYPE FULLPOS_TYPE 
  INTEGER_M :: IGRIB
  INTEGER_M :: IBITS
  INTEGER_M :: INTER
  INTEGER_M :: IORDR
  INTEGER_M :: ISF
  INTEGER_M :: ILMOD
  INTEGER_M :: ICOD
  REAL_B    :: ZFK
  LOGICAL   :: LLGP
  LOGICAL   :: LLSRF
  CHARACTER(LEN=16) :: CLNIL
  CHARACTER(LEN=16) :: CLNAME
  CHARACTER(LEN=8)  :: CLPAIR
END TYPE FULLPOS_TYPE

CONTAINS

!-----------------------------------------------------------------------------

  TYPE(FULLPOS_TYPE) FUNCTION TFP_SU &
   & (LDSRF,CDNAME,KGRIB,KBITS,KBITG,KNTER,LDGP,KSF,PFK,KORDR,CDPAIR)

! Purpose :
! -------
!    To set default values to the type

    CHARACTER(LEN=*), INTENT(IN) :: CDNAME
    CHARACTER(LEN=*), INTENT(IN) :: CDPAIR
    INTEGER_M, INTENT(IN) :: KGRIB
    INTEGER_M, INTENT(IN) :: KBITS
    INTEGER_M, INTENT(IN) :: KBITG
    INTEGER_M, INTENT(IN) :: KNTER
    INTEGER_M, INTENT(IN) :: KORDR
    INTEGER_M, INTENT(IN) :: KSF
    LOGICAL,   INTENT(IN) :: LDGP
    LOGICAL,   INTENT(IN) :: LDSRF
    REAL_B,    INTENT(IN) :: PFK

    TFP_SU%CLNAME=CDNAME
    TFP_SU%CLPAIR=CDPAIR
    TFP_SU%IGRIB=KGRIB
    TFP_SU%INTER=KNTER
    TFP_SU%IORDR=KORDR
    TFP_SU%LLGP=LDGP
    TFP_SU%LLSRF=LDSRF
    TFP_SU%ICOD=0
    TFP_SU%CLNIL=' '
    TFP_SU%ILMOD=0
    SELECT CASE (LDGP)
      CASE (.TRUE.)
        TFP_SU%ISF=0
        TFP_SU%ZFK=_ZERO_
        TFP_SU%IBITS=KBITG
      CASE DEFAULT
        TFP_SU%ISF=MAX(1,MIN(3,KSF))
        TFP_SU%ZFK=MAX(_ZERO_,PFK)
        TFP_SU%IBITS=KBITS
    END SELECT 

  END FUNCTION TFP_SU

!-----------------------------------------------------------------------------

  SUBROUTINE CTRL_TFP(YFP_X,KCOD,CDNIL,LDSF,YFP_DYNDS,KMAX)

! LDSF : .FALSE. to disable spectral filters.

    INTEGER_M,          INTENT(IN)    :: KMAX
    INTEGER_M,          INTENT(INOUT) :: KCOD
    TYPE(FULLPOS_TYPE), INTENT(INOUT) :: YFP_X
    TYPE(FULLPOS_TYPE), INTENT (OUT)  :: YFP_DYNDS(KMAX)
    LOGICAL,            INTENT(IN)    :: LDSF
    CHARACTER(LEN=*),   INTENT(IN)    :: CDNIL

    SELECT CASE (YFP_X%LLGP)
      CASE (.TRUE.)
        YFP_X%ISF=0
        YFP_X%ZFK=_ZERO_
      CASE DEFAULT
        SELECT CASE (LDSF)
          CASE (.TRUE.)
            YFP_X%ISF=MAX(1,MIN(3,YFP_X%ISF))
            YFP_X%ZFK=MAX(_ZERO_,YFP_X%ZFK)
          CASE DEFAULT
            YFP_X%ISF=MIN(1,YFP_X%ISF)
            YFP_X%ZFK=_ZERO_
        END SELECT 
    END SELECT

    YFP_X%CLNIL=CDNIL

    IF (KCOD >= 0) THEN
      KCOD=KCOD+1
      YFP_X%ICOD=KCOD
      IF (KCOD <= KMAX) THEN
        YFP_DYNDS(KCOD)=YFP_X
      ENDIF
    ENDIF

  END SUBROUTINE CTRL_TFP

END MODULE FULLPOS_TYPES
