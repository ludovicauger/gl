MODULE TYPE_FPDSPHYS

! Purpose :
! -------
!    To define the user type "FPDSPHY" for the post-processing control :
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
!     - %LLLSM   : whether its horizontal interpolation should use the land-sea
!                  mask (T) or not (F)
!     - %LLMON   : whether its horizontal interpolation should be monotonic (T)
!                  or not (F)
!     - %IANO    : Indicator for the kind of field to interpolate
!                 0 = rough interpolation of the field
!                 1 = interpolation of an anomaly with respect to a reference, 
!                     whenever possible
!     - %ICOD   : an INTERNAL code number to localize a specific field among
!                 all fields
         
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
! Original : 2003-02-25
!-----------------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC FPDSPHY, GFP_SU, CTRL_GFP

TYPE FPDSPHY 
  INTEGER_M :: IGRIB
  INTEGER_M :: IBITS
  INTEGER_M :: INTER
  INTEGER_M :: IORDR
  INTEGER_M :: IANO
  INTEGER_M :: ICOD
  LOGICAL   :: LLLSM
  LOGICAL   :: LLMON
  LOGICAL   :: LLSRF
  CHARACTER(LEN=16) :: CLNAME
  CHARACTER(LEN=8)  :: CLPAIR
END TYPE FPDSPHY

CONTAINS

!-----------------------------------------------------------------------------

  TYPE(FPDSPHY) &
   & FUNCTION GFP_SU(KGRIB,KBITS,KNTER,KORDR,KANO,LDLSM,LDMON,LDSRF,CDNAME, &
   & CDPAIR)

! Purpose :
! -------
!    To set default values to the type

    INTEGER_M, INTENT(IN) :: KGRIB
    INTEGER_M, INTENT(IN) :: KBITS
    INTEGER_M, INTENT(IN) :: KNTER
    INTEGER_M, INTENT(IN) :: KORDR
    INTEGER_M, INTENT(IN) :: KANO
    LOGICAL,   INTENT(IN) :: LDLSM
    LOGICAL,   INTENT(IN) :: LDMON
    LOGICAL,   INTENT(IN) :: LDSRF
    CHARACTER(LEN=*), INTENT(IN) :: CDNAME
    CHARACTER(LEN=*), INTENT(IN) :: CDPAIR

    GFP_SU%IGRIB=KGRIB
    GFP_SU%IBITS=KBITS
    GFP_SU%INTER=KNTER
    GFP_SU%IORDR=KORDR
    GFP_SU%IANO =KANO
    GFP_SU%LLLSM=LDLSM
    GFP_SU%LLMON=LDMON
    GFP_SU%LLSRF=LDSRF
    GFP_SU%CLNAME=CDNAME
    GFP_SU%CLPAIR=CDPAIR
    GFP_SU%ICOD=0

  END FUNCTION GFP_SU

!-----------------------------------------------------------------------------

  SUBROUTINE CTRL_GFP(KCOD,KMAX,YGFP_X,YGFP_PHYDS)

    INTEGER_M,     INTENT(IN)    :: KMAX
    INTEGER_M,     INTENT(INOUT) :: KCOD
    TYPE(FPDSPHY), INTENT(INOUT) :: YGFP_X
    TYPE(FPDSPHY), INTENT(OUT)   :: YGFP_PHYDS(KMAX)

    YGFP_X%ICOD=KCOD

    IF (KCOD >= 0) THEN
      KCOD=KCOD+1
      YGFP_X%ICOD=KCOD
      IF (KCOD <= KMAX) THEN
        YGFP_PHYDS(KCOD)=YGFP_X
      ENDIF
    ENDIF

  END SUBROUTINE CTRL_GFP

END MODULE TYPE_FPDSPHYS
