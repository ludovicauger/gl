MODULE FLUXES_TYPE

!     Purpose.
!     --------
!      To define the descriptors of families of model fluxes.
!      "fluxes_descriptor" describes :
!      - the "FA" prefix name
!      - the "FA" suffix name
!      - the model level/interlevel value corresponding to the "FA" level/interlevel value
!      - the total number of levels
!      - the vectorial parity

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 2001-01-09

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIM, ONLY  : JPMXLE

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC fluxes_descriptor,&
     & TYPE_FLUX

TYPE fluxes_descriptor
  CHARACTER(LEN=4) :: CLPREF(JPMXLE+1)
  CHARACTER(LEN=16) :: CLSUFF
  INTEGER_M :: INUMLEV(JPMXLE+1)
  INTEGER_M :: ILEV
  INTEGER_M :: IPARITY
END TYPE fluxes_descriptor

!-----------------------------------------------------------------------

CONTAINS

  TYPE(fluxes_descriptor) FUNCTION TYPE_FLUX(CDPREF,CDSUFF,KNUMLEV,KLEV,&
   &KPARITY)

    INTEGER_M :: KLEV
    INTEGER_M :: KPARITY
    INTEGER_M :: KNUMLEV(KLEV)
    CHARACTER(LEN=4) :: CDPREF(KLEV)
    CHARACTER(LEN=16) :: CDSUFF

    TYPE_FLUX%CLPREF(1:KLEV)=CDPREF(1:KLEV)
    TYPE_FLUX%CLSUFF=CDSUFF
    TYPE_FLUX%INUMLEV(1:KLEV)=KNUMLEV(1:KLEV)
    TYPE_FLUX%ILEV=KLEV
    TYPE_FLUX%IPARITY=KPARITY

  END FUNCTION TYPE_FLUX

!     ------------------------------------------------------------
END MODULE FLUXES_TYPE
