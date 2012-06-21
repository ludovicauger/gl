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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIM, ONLY  : JPMXLE

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC fluxes_descriptor,&
 & TYPE_FLUX  

TYPE fluxes_descriptor
CHARACTER(LEN=4) :: CLPREF(JPMXLE+1)
CHARACTER(LEN=16) :: CLSUFF
INTEGER(KIND=JPIM) :: INUMLEV(JPMXLE+1)
INTEGER(KIND=JPIM) :: ILEV
INTEGER(KIND=JPIM) :: IPARITY
END TYPE fluxes_descriptor

!-----------------------------------------------------------------------

CONTAINS

TYPE(fluxes_descriptor) FUNCTION TYPE_FLUX(CDPREF,CDSUFF,KNUMLEV,KLEV,&
 & KPARITY)  

INTEGER(KIND=JPIM) :: KLEV
INTEGER(KIND=JPIM) :: KPARITY
INTEGER(KIND=JPIM) :: KNUMLEV(KLEV)
CHARACTER(LEN=*) :: CDPREF(KLEV)
CHARACTER(LEN=*) :: CDSUFF

INTEGER(KIND=JPIM) :: JI, ILEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FLUXES_TYPE:TYPE_FLUX',0,ZHOOK_HANDLE)
DO JI=1,KLEV
  ILEN=MIN(4,LEN(CDPREF(JI)))
  TYPE_FLUX%CLPREF(JI)=CDPREF(JI)(1:ILEN)
  TYPE_FLUX%INUMLEV(JI)=KNUMLEV(JI)
ENDDO
ILEN=MIN(16,LEN(CDSUFF))
TYPE_FLUX%CLSUFF=CDSUFF(1:ILEN)
TYPE_FLUX%ILEV=KLEV
TYPE_FLUX%IPARITY=KPARITY
IF (LHOOK) CALL DR_HOOK('FLUXES_TYPE:TYPE_FLUX',1,ZHOOK_HANDLE)

END FUNCTION TYPE_FLUX

!     ------------------------------------------------------------
END MODULE FLUXES_TYPE
