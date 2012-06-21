MODULE NEW_TYPES
!
! Version 2005.1118 by JD GRIL
!
#include "mykind.h"
!
  USE PARKIND1, ONLY : JPIM, JPRB
  USE EGGANGLES, ONLY : LOLA
  USE CONSTANTES_STANDART, ONLY : LNSTR, LENCH, LENNF
  IMPLICIT NONE

  TYPE STRING
     CHARACTER(LEN=LNSTR)                                    :: C
  END TYPE STRING

  TYPE RANGE_SS
     INTEGER(KIND=JPIM)                                      :: IS, IE, L
  END TYPE  RANGE_SS

  TYPE ARRAYDEF
     INTEGER(KIND=JPIM)                                      :: NDLON, NDGL, NDLUN, NDLUX, NDGUN, NDGUX, NBZONL, NBZONG
  END TYPE ARRAYDEF

  TYPE PROJPAR
     INTEGER(KIND=JPIM)                                      :: NSOTRP, NGIVO, NROTEQ
     REAL(KIND=JPRB)                                         :: EBETA, ERPK, ZCODIL 
  END TYPE PROJPAR

  TYPE DELTA
     REAL(KIND=JPRB)                                         :: ONX, ONY
  END TYPE DELTA

  TYPE GEOPAR
     TYPE(LOLA)                                              :: SW, NE, REF, ROT, CEN
     TYPE(DELTA)                                             :: EDEL
  END TYPE GEOPAR

  TYPE EGGXVAR
     TYPE(ARRAYDEF)                                          :: INDICES
     TYPE(PROJPAR)                                           :: PARAP
     TYPE(GEOPAR)                                            :: PARAG
  END TYPE EGGXVAR

  TYPE TRUNC
     INTEGER(KIND=JPIM)                                      :: NMSMAX, NSMAX
  END TYPE TRUNC

  TYPE HYBRIDE
     REAL(KIND=JPRB), DIMENSION(:), POINTER                  :: HYB
  END TYPE HYBRIDE

  TYPE DATE
     INTEGER(KIND=JPIM)                                      :: AA, MM, JJ, HH, MN, IUE, CE1, CE2, CE3, VMC1, VMC2
  END TYPE DATE

  TYPE FIELDS
     CHARACTER(LEN=LENCH)                                    :: NOMCH
     INTEGER(KIND=JPIM)                                      :: TAILLE, POSITION
     LOGICAL                                                 :: SPECTRAL
  END TYPE FIELDS

  TYPE FACAD
     INTEGER(KIND=JPIM)                                      :: KDOM, MS, NLEV, NBDAFI
     REAL(KIND=JPRB)                                         :: PREREF
     CHARACTER(LEN=LENNF)                                    :: CDIDEN
     CHARACTER(LEN=LENNF)                                    :: CNOMF
     TYPE(EGGXVAR)                                           :: VAREGG
     TYPE(TRUNC)                                             :: TRONC
     TYPE(DELTA)                                             :: EL, EW
     TYPE(HYBRIDE)                                           :: HA, HB
     TYPE(DATE)                                              :: DATEC
     TYPE(FIELDS), DIMENSION(:), POINTER                     :: CHAMP
  END TYPE FACAD

  TYPE XY_COORD
     INTEGER(KIND=JPIM)                                      :: X, Y
  END TYPE XY_COORD

  TYPE VALOUTEGGX
     TYPE(EGGXVAR)                                           :: VAREGG
     TYPE(LOLA), DIMENSION (:,:), POINTER                    :: PGE=>NULL(), PGN=>NULL()
     REAL(KIND=JPRB), DIMENSION(:,:), POINTER                :: PGM=>NULL()   
     !RMAX CONTIENT LA LONGITUDE ET LA LATITUDE MAXIMALES
     !RMIN CONTIENT LA LONGITUDE ET LA LATITUDE MINIMALES
     !RMXLAT CONTIENT LES INDICES DE LA LATITUDE MAXIMALE
     !RMXLON CONTIENT LES INDICES DE LA LONGITUDE MAXIMALE
     !RMNLAT CONTIENT LES INDICES DE LA LATITUDE MINIMALE
     !RMNLON CONTIENT LES INDICES DE LA LONGITUDE MINIMALE
     TYPE(LOLA)                                              :: RMAX, RMIN
     TYPE(XY_COORD)                                          :: RMXLAT, RMNLAT, RMXLON, RMNLON
  END TYPE VALOUTEGGX

  TYPE WUV
     CHARACTER(LEN=LENCH)                                    :: NAME, U, V
  END TYPE WUV
END MODULE NEW_TYPES
