MODULE YOMRFPDS



#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     DESCRIPTION OF AUXILARY FIELDS FOR HORIZONTAL POST-PROCESSING

! NFPVSO : number of climatological fields
! CFPVSO : ARPEGE field names of the climatological fields
! NRFPOS : total number of fields in RFPBUF

! MFPGMO : field pointer for output map factor
! MFPGNXO: field pointer for output X-component of rotation matrix
! MFPGNYO: field pointer for output Y-component of rotation matrix
! MFPLSMO: field pointer for output Land-sea mask
! MFPFISO: field pointer for output surface geopotential
! MFPCSTO: field pointer for output climatological surface temperature
! MFPCSWO: field pointer for output climatological relative surface moisture
! MFPSDO : field pointer for output climatological snow cover
! MFPRSTO: field pointer for output relaxation deep soil temperature
! MFPRSWO: field pointer for output relaxation deep soil moisture
! MFPDSTO: field pointer for output climatological deep soil temperature
! MFPDSWO: field pointer for output climatological relative deep soil moisture
! MFPALBO: field pointer for output Albedo
! MFPEMIO: field pointer for output Emissivity
! MFPDEVO: field pointer for output Standart deviation * g
! MFPVEGO: field pointer for output Vegetation
! MFPGZ0O: field pointer for output Z0*g
! MFPANIO: field pointer for output Anisotropy
! MFPDIRO: field pointer for output Direction
! MFPIVEGO : field pointer for output climatological type of vegetation
! MFPRSMINO: field pointer for output climatological stomatal minimum resistance
! MFPARGO  : field pointer for output climatological percentage of clay within soil
! MFPSABO  : field pointer for output climatological percentage of sand within soil
! MFPD2O   : field pointer for output climatological root depth
! MFPLAIO  : field pointer for output climatological leaf area index
! MFPZ0HO  : field pointer for output climatological roughness length for heat * g
! MFPBSRO  : field pointer for output climatological Z0 of orography (times g)
! MFPBAALO : field pointer for output climatological bareground albedo (old)
! MFPALSO  : field pointer for output climatological bare-ground albedo
! MFPALVO  : field pointer for output climatological vegetation albedo

CHARACTER*16 CFPVSO(JPOSVSO)
INTEGER_M :: NFPVSO
INTEGER_M :: NRFPOS
INTEGER_M :: MFPGMO
INTEGER_M :: MFPGNXO
INTEGER_M :: MFPGNYO
INTEGER_M :: MFPLSMO
INTEGER_M :: MFPFISO
INTEGER_M :: MFPCSTO
INTEGER_M :: MFPCSWO
INTEGER_M :: MFPSDO
INTEGER_M :: MFPRSTO
INTEGER_M :: MFPRSWO
INTEGER_M :: MFPDSTO
INTEGER_M :: MFPDSWO
INTEGER_M :: MFPALBO
INTEGER_M :: MFPEMIO
INTEGER_M :: MFPDEVO
INTEGER_M :: MFPVEGO
INTEGER_M :: MFPGZ0O
INTEGER_M :: MFPANIO
INTEGER_M :: MFPDIRO
INTEGER_M :: MFPIVEGO
INTEGER_M :: MFPRSMINO
INTEGER_M :: MFPARGO
INTEGER_M :: MFPSABO
INTEGER_M :: MFPD2O
INTEGER_M :: MFPLAIO
INTEGER_M :: MFPZ0HO
INTEGER_M :: MFPBSRO
INTEGER_M :: MFPBAALO
INTEGER_M :: MFPALSO
INTEGER_M :: MFPALVO

!     ------------------------------------------------------------------
END MODULE YOMRFPDS
