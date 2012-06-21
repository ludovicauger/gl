MODULE YOMIODSSA


#include "tsmbkind.h"

IMPLICIT NONE


!*     YOMIOD_SSA - I/O DEVICE NUMBERS
!     OBSPROC definitions

!     SAMI SAARINEN   ECMWF   29/11/95


!     NAME    TYPE     PURPOSE (typical value)
!     ----    ----     -----------------------

!     NDEVNULL  I      Output to /dev/null (60)
!     NULOUT    I      Error output channel, stderr (0)
!     NAMLIS    I      NAMELIST-input channel (4) [from OBSPROC]
!     NIN       I      General input channel, stdin  (5) [from OBSPROC]
!     NOUT      I      General output channel, stdout (6) [from OBSPROC]
!     NIOCMA    I      Input channel for observation CMA-file (pbio FILE ptr)
!      -"-      I      Output channel for observation CMA-file (pbio FILE ptr)
!     NIOGRIB   I      Array of field input channels (pbio FILE ptr)
!     (1)              First guess fields ("FG_FIELDS")
!     (2)              Orography & land/sea mask ("OROGRAPHY")
!     (3)              Snow depth from persistence analysis ("PERSISTENCE")
!     (4)              Snow depth climate of particular month ("CLIMATE")
!     NIOPLOT   I      Output channel for plotfile
!     NIOGEO    I      Output channel for Metview Geostat files

INTEGER_M, PARAMETER :: JP_MAX_NGRIB_FILES=10
INTEGER_M :: NDEVNULL
INTEGER_M :: NULOUT
INTEGER_M :: NIOCMA
INTEGER_M :: NIOGRIB(JP_MAX_NGRIB_FILES)
INTEGER_M :: NIOPLOT
INTEGER_M :: NIOGEO
CHARACTER*80 C_GRIB_FILE(JP_MAX_NGRIB_FILES)

!-----------------------------------------------------------------------

END MODULE YOMIODSSA
