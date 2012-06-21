      SUBROUTINE SUSATID

!**** SUBROUTINE SUSATID -  VARIOUS SATELLITE ID's

!        D. VASILJEVIC    ECMWF    07/09/1994

!**   PURPOSE
!     -------

!        VARIOUS SATELLITE ID's ARE DEFINED.

!**   INTERFACE
!     ---------

!        SUSATID IS CALLED BY

!**   METHOD
!     ------

!        VARIOUS SATELLITE ID's ARE DEFINED.

!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMSTID  , ONLY : NNOAA10T ,NNOAA10S ,NNOAA11T ,NNOAA11S ,
     &            NNOAA12T ,NNOAA12S ,NNOAA14T ,NNOAA14S ,NNDMSP8  ,
     &            NNDMSP9  ,NNDMSP10 ,NNDMSP11 ,NNDMSP12 ,NNDMSP14 ,
     &            CNOAA10T ,CNOAA10S ,CNOAA11T ,CNOAA11S ,CNOAA12T ,
     &            CNOAA12S ,CNOAA14T ,CNOAA14S ,CCDMSP8  ,CCDMSP9  ,
     &            CCDMSP10 ,CCDMSP11 ,CCDMSP12 ,CCDMSP14

#include "implic.h"

!*       1.         NOAA SATELLITES
!                   ---------------


!*          1.10    NOAA10

      NNOAA10T     =        208
      CNOAA10T     =  '     208'
      NNOAA10S     =        235
      CNOAA10S     =  '     235'

!*          1.11    NOAA11

      NNOAA11T     =        201
      CNOAA11T     =  '     201'
      NNOAA11S     =        236
      CNOAA11S     =  '     236'

!*          1.12    NOAA12

      NNOAA12T     =        202
      CNOAA12T     =  '     202'
      NNOAA12S     =        237
      CNOAA12S     =  '     237'

!*          1.14    NOAA14

      NNOAA14T     =        206
      CNOAA14T     =  '     206'
      NNOAA14S     =        239
      CNOAA14S     =  '     239'
!*
!-----------------------------------------------------------------------


!        2.         DMSP SATELLITES
!                   ---------------


!*          2.8     DMSP8

      NNDMSP8      =        202
      CCDMSP8      =  '     202'
!     NNDMSP8      =        206
!     CCDMSP8      =  '     206'

!*          2.9     DMSP9

      NNDMSP9      =        203
      CCDMSP9      =  '     203'

!*          2.10    DMSP10

      NNDMSP10     =        204
      CCDMSP10     =  '     204'

!*          2.11    DMSP11

      NNDMSP11     =        205
      CCDMSP11     =  '     205'

!*          2.12    DMSP12

      NNDMSP12     =        245
      CCDMSP12     =  '     245'

!*          2.14    DMSP14

      NNDMSP14     =        246
      CCDMSP14     =  '     246'
!*
!-----------------------------------------------------------------------


!        3.         RETURN
!                   ------

      RETURN
      END SUBROUTINE SUSATID
