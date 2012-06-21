      SUBROUTINE CONICM2R(PREPORT,KREPORT)

!**** SUBROUTINE CONICM2R - COVERT INTEGER PART OF CMA REPORT INTO
!                           REAL

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        INTEGER PART OF CMA REPORT CONVERSION INTO REAL

!**   INTERFACE
!     ---------

!        CALL CONICM2R(PREPORT,KREPORT)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY

!        CONICM2R IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        ITOR  - INTEGER TO REAL CONVERSION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMHFLN  ,NCMFHILN ,
     &            NCMOHILN ,NCMBLN   ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTIL

#include "implic.h"
      REAL
     & PREPORT (NMXCRL  )

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXCRL  )
!*
!-----------------------------------------------------------------------

!        1.             CONVERT INTEGER PART OF CMA REPORT INTO REAL
!                       --------------------------------------------


!*          1.1         CMA HEADER


!*          1.1.1       FIXED PART

      INOS2INT = KREPORT(NCMFHILN)
      IPOSI    = NCMRLN
      IPOSR    = NCMRLN
      CALL ITOR(KREPORT(IPOSI),PREPORT(IPOSR),INOS2INT)

!*          1.1.2       OPTIONAL PART

      INOS2INT = KREPORT(NCMOHILN)
      IPOSI    = KREPORT(NCMHFLN ) + 1
      IPOSR    = KREPORT(NCMHFLN ) + 1
      CALL ITOR(KREPORT(IPOSI),PREPORT(IPOSR),INOS2INT)

!*          1.2         BODY

      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))

!*          1.2.1       LOOP OVER BODY ENTRIES

      DO J = ISTART,IEND,ISKIP

!*          1.2.2       BODY ENTRY FIXED PART

        INOS2INT = KREPORT(NCMBFIL )
        IPOSI    = J + 1
        IPOSR    = J + 1
        CALL ITOR(KREPORT(IPOSI),PREPORT(IPOSR),INOS2INT)

!*          1.2.3       BODY ENTRY RUN DEPENDENT PART

        INOS2INT = KREPORT(NCMBRIL ) 
        IPOSI    = J + KREPORT(NCMBFL  ) + 1
        IPOSR    = J + KREPORT(NCMBFL  ) + 1
        CALL ITOR(KREPORT(IPOSI),PREPORT(IPOSR),INOS2INT)

!*          1.2.4       BODY ENTRY TYPE DEPENDENT PART

        INOS2INT = KREPORT(NCMBTIL ) 
        IPOSI    = J + KREPORT(NCMBFL  ) + KREPORT(NCMBRL  ) + 1
        IPOSR    = J + KREPORT(NCMBFL  ) + KREPORT(NCMBRL  ) + 1
        CALL ITOR(KREPORT(IPOSI),PREPORT(IPOSR),INOS2INT)

!*          1.2.5       CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CONICM2R
