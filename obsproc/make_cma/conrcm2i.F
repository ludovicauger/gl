      SUBROUTINE CONRCM2I(PREPORT,KREPORT)

!**** SUBROUTINE CONRCM2I - COVERT REAL PART OF CMA REPORT INTO
!                           INTEGER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REAL PART OF CMA REPORT CONVERSION INTO INTEGER

!**   INTERFACE
!     ---------

!        CALL CONRCM2I(PREPORT,KREPORT)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY

!        CONRCM2I IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        RTOI  - INTEGER TO REAL CONVERSION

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

!        1.             CONVERT REAL PART OF CMA REPORT INTO INTEGER
!                       --------------------------------------------


!*          1.1         CMA HEADER


!*          1.1.1       GET LEN. OF FIXED PART INTEGER SECTION

      CALL RTOI(PREPORT(NCMFHILN),KREPORT(NCMFHILN),1)

!*          1.1.2       FIXED PART

      INOS2INT = KREPORT(NCMFHILN)
      IPOSI    = NCMRLN
      IPOSR    = NCMRLN
      CALL RTOI(PREPORT(IPOSR),KREPORT(IPOSI),INOS2INT)

!*          1.1.3       OPTIONAL PART

      INOS2INT = KREPORT(NCMOHILN)
      IPOSI    = KREPORT(NCMHFLN ) + 1
      IPOSR    = KREPORT(NCMHFLN ) + 1
      CALL RTOI(PREPORT(IPOSR),KREPORT(IPOSI),INOS2INT)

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
        CALL RTOI(PREPORT(IPOSR),KREPORT(IPOSI),INOS2INT)

!*          1.2.3       BODY ENTRY RUN DEPENDENT PART

        INOS2INT = KREPORT(NCMBRIL ) 
        IPOSI    = J + KREPORT(NCMBFL  ) + 1
        IPOSR    = J + KREPORT(NCMBFL  ) + 1
        CALL RTOI(PREPORT(IPOSR),KREPORT(IPOSI),INOS2INT)

!*          1.2.4       BODY ENTRY TYPE DEPENDENT PART

        INOS2INT = KREPORT(NCMBTIL ) 
        IPOSI    = J + KREPORT(NCMBFL  ) + KREPORT(NCMBRL  ) + 1
        IPOSR    = J + KREPORT(NCMBFL  ) + KREPORT(NCMBRL  ) + 1
        CALL RTOI(PREPORT(IPOSR),KREPORT(IPOSI),INOS2INT)

!*          1.2.5       CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CONRCM2I
