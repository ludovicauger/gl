      SUBROUTINE ATOVSOHD(KOBTYP ,KCDTYP  ,KOBSQNO ,KCDSQNO,
     &                    KHEADER,PHEADER ,KHEADERL,
     &                    KINSPEC,KREVENT2,
     &                    PSOLEL ,PSCHAN  ,PSDPT   ,PSATLOC ,PVERSI1,
     &                    POZON  ,PVERSI2 ,PPRES1  ,PCLCOV  ,PVERSI3,
     &                    PLSQUA ,PHEILS  ,PSKINT  ,PPRES2  ,PVERSI4 )

!**** SUBROUTINE ATOVSOHD - FILL UP CMA'S ATOVS REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA ATOVS REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL ATOVSOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                      KHEADER ,PHEADER ,KHEADERL,
!                      KINSPEC ,KREVENT2,
!                      PSOLEL ,PSCHAN  ,PSDPT   ,PSATLOC ,PVERSI1,
!                      POZON  ,PVERSI2 ,PPRES1  ,PCLCOV  ,PVERSI3,
!                      PLSQUA ,PHEILS  ,PSKINT  ,PPRES2  ,PVERSI4 )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           KREVENT2= REP. EVENTS (PART 2)
!           PSOLEL  = SOLAR ELEVATION
!           PSCHAN  = SATELLITE CHANNEL(S) USED IN COMPUTATION
!           PSDPT   = SATELLITE DATA PROCESSING TECHNIQUE USED
!           PSATLOC = SATELLITE LOCATION COUNTER
!           PVERSI1 = VERTICAL SIGNIFICANCE
!           POZON   = OZON
!           PVERSI2 = VERTICAL SIGNIFICANCE
!           PPRES1  = PRESSURE
!           PCLCOV  = CLOUD COVER
!           PVERSI3 = VERTICAL SIGNIFICANCE
!           PLSQUA  = LAND/SEA QUALIFIER
!           PHEILS  = HEIGHT OF LAND SURFACE
!           PSKINT  = SKIN TEMPERATURE
!           PPRES2  = PRESSURE
!           PVERSI4 = VERTICAL SIGNIFICANCE

!        ATOVSOHD IS CALLED BY SUBROUTINE HIRATOIN

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : LATOVOH  ,LATPASS
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2  ,NCMSOE   ,
     &            NCMCHU   ,NCMDPT   ,NCMSLC   ,NCMVS1   ,NCMOZO   ,
     &            NCMVS2   ,NCMPP1   ,NCMCLC   ,NCMVS3   ,NCMLSQ   ,
     &            NCMHLS   ,NCMSKT   ,NCMPP2   ,NCMVS4
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PHEADER(KHEADERL)

!-----------------------------------------------------------------------

      INTEGER
     & KHEADER(KHEADERL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             ATOVS OBSERVATION HEADER (OPTIONAL PART)
!                       ----------------------------------------

      IOFF                  = NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

      IINSWR                = IOFF + NCMINS(KCDSQNO,KOBSQNO)
      KHEADER(IINSWR )      = KINSPEC

!*          1.2         REPORT's EVENTS 2

      IREV2WR               = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
      KHEADER(IREV2WR)      = KREVENT2

!*          1.3         PASSED ON PARAMETERS

      IF(LATOVOH)        THEN
        IF(LATPASS)        THEN

!*          1.3.1       SOLAR ELEVATION

          PHEADER(IOFF+NCMSOE ) = PSOLEL

!*          1.3.2       SATELLITE CHANNEL(S) USED IN COMPUTATION

          PHEADER(IOFF+NCMCHU ) = PSCHAN

!*          1.3.3       SATELLITE DATA PROCESSING TECHNIQUE USED

          PHEADER(IOFF+NCMDPT ) = PSDPT

!*          1.3.4       SATELLITE LOCATION COUNTER

          PHEADER(IOFF+NCMSLC ) = PSATLOC

!*          1.3.5       VERTICAL SIGNIFICANCE 1

          PHEADER(IOFF+NCMVS1 ) = PVERSI1

!*          1.3.6       OZON

          PHEADER(IOFF+NCMOZO ) = POZON

!*          1.3.7       VERTICAL SIGNIFICANCE 2

          PHEADER(IOFF+NCMVS2 ) = PVERSI2

!*          1.3.8       PRESSURE 1

          PHEADER(IOFF+NCMPP1 ) = PPRES1

!*          1.3.9       CLOUD COVER

          PHEADER(IOFF+NCMCLC ) = PCLCOV

!*          1.3.10      VERTICAL SIGNIFICANCE 3

          PHEADER(IOFF+NCMVS3 ) = PVERSI3

!*          1.3.11      LAND/SEA QUALIFIER

          PHEADER(IOFF+NCMLSQ ) = PLSQUA

!*          1.3.12      HEIGHT OF LAND SURFACE

          PHEADER(IOFF+NCMHLS ) = PHEILS

!*          1.3.13      SKIN TEMPERATURE

          PHEADER(IOFF+NCMSKT ) = PSKINT

!*          1.3.14      PRESSURE 2

          PHEADER(IOFF+NCMPP2 ) = PPRES2

!*          1.3.15      VERTICAL SIGNIFICANCE 4

          PHEADER(IOFF+NCMVS4 ) = PVERSI4
        ENDIF

!*          1.4         THE TEST TO BE ADDED (IF ANY) AT RUN TIME

      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE ATOVSOHD
