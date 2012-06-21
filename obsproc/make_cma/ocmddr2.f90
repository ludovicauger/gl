      SUBROUTINE OCMDDR2(KSLOT  ,
     &                   PCMDDR2,KCMDDR2,KDDRLEN,KTABLE ,
     &                   KNOAA10,KNOAA11,KNOAA12,KNOAA14 )

!**** SUBROUTINE OCMDDR2 - CREATION OF OLD CMA SECOND DDR FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        OLD CMA SECOND DDR CREATION

!**   INTERFACE
!     ---------

!        CALL OCMDDR2(KSLOT  ,
!                     PCMDDR2,KCMDDR2,KDDRLEN,KTABLE ,
!                     KNOAA10,KNOAA11,KNOAA12,KNOAA14 )
!     WHERE:
!           KSLOT   = TIME SLOT INDEX
!           PCMDDR2 =
!           KCMDDR2 =
!           KDDRLEN =

!        OCMDDR2 IS CALLED BY OCMDDR

!     METHOD
!     ------

!        OLD CMA SECOND DDR IS DEFINED.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMOCMA  , ONLY : NMXROWS

#include "implic.h"
      REAL
     & PCMDDR2(KDDRLEN)

!-----------------------------------------------------------------------

      INTEGER
     & KCMDDR2(KDDRLEN)

     & ,KTABLE (NMXROWS)

!-----------------------------------------------------------------------

!*

!        1.       SECOND CMA DDR FORMAT (INTEGER SECTION)
!                 ---------------------------------------

#ifdef CRAY

!*          1.1   SET LENGTH OF SECOND DDR

      KCMDDR2(NOCM2LN)=  KDDRLEN

!*          1.2   SET LENGTH OF INTEGER SECTION

      KCMDDR2(NOCM2IL)=  30 + NLATM + 1

!*          1.3   LENGTH OF NEXT DDR

      KCMDDR2(NOCM2NL)=  0

!*          1.4   SET NUMBER OF NON-INTEGER SECTION

      KCMDDR2(NOCM2NI)=  2

!*          1.5   TYPE OF FIRST NON-INTEGER SECTION

      KCMDDR2(NOCM2T1)=  1

!*          1.6   TYPE OF SECOND NON-INTEGER SECTION

      KCMDDR2(NOCM2T2)=  3

!*          1.7   WORD NUMBER OF FIRST WORD OF NEXT NON-INTEGER SECTION

      KCMDDR2(NOCM2P1)= KCMDDR2(NOCM2IL) + 1

!*          1.8   WORD NUMBER OF FIRST WORD OF SECOND SECTOION

      KCMDDR2(NOCM2P2)= KCMDDR2(NOCM2P1) + 
     &                  ((NMXOCMDL-KCMDDR2(NOCM2IL))/2)+2

!*          1.9   FIRST WORD OF TABLE GIVING DATA RECORD LENGTHS

      KCMDDR2(NOCM2TB)=  31

!*          1.10  NUMBER OF CLEAR SATEM THICKNESS LAYERS

      KCMDDR2(NOCM2TL)=  NOCLESTL

!*          1.11  NUMBER OF CLOUDY SATEM THICKNESS LAYERS

      KCMDDR2(NOCM2TY)=  NOCLOSTL

!*          1.12  NUMBER OF MICROWAVE SATEM THICKNESS LAYERS

      KCMDDR2(NOCM2TM)=  NOMICSTL

!*          1.13  NO. SIMULATIONS PERFORMED

      KCMDDR2(NOCM2NS)=  NOSIMUL

!*          1.14  NO. OF THE FOLLOWING WORDS USED FOR STORING
!                 BIT LIST FOR WHICH SIMULATIONS THE ADD. DEPARTURE
!                 ARE SAVED

      KCMDDR2(NOCM2SD)=  10

!*          1.15  LIST

      DO J0 = NOCM2SD+1,KCMDDR2(NOCM2SD)+NOCM2SD
        KCMDDR2(J0) =  0
      ENDDO

!*          1.25  NOT DEFINED

      KCMDDR2(NOCM225)=  NMDIOCM

!*          1.26  NO. OF NOAA 10'S

      KCMDDR2(NOCM210)=  KNOAA10

!*          1.27  NO. OF NOAA 11'S

      KCMDDR2(NOCM211)=  KNOAA11

!*          1.28  NO. OF NOAA 12'S

      KCMDDR2(NOCM212)=  KNOAA12

!*          1.29  BODY LEN. (WITHOUT ADDITIONAL DEPARTURE WORDS)

      IF(LINCREM)      THEN
        KCMDDR2(NOCM2BL)  =  NOCMBLN -
     &   NRESUPD*(4+NODEPT)
      ELSE
        KCMDDR2(NOCM2BL)  =  NOCMBLN - NODEPT
      ENDIF

!*          1.30  COF ANALYSIS DATE AND TIME

      KCMDDR2(NOCM2DT)=  NMDIOCM

!*          1.31  LIST OF RECORD LENGTHS

      IPOINT    =    KCMDDR2(NOCM2TB)
      DO JRECLN  =   1     ,    NLATM+1
        KCMDDR2(JRECLN-1+IPOINT)      =  KTABLE(JRECLN)
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.       SECOND CMA DDR FORMAT (REAL SECTION)
!                 ------------------------------------


!*          2.1   NOT-DEFINED

      DO JUNUSD  =   KCMDDR2(NOCM2P1),KCMDDR2(NOCM2P2)-1
        PCMDDR2(JUNUSD)      =    RMDIOCM
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       SECOND CMA DDR FORMAT (CHARACTER SECTION)
!                 -----------------------------------------


!*          3.1   NOT-DEFINED

      DO JUNUSD  =   KCMDDR2(NOCM2P2),NMXOCMDL
        KCMDDR2(JUNUSD)      =    8H EMPTY
      ENDDO
#endif
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE OCMDDR2
