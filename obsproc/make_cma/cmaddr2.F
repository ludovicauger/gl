      SUBROUTINE CMADDR2(KSLOT   ,
     &                   PCMDDR2 ,KCMDDR2 ,
     &                   KNSCLETH,KNSCLOTH,KNSMICTH,
     &                   KSATIDS ,KNOSATOB          )

!**** SUBROUTINE CMADDR2 - CREATION OF CMA SECOND DDR FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        CMA SECOND DDR CREATION

!**   INTERFACE
!     ---------

!        CALL CMADDR2(KSLOT   ,
!                     PCMDDR2 ,KCMDDR2 ,
!                     KNSCLETH,KNSCLOTH,KNSMICTH,
!                     KSATIDS ,KNOSATOB          )
!     WHERE:
!           KSLOT   = TIME SLOT INDEX
!           PCMDDR2 =
!           KCMDDR2 =
!           KNSCLETH=
!           KNSCLOTH=
!           KNSMICTH=
!           KSATIDS =
!           KNOSATOB=

!        CMADDR2 IS CALLED BY CMADDR

!     METHOD
!     ------

!        CMA SECOND DDR IS DEFINED.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXSATS  ,NMXDCL
      USE YOMCMDDR , ONLY : NLENCD2  ,NLEND2I  ,NLEND2R  ,NLEND2C  ,
     &            NCD2LN   ,NCD2NI   ,NCD2T1   ,NCD2T2   ,NCD2IL   ,
     &            NCD2LFS  ,NCD2LSS  ,NCD2LND  ,NCD2TL   ,NCD2TY   ,
     &            NCD2TM   ,NCD2SAI1 ,NCD2SAT1 ,NCD2SAI2 ,NCD2SAT2 ,
     &            NCD2SAI3 ,NCD2SAT3 ,NCD2SAI4 ,NCD2SAT4 ,NCD2SAI5 ,
     &            NCD2SAT5 ,NCD2SAI6 ,NCD2SAT6 ,NCD2NS   ,NCD2SD
      USE YOMNMCOD , ONLY : NREALSC  ,NCHARSC
      USE YOMNUMC  , ONLY : NMDI     ,RMDI

#include "implic.h"
      REAL
     & PCMDDR2(NMXDCL )

!-----------------------------------------------------------------------

      INTEGER
     & KCMDDR2(NMXDCL )

     & ,KSATIDS(NMXSATS) , KNOSATOB(NMXSATS)

!-----------------------------------------------------------------------

#ifdef F90
      character*4 :: CL_4H = '    '
#endif

!-----------------------------------------------------------------------

!*

!        1.       SECOND CMA DDR FORMAT (INTEGER SECTION)
!                 ---------------------------------------


!*          1.1   LEN. OF SECOND DDR

      KCMDDR2(NCD2LN  )=  NLENCD2

!*          1.2   NO. OF NON-INTEGER SECTIONS

      KCMDDR2(NCD2NI  )=  2

!*          1.3   TYPE OF FIRST NON-INTEGER SECTION

      KCMDDR2(NCD2T1  )=  NREALSC

!*          1.4   TYPE OF SECOND NON-INTEGER SECTION

      KCMDDR2(NCD2T2  )=  NCHARSC

!*          1.5   LEN. OF INTEGER SECTION

      KCMDDR2(NCD2IL  )=  NLEND2I

!*          1.6   LEN. OF FIRST NON-INTEGER SECTION

      KCMDDR2(NCD2LFS )=  NLEND2R

!*          1.7   LEN. OF SECOND NON-INTEGER SECTION

      KCMDDR2(NCD2LSS )=  NLEND2C

!*          1.8   LEN. OF NEXT DDR

      KCMDDR2(NCD2LND )=  0

!*          1.9   NO. OF CLEAR SATEM THICKNESS LAYERS

      KCMDDR2(NCD2TL  )=  KNSCLETH

!*          1.10  NO. OF CLOUDY SATEM THICKNESS LAYERS

      KCMDDR2(NCD2TY  )=  KNSCLOTH

!*          1.11  NO. OF MICROWAVE SATEM THICKNESS LAYERS

      KCMDDR2(NCD2TM  )=  KNSMICTH

!*          1.12  SATELLITE X ID.

      KCMDDR2(NCD2SAI1)=  KSATIDS ( 1)

!*          1.13  NO. OF SATELLITE X REPORTS PRESENT

      KCMDDR2(NCD2SAT1)=  KNOSATOB( 1)

!*          1.14  SATELLITE Y ID.

      KCMDDR2(NCD2SAI2)=  KSATIDS ( 2)

!*          1.15  NO. OF SATELLITE Y REPORTS PRESENT

      KCMDDR2(NCD2SAT2)=  KNOSATOB( 2)

!*          1.16  SATELLITE Z ID.

      KCMDDR2(NCD2SAI3)=  KSATIDS ( 3)

!*          1.17  NO. OF SATELLITE Z REPORTS PRESENT

      KCMDDR2(NCD2SAT3)=  KNOSATOB( 3)

!*          1.18  SATELLITE P ID.

      KCMDDR2(NCD2SAI4)=  KSATIDS ( 4)

!*          1.19  NO. OF SATELLITE P REPORTS PRESENT

      KCMDDR2(NCD2SAT4)=  KNOSATOB( 4)

!*          1.20  SATELLITE R ID.

      KCMDDR2(NCD2SAI5)=  KSATIDS ( 5)

!*          1.21  NO. OF SATELLITE R REPORTS PRESENT

      KCMDDR2(NCD2SAT5)=  KNOSATOB( 5)

!*          1.22  SATELLITE Q ID.

      KCMDDR2(NCD2SAI6)=  KSATIDS ( 6)

!*          1.23  NO. OF SATELLITE Q REPORTS PRESENT

      KCMDDR2(NCD2SAT6)=  KNOSATOB( 6)

!*          1.24  24-25 RESERVED

      DO JRES = 24 , 25
        KCMDDR2(JRES    )=  NMDI
      ENDDO

!*          1.26  NO. OF SIMULATIONS PERFORMED

      KCMDDR2(NCD2NS  )=  0

!*          1.27  NO. OF THE FOLLOWING WORDS USED TO STORE BIT MAP
!                 INDICATING ADDITIONAL DEPARTURS CREATED

      KCMDDR2(NCD2SD  )=  10

!*          1.28  28-NS BIT MAP

      IBS = NCD2SD+1
      IBE = IBS+KCMDDR2(NCD2SD  )-1
      DO JRES = IBS , IBE
        KCMDDR2(JRES    )=  0
      ENDDO

!*          1.NS  NS-1024 NOT DEFINED

      IST = KCMDDR2(NCD2SD  ) + NCD2SD + 1
      DO JRES = IST,KCMDDR2(NCD2IL  )
        KCMDDR2(JRES    )=  NMDI
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.       SECOND CMA DDR FORMAT (REAL SECTION)
!                 ------------------------------------


!*          2.1   1-1024 NOT-DEFINED

      IST = KCMDDR2(NCD2IL  )+1
      IEND= KCMDDR2(NCD2IL  )+KCMDDR2(NCD2LFS )
      DO JRES = IST , IEND
        PCMDDR2(JRES    )=  RMDI
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       SECOND CMA DDR FORMAT (CHARACTER SECTION)
!                 -----------------------------------------


!*          3.1   1-1024 NOT-DEFINED

      IST = KCMDDR2(NCD2IL  )+KCMDDR2(NCD2LFS )+1
      IEND= KCMDDR2(NCD2IL  )+KCMDDR2(NCD2LFS )+KCMDDR2(NCD2LSS )
      DO JRES = IST , IEND
#ifdef F90
        read(CL_4H,'(a4)') KCMDDR2(JRES    )
#else
        KCMDDR2(JRES    )=  4H
#endif
      ENDDO
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE CMADDR2
