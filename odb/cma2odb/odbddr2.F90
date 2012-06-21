SUBROUTINE ODBDDR2(KULOUT  ,KMDI    ,&
                  &KCMDDR2 ,PCMDDR2 ,KDDRMXL ,&
                  &KNSCLETH,KNSCLOTH,KNSMICTH)

!**** SUBROUTINE ODBDDR2 - CREATION OF ODB SECOND DDR FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        ODB SECOND DDR CREATION

!**   INTERFACE
!     ---------

!        CALL ODBDDR2(KULOUT  ,KMDI    ,
!                     KCMDDR2 ,PCMDDR2 ,KDDRMXL ,
!                     KNSCLETH,KNSCLOTH,KNSMICTH )
!     WHERE:
!           KULOUT  = I/O
!           KMDI    = INTEGER MISSING IND.
!           KCMDDR2 = ODB DDR2
!           PCMDDR2 = ODB DDR2
!           KDDRMXL = MAX. LEN. OF DDR
!           KNSCLETH= NO. OF CLEAR SATEM THICKNESS LAYERS (15)
!           KNSCLOTH= NO. OF CLOUDY SATEM THICKNESS LAYERS (15)
!           KNSMICTH= NO. OF MICROWAVE SATEM THICKNESS LAYERS (15)

!        ODBDDR2 IS CALLED BY ODBDDR

!     METHOD
!     ------

!        ODB SECOND DDR IS DEFINED.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMDDR , ONLY : NLENCD2  ,NLEND2I  ,NLEND2R  ,NLEND2C  ,&
            &NCD2LN   ,NCD2NI   ,NCD2T1   ,NCD2T2   ,NCD2IL   ,&
            &NCD2LFS  ,NCD2LSS  ,NCD2LND  ,NCD2TL   ,NCD2TY   ,&
            &NCD2TM   ,NCD2SAI1 ,NCD2SAT1 ,NCD2SAI2 ,NCD2SAT2 ,&
            &NCD2SAI3 ,NCD2SAT3 ,NCD2SAI4 ,NCD2SAT4 ,NCD2SAI5 ,&
            &NCD2SAT5 ,NCD2SAI6 ,NCD2SAT6 ,NCD2NS   ,NCD2SD
!USE YOMNMCOD , ONLY : NREALSC  ,NCHARSC
!USE YOMANCS  , ONLY : KMDI     ,RMDI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT
INTEGER_M :: KDDRMXL
INTEGER_M :: KNSCLETH
INTEGER_M :: KNSCLOTH
INTEGER_M :: KNSMICTH
INTEGER_M :: KMDI


!-----------------------------------------------------------------------

INTEGER_M ::KCMDDR2(KDDRMXL)
REAL_B ::   PCMDDR2(KDDRMXL)

!-----------------------------------------------------------------------

character*4 :: CL_4H = '    '

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBE, IBS, IEND, IST, JRES, JSIR, JPR


!-----------------------------------------------------------------------

!*

!        1.       SECOND ODB DDR FORMAT (INTEGER SECTION)
!                 ---------------------------------------


!*          1.1   LEN. OF SECOND DDR ! LOOK OK

KCMDDR2(NCD2LN  )=  NLENCD2

!*          1.2   NO. OF NON-INTEGER SECTIONS

KCMDDR2(NCD2NI  )=  2

!*          1.3   TYPE OF FIRST NON-INTEGER SECTION

!KCMDDR2(NCD2T1  )=  NREALSC
KCMDDR2(NCD2T1  )=  2

!*          1.4   TYPE OF SECOND NON-INTEGER SECTION

!KCMDDR2(NCD2T2  )=  NCHARSC
KCMDDR2(NCD2T2  )=  3

!*          1.5   LEN. OF INTEGER SECTION

KCMDDR2(NCD2IL  )=  NLEND2I ! (=1024)

!*          1.6   LEN. OF FIRST NON-INTEGER SECTION

KCMDDR2(NCD2LFS )=  NLEND2R ! (=1024)

!*          1.7   LEN. OF SECOND NON-INTEGER SECTION

KCMDDR2(NCD2LSS )=  NLEND2C ! (=1024)

!*          1.8   LEN. OF NEXT DDR

KCMDDR2(NCD2LND )=  0

!*          1.9   NO. OF CLEAR SATEM THICKNESS LAYERS

KCMDDR2(NCD2TL  )=  KNSCLETH ! (=15)

!*          1.10  NO. OF CLOUDY SATEM THICKNESS LAYERS

KCMDDR2(NCD2TY  )=  KNSCLOTH ! (=15)

!*          1.11  NO. OF MICROWAVE SATEM THICKNESS LAYERS

KCMDDR2(NCD2TM  )=  KNSMICTH ! (=15)

!*          1.12  SATELLITE ID's AND NO. OF REPORTS (NOT USED)

!DO JSIR = NCD2SAI1,NCD2SAT6
!  KCMDDR2(JSIR    )=  KMDI
!ENDDO

!*          1.24  24-25 RESERVED

DO JRES = 24 , 25
  KCMDDR2(JRES    )=  KMDI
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
  KCMDDR2(JRES    )=  KMDI
ENDDO
!*
!-----------------------------------------------------------------------

!        2.       SECOND ODB DDR FORMAT (REAL SECTION)
!                 ------------------------------------


!*          2.1   1-1024 NOT-DEFINED

IST = KCMDDR2(NCD2IL  )+1
IEND= KCMDDR2(NCD2IL  )+KCMDDR2(NCD2LFS )
DO JRES = IST , IEND
  PCMDDR2(JRES    )=  -ABS(KMDI)
ENDDO
!*
!-----------------------------------------------------------------------

!        3.       SECOND ODB DDR FORMAT (CHARACTER SECTION)
!                 -----------------------------------------


!*          3.1   1-1024 NOT-DEFINED

IST = KCMDDR2(NCD2IL  )+KCMDDR2(NCD2LFS )+1
IEND= KCMDDR2(NCD2IL  )+KCMDDR2(NCD2LFS )+KCMDDR2(NCD2LSS )
DO JRES = IST , IEND
  read(CL_4H,'(a4)') KCMDDR2(JRES    )
ENDDO
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------


RETURN
END SUBROUTINE ODBDDR2
