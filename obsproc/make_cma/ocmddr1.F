      SUBROUTINE OCMDDR1(KSLOT  ,
     &                   PCMDDR1,KCMDDR1,KDDRLEN,
     &                   KTOTOB ,KNONTOV,KSCAOB ,KTOTLN,
     &                   KNODATR,KMXDARL,KMXREPL        )

!**** SUBROUTINE OCMDDR1 - OLD CMA FIRST DDR CREATION

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        SET OLD CMA FIRST DDR

!**   INTERFACE
!     ---------

!        CALL OCMDDR1(KSLOT  ,
!                     PCMDDR1,KCMDDR1)
!     WHERE:
!           KSLOT   = TIME SLOT INDEX
!           PCMDDR1 = CMA DDR1
!           KCMDDR1 = CMA DDR1

!        OCMDDR1 IS CALLED BY OCMDDR

!     METHOD
!     ------

!        OLD CMA FIRST DDR IS SET.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NODEPT   ,NRESUPD  ,NUSDUPD
      USE YOMOCMA  , ONLY : NPREOBVN ,NLATM    ,NMXOCMDL
      USE YOMOCMAF , ONLY : NOCM1LN  ,NOCM1IL  ,NOCM1NL  ,NOCM1NI  ,
     &            NOCM1TY  ,NOCM1P1  ,NOCM1CT  ,NOCM1CD  ,NOCM1OT  ,
     &            NOCM1OD  ,NOCM1NS  ,NOCM1OP  ,NOCM1FT  ,NOCM1FD  ,
     &            NOCM101  ,NOCM1ND  ,NOCM1DR  ,NOCM1LD  ,NOCM1MR  ,
     &            NOCM1RM  ,NOCM1NR  ,NOCM1SL  ,NOCM1SQ  ,NOCM1NF  ,
     &            NOCM1TM  ,NOCM1TO  ,NOCM1NT  ,NOCM1AL  ,NOCM1NC  ,
     &            NOCM1SC  ,NOCM1PV  ,NOHEACM
      USE YOMGLP   , ONLY : LINCREM  ,NANDAT   ,NANTIM   ,NOTSL    ,
     &            NOCMA    ,NTIMSL   ,NCENHO
      USE YOMNUMC  , ONLY : NMDIOCM
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PCMDDR1(KDDRLEN      )

!-----------------------------------------------------------------------

      INTEGER
     & KCMDDR1(KDDRLEN      )

      integer jtime(8)

!-----------------------------------------------------------------------

!*


!                 FIRST OLD CMA DDR FORMAT (INTEGER SECTION)
!                 ------------------------------------------


!*          1.1   FIRST DDR LEN.

      KCMDDR1(NOCM1LN)=  KDDRLEN

!*          1.2   SET LENGTH OF INTEGER SECTION

      KCMDDR1(NOCM1IL)=  30

!*          1.3   LENGTH OF NEXT DDR

      KCMDDR1(NOCM1NL)=  KDDRLEN

!*          1.4   SET NUMBER OF NON-INTEGER SECTION

      KCMDDR1(NOCM1NI)=  1

!*          1.5   SET TYPE OF NON-INTEGER SECTION

      KCMDDR1(NOCM1TY)=  3

!*          1.6   WORD NUMBER OF FIRST WORD OF NEXT SECTION

      KCMDDR1(NOCM1P1)=  31

!*          1.7   DDR CREATION TIME

!--   Although this option is obsolescent, we introduce this change
!       for consistency reasons (see also "cmaddr1.F")
!--   Thanks to a hint provided by Jean-Francois Estrade (Wed, 24 Sep 97 16:24)
      CALL DATE_AND_TIME (values=JTIME)

!     CALL CLOCK(HTIME )
!     WRITE(CLTIM  ,'(A8)') HTIME
!     CLTIME           =  CLTIM  (1:2)//CLTIM  (4:5)//CLTIM  (7:8)
!     READ (CLTIME ,'(I6)') KCMDDR1(NOCM1CT)

      ICRETIM=JTIME(5)*10000+JTIME(6)*100+JTIME(7)
      KCMDDR1(NOCM1CT) = ICRETIM

!*          1.8   DDR CREATION DATE

!     CALL DATE (HDATE)
!     WRITE(CLDAT  ,'(A8)') HDATE
!     CLDATE            =  CLDAT  (7:8)//CLDAT  (1:2)//CLDAT  (4:5)
!     READ (CLDATE ,'(I6)') KCMDDR1(NOCM1CD)

      ICREDAT=JTIME(1)*10000+JTIME(2)*100+JTIME(3)
      KCMDDR1(NOCM1CD) = ICREDAT

!*          1.9   OBSERVATION TIME (TIME OF MIDDLE OF OBSERVATION
!                 PERIOD IN OBSERVATION TIME UNITS)

      IRET   = 0
      ICNDAY = IYMD2CD(NANDAT,IRET)
      IF(IRET.NE.0)     THEN
        WRITE(NOUT,'(''0OCMDDR1; ERROR: '',I10,
     &               '' IN IYMD2CD'')') IRET
        CALL ENDRUN
      ENDIF
      IMULT  = 100*100
      IF(NTIMSL.LE.NCENHO)     THEN
        ITIME = NANTIM + (KSLOT-1)*NTIMSL*IMULT - (NCENHO-1)*IMULT
      ELSE
        ITIME = NANTIM + (KSLOT-1)*NTIMSL*IMULT
      ENDIF
 1901 CONTINUE
      IF(ITIME.GE.240000.OR.ITIME.LT.0)   THEN
        IF(ITIME.GE.240000)   THEN
          ICNDAY = ICNDAY + 1
          ITIME  = ITIME - 240000
          GO TO 1901
        ENDIF
        IF(ITIME.LT.0)   THEN
          ICNDAY = ICNDAY - 1
          ITIME  = ITIME + 240000
          GO TO 1901
        ENDIF
      ENDIF
      IRET   = 0
      IDATE = ICD2YMD(ICNDAY,IRET)
      IF(IRET.NE.0)     THEN
         WRITE(NOUT,'(''0OCMDDR1; ERROR: '',I10,
     &                '' IN ICD2YMD'')') IRET
         CALL ENDRUN
      ENDIF
      ITIME = (ITIME/(100*100))*60
      KCMDDR1(NOCM1OT)   =   ITIME


!*          1.10  OBSERVATION DATE (DATE OF MIDDLE OF OBSERVATION
!                 PERIOD)

      KCMDDR1(NOCM1OD)=   IDATE

!*          1.11  NUMBER OF SECONDS PER OBSERVATION UNIT (OBSERVATION
!                 TIME UNIT IS MINUTE)

      KCMDDR1(NOCM1NS)=  60

!*          1.12  LENGTH OF OBSERVATION PERIOD (IN TIME UNITS)

      IF(NTIMSL.GT.1)   THEN
        KCMDDR1(NOCM1OP)   =   (NTIMSL-1)*60
      ELSE
        KCMDDR1(NOCM1OP)   =    NTIMSL   *60
      ENDIF

!*          1.13  ANALYSIS TIME

      KCMDDR1(NOCM1FT)=  NANTIM

!*          1.14  ANALYSIS DATE

      KCMDDR1(NOCM1FD)=  NANDAT - (NANDAT/1000000)*1000000

!*          1.15  NO. OF ADDITIONAL DEPARTURES/RESERVED UPDATES/USED
!                 UPDATES

      KCMDDR1(NOCM101)= NODEPT
      IF(LINCREM)    THEN
        IUSDUPD = NUSDUPD
        IF(NUSDUPD.EQ.-1) IUSDUPD = 0
        KCMDDR1(NOCM101)=  KCMDDR1(NOCM101) + NRESUPD*  1000
!        KCMDDR1(NOCM101)=  KCMDDR1(NOCM101) + NUSDUPD*100000
        KCMDDR1(NOCM101)=  KCMDDR1(NOCM101) + IUSDUPD*100000
      ENDIF

!*          1.16  NUMBER OF DDRS

      KCMDDR1(NOCM1ND)=  2

!*          1.17  NUMBER OF DATA RECORDS

      KCMDDR1(NOCM1DR)=  KNODATR

!*          1.18  MAX. LENGTH OF DDR

      KCMDDR1(NOCM1LD)=  NMXOCMDL

!*          1.19  MAX. LENGTH OF DATE RECORD

      KCMDDR1(NOCM1MR)=  KMXDARL

!*          1.20  MAX. LENGTH OF REPORT

      KCMDDR1(NOCM1RM)=  KMXREPL

!*          1.21  MAX. NUMBER OF RECORDS

      KCMDDR1(NOCM1NR)=  NLATM + 1

!*          1.22  NO. OF ADDITIONA OBS. DEP. IN CMA
!                 (FREE SLOT NUMBER IN COF CASE)

      KCMDDR1(NOCM1SL)=  0

!*          1.23  CMA FILE SEQUNCE NUMBER

      KCMDDR1(NOCM1SQ)=  KSLOT

!*          1.24  TOTAL NO. OF CMA FILES

      KCMDDR1(NOCM1NF)=  NOCMA

!*          1.25  NO. OF TIME SLOTS

      KCMDDR1(NOCM1TM)=  NOTSL

!*          1.26  TOTAL NO. OF OBSERVATIONS

      KCMDDR1(NOCM1TO)=  KTOTOB

!*          1.27  TOTAL NUMBER OF NON-TOVS OBS.

      KCMDDR1(NOCM1NT)=  KNONTOV

!*          1.28  ACTUAL LENGTH OF CMA

      KCMDDR1(NOCM1AL)=  KTOTLN

!*          1.29  CMA HEADER LEN.

      KCMDDR1(NOCM1NC)=  NOHEACM

!*          1.30  TOTAL NO. OF SCAT. DATA

      KCMDDR1(NOCM1SC)=  KSCAOB

!*          1.31  NOT USED INTEGER SECTION WORDS

      DO J0 = 31 , KCMDDR1(NOCM1IL) - 1
        KCMDDR1(J0)=  NMDIOCM
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       FIRST CMA DDR FORMAT (CHARACTER SECTION)
!                 -----------------------------------------

      IOFF = KCMDDR1(NOCM1P1) - 1

!*          3.1   PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NOCM1PV)=  NPREOBVN

!*          3.2   EXPERIMENT NAME (FIRST PART)

#ifdef OCMA
      KCMDDR1(IOFF+NOCM1EN1)=  8H
#endif

!*          3.3   EXPERIMENT NAME (SECOND PART)

#ifdef OCMA
      KCMDDR1(IOFF+NOCM1EN2)=  8H   
#endif

!*          3.4   SET THE REST OF THE CHARACTER SECTION TO EMPTY

#ifdef OCMA
      DO JEMPTY   =   KCMDDR1(NOCM1P1)+NOCM1EN2,NMXOCMDL
        KCMDDR1(JEMPTY)=  8H EMPTY
      ENDDO
#endif
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE OCMDDR1
