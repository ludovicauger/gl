      SUBROUTINE CMADDR1(KSLOT  ,
     &                   PCMDDR1,KCMDDR1,
     &                   KNDATRE,KMXDRL ,KMXCRL ,KNOOBS ,
     &                   KNOSYNO,KNOAIRE,KNOSATO,KNODRIB,
     &                   KNOTEMP,KNOPILO,KNOSTNR,KNOSTRA,KNOSTRAA,
     &                   KNOPAOB,KNOSCAT,KNORRAD,KNOSSMI,         
     &                   KCMALEN                                  )

!**** SUBROUTINE CMADDR1 - CMA FIRST DDR CREATION

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        SET CMA FIRST DDR

!**   INTERFACE
!     ---------

!        CALL CMADDR1(KSLOT  ,
!                     PCMDDR1,KCMDDR1,
!                     KNDATRE,KMXDRL ,KMXCRL ,KNOOBS ,
!                     KNOSYNO,KNOAIRE,KNOSATO,KNODRIB,
!                     KNOTEMP,KNOPILO,KNOSTNR,KNOSTRA,KNOSTRAA,
!                     KNOPAOB,KNOSCAT,KNORRAD,KNOSSMI,
!                     KCMALEN                                  )
!     WHERE:
!           KSLOT   = TIME SLOT INDEX
!           PCMDDR1 = CMA DDR1
!           KCMDDR1 = CMA DDR1
!           KNDATRE =
!           KMXDRL  =
!           KMXCRL  =
!           KNOOBS  =
!           KNOSYNO = NO. OF SYNOPS
!           KNOAIRE = NO. OF AIREPS
!           KNOSATO = NO. OF SATOBS
!           KNODRIB = NO. OF DRIBUS
!           KNOTEMP = NO. OF TEMPS
!           KNOPILO = NO. OF PILOTS
!           KNOSTNR = NO. OF SATEMS (NON-RADIANCE)
!           KNOSTRA = NO. OF SATEMS (TOVS RADIANCE)
!           KNOSTRAA= NO. OF SATEMS (LEVEL-1C RADIANCE)
!           KNOPAOB = NO. OF PAOBS
!           KNOSCAT = NO. OF SCATS
!           KNORRAD = NO. OF RAW RADIANCES
!           KNOSSMI = NO. OF SSMIs/TRMMs
!           KCMALEN =

!        CMADDR1 IS CALLED BY CMADDR

!     METHOD
!     ------

!        CMA FIRST DDR IS SET.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBFDATE  ,NBFTIME
      USE YOMCMA   , ONLY : NMXOTP   ,NMXDDRS  ,NMXDCL   ,NODEPT   ,
     &            NRESUPD  ,NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,NO1DVLVA ,
     &            NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,NO1DVVAS ,NO1DSLVS ,
     &            NOMODLV  ,NOMODUV  ,NOMODSV  ,LMODPRF  ,LMPSYNOP ,
     &            LMPAIREP ,LMPSATOB ,LMPDRIBU ,LMPTEMP  ,LMPPILOT ,
     &            LMPSATEM ,LMPPAOB  ,LMPSCAT  ,LMPRRAWR ,LTOVSOH  ,
     &            LTOPASS  ,LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,LTOBICO  ,
     &            LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,
     &            LATOVOH  ,LATPASS  ,LAT1DVA  ,LAT1DSL  ,LAT1DUL  ,
     &            LATBICO
      USE COMRUN   , ONLY : NPPROCV1 ,NPPROCV2
      USE YOMCMDDR , ONLY : NLENCD1  ,NLEND1I  ,NLEND1R  ,NLEND1C  ,
     &            NCD1LN   ,NCD1NIS  ,NCD1TF   ,NCD1TS   ,NCD1IL   ,
     &            NCD1LFS  ,NCD1LSS  ,NCD1NL   ,NCD1CT   ,NCD1CD   ,
     &            NCD1OT   ,NCD1OD   ,NCD1NS   ,NCD1OP   ,NCD1NPU  ,
     &            NCD1NUP  ,NCD1AD   ,NCD1ND   ,NCD1DR   ,NCD1LD   ,
     &            NCD1MR   ,NCD1RM   ,NCD1NF   ,NCD1SQ   ,NCD1TM   ,
     &            NCD1MOT  ,NCD1TO   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,
     &            NCD1NDB  ,NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,
     &            NCD1NPA  ,NCD1SC   ,NCD1NRR  ,NCD1NSSM ,NCD1NAT  ,
     &            NCD1AL   ,NCD1TVA  ,NCD1CON  ,NCD1NST  ,NCD1NC   ,
     &            NCD1BLB  ,NCD11DL  ,NCD11DV  ,NCD11DS  ,NCD1MPF  ,
     &            NCD1MSV  ,NCD1MLV  ,NCD1MUV  ,NCD1NBS  ,NCD11BSD ,
     &            NCD11BST ,NCD12BSD ,NCD12BST ,NCD13BSD ,NCD13BST ,
     &            NCD14BSD ,NCD14BST ,NCD15BSD ,NCD15BST ,NCD11DLS ,
     &            NCD11DVS ,NCD11DSS ,NCD11DLA ,NCD11DVA ,NCD11DSA ,
     &            NCD1SOH  ,NCD1PV1  ,NCD1PV2  ,NCD1PV3  ,NCD1PV4
      USE YOMCMDDR , ONLY :
     &            NCD1PV5  ,NCD1PV6  ,NCD1PV7  ,NCD1PV8  ,NCD1EN1  ,
     &            NCD1EN2  ,NCD1EN3  ,NCD1EN4  ,NCD1EN5  ,NCD1EN6  ,
     &            NCD1EN7  ,NCD1EN8  ,NCD1EN9  ,NCD1EN10 ,NCD1EN11 ,
     &            NCD1EN12 ,NCD1EN13 ,NCD1EN14 ,NCD1EN15 ,NCD1EN16 ,
     &            NCD1VAT  ,NLENCD2
      USE YOMCMHDR , ONLY : NCMFHL
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMRBLN
      USE YOMGLP   , ONLY : L3DVAR   ,LCANARI  ,NANDAT   ,NANTIM   ,
     &            N4DMIN   ,NOTSL    ,NOCMA    ,NOBF
      USE YOMNMCOD , ONLY : NREALSC  ,NCHARSC
      USE YOMLIM   , ONLY : NCENYEAL
      USE YOMNUMC  , ONLY : NMDI     ,NCURCEN  ,NNEXCEN  ,NMINPHOU ,
     &            NSECPMIN ,NDAYFINH ,RMDI

#include "implic.h"
      REAL
     & PCMDDR1(NMXDCL       )

!-----------------------------------------------------------------------

      INTEGER
     & KCMDDR1(NMXDCL       )

     & ,IPPROCV(            8)

!-----------------------------------------------------------------------

      character*1 :: CL_1H = ' '

      integer itime(8)

!-----------------------------------------------------------------------

!*


!                 FIRST CMA DDR FORMAT (INTEGER SECTION)
!                 --------------------------------------


!*          1.1   FIRST DDR LEN.

      KCMDDR1(NCD1LN )=  NLENCD1

!*          1.2   NO. OF NON INTEGER SECTIONS

      KCMDDR1(NCD1NIS)=  2

!*          1.3   TYPE OF FIRST NON INTERGER SECTION

      KCMDDR1(NCD1TF )=  NREALSC

!*          1.4   TYPE OF SECOND NON INTERGER SECTION

      KCMDDR1(NCD1TS )=  NCHARSC

!*          1.5   LEN. OF INTERGER SECTION

      KCMDDR1(NCD1IL )=  NLEND1I

!*          1.6   LEN. OF FIRST NON INTERGER SECTION

      KCMDDR1(NCD1LFS)=  NLEND1R

!*          1.7   LEN. OF SECOND NON INTERGER SECTION

      KCMDDR1(NCD1LSS)=  NLEND1C

!*          1.8   LEN. OF NEXT DDR

      KCMDDR1(NCD1NL )=  NLENCD2

!*          1.9   CREATION TIME

!--   Thanks to a hint provided by Jean-Francois Estrade (Wed, 24 Sep 97 16:24)
      CALL DATE_AND_TIME (values=ITIME)

!     CALL CLOCK(ZTIME )
!     WRITE(CLTIM  ,'(A8)') ZTIME
!     CLTIME            =  CLTIM  (1:2)//CLTIM  (4:5)//CLTIM  (7:8)
!     READ(CLTIME ,'(I6)') ICRETIM

      ICRETIM=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
      KCMDDR1(NCD1CT ) = ICRETIM

!*          1.10  CREATION DATE

!     CALL DATE(ZDATE)
!     WRITE(CLDAT  ,'(A8)') ZDATE
!     CLDATE            =  CLDAT  (7:8)//CLDAT  (1:2)//CLDAT  (4:5)
!     READ(CLDATE ,'(I6)') ICREDAT
!     IF(ICREDAT/10000.GT.NCENYEAL)     THEN
!       KCMDDR1(NCD1CD ) = NCURCEN*10000 + ICREDAT
!     ELSE
!       KCMDDR1(NCD1CD ) = NNEXCEN*10000 + ICREDAT
!     ENDIF

      ICREDAT=ITIME(1)*10000+ITIME(2)*100+ITIME(3)
      KCMDDR1(NCD1CD ) = ICREDAT

!*          1.11  TIME OF THE MIDDLE OF OBS. PERIOD

      KCMDDR1(NCD1OT )=  NANTIM

!*          1.12  DATE OF THE MIDDLE OF OBS. PERIOD

      KCMDDR1(NCD1OD )=  NANDAT

!*          1.13  NO. OF SEC. PER TIME UNIT

      KCMDDR1(NCD1NS )=  NSECPMIN

!*          1.14  LEN. OF OBS. PERIOD IN TIME UNITS

      IF(L3DVAR)    THEN
        KCMDDR1(NCD1OP )=  NDAYFINH * NMINPHOU
      ELSE
        KCMDDR1(NCD1OP )=  N4DMIN
      ENDIF

!*          1.15  NO. OF PLANNED UPDATES

      KCMDDR1(NCD1NPU)=  NRESUPD

!*          1.16  NO. OF PERFORMED UPDATES

!     KCMDDR1(NCD1NUP)=  0
!     KCMDDR1(NCD1NUP)=  NUSDUPD
      KCMDDR1(NCD1NUP)= -1

!*          1.17  NO. OF ADDITIONAL DEPATRURES

      KCMDDR1(NCD1AD )=  NODEPT

!*          1.18  NO. OF DDRS

      KCMDDR1(NCD1ND )=  NMXDDRS

!*          1.19  NO. OF DATA RECORDS

      KCMDDR1(NCD1DR )=  KNDATRE

!*          1.20  MAX. LEN. OF DDR

      KCMDDR1(NCD1LD )=  NMXDCL

!*          1.21  MAX. LEN. OF DATA REC.

      KCMDDR1(NCD1MR )=  KMXDRL

!*          1.22  MAX. LEN. OF CMA REPORT

      KCMDDR1(NCD1RM )=  KMXCRL

!*          1.23  TOTAL NO. OF CMA FILES

      KCMDDR1(NCD1NF )=  NOCMA

!*          1.24  CMA FILE SQ. NO.

      KCMDDR1(NCD1SQ )=  KSLOT

!*          1.25  NO. OF TIME SLOTS

      KCMDDR1(NCD1TM )=  NOTSL

!*          1.26  MAX. NO. OF OBS. TYPES

      KCMDDR1(NCD1MOT)=  NMXOTP

!*          1.27  TOTAL NO. OF OBS.

      KCMDDR1(NCD1TO )=  KNOOBS

!*          1.28  NO. OF SYNOP OBS.

      KCMDDR1(NCD1NSY)=  KNOSYNO

!*          1.29  NO. OF AIREP OBS.

      KCMDDR1(NCD1NAI)=  KNOAIRE

!*          1.30  NO. OF SATOB OBS.

      KCMDDR1(NCD1NSA)=  KNOSATO

!*          1.31  NO. OF DRIBU OBS.

      KCMDDR1(NCD1NDB)=  KNODRIB

!*          1.32  NO. OF TEMP OBS.

      KCMDDR1(NCD1NTE)=  KNOTEMP

!*          1.33  NO. OF PILOT OBS.

      KCMDDR1(NCD1NPI)=  KNOPILO

!*          1.34  NO. OF SATEM (NON-RADIANCE) OBS.

      KCMDDR1(NCD1NSM)=  KNOSTNR

!*          1.35  NO. OF SATEM (RADIANCE) OBS.

      KCMDDR1(NCD1NT )=  KNOSTRA

!*          1.36  NO. OF PAOB OBS.

      KCMDDR1(NCD1NPA)=  KNOPAOB

!*          1.37  NO. OF SCATT. OBS.

      KCMDDR1(NCD1SC )=  KNOSCAT

!*          1.38  NO. OF RAW RADIANCE OBS.

      KCMDDR1(NCD1NRR)=  KNORRAD

!*          1.39  NO. OF SSMI/TRMM OBS.

      KCMDDR1(NCD1NSSM)= KNOSSMI

!*          1.40  NO. OF LEVEL-1C  OBS.

      KCMDDR1(NCD1NAT )= KNOSTRAA

!*          1.42  41-50 RESERVED

      DO JRES = 41 , 50
        KCMDDR1(JRES   )=  NMDI
      ENDDO

!*          1.51  TOTAL LENGTH OF CMA

      KCMDDR1(NCD1AL )= KCMALEN

!*          1.52  TYPE OF ANAL. (OI/VARIATIONAL/ETC.)

      KCMDDR1(NCD1TVA)   =  NMDI
      IF(LCANARI)     THEN
        KCMDDR1(NCD1TVA)=  1
      ELSE
        IF(L3DVAR) THEN
          KCMDDR1(NCD1TVA)=  3
        ELSE
          KCMDDR1(NCD1TVA)=  4
        ENDIF
      ENDIF

!*          1.53  IFS CONF. NO.

      KCMDDR1(NCD1CON)=  NMDI

!*          1.54  IFS NO. OF TIME STEPS

      KCMDDR1(NCD1NST)=  NMDI

!*          1.55  BASIC LEN. OF REP. HEADER

      KCMDDR1(NCD1NC )=  NCMFHL

!*          1.56  BASIC LEN. OF REP. BODY ENTRY

      KCMDDR1(NCD1BLB)=  NCMFBL + NCMRBLN

!*          1.57  NO. OF 1D VAR (TOVS) RETREIVED LEVELS

      KCMDDR1(NCD11DL)=  NO1DVLV

!*          1.58  NO. OF 1D VAR (TOVS) UPPERAIR RETREIVED VARIABLES

      KCMDDR1(NCD11DV)=  NO1DVVA

!*          1.59  NO. OF 1D VAR (TOVS) SINGLE LEVEL RETREIVED VARIABLES

      KCMDDR1(NCD11DS)=  NO1DVSLV

!*          1.60  MODEL PROFILES

      KCMDDR1(NCD1MPF)=  0
      IF(LMODPRF)              THEN
        KCMDDR1(NCD1MPF)    = IBSET(KCMDDR1(NCD1MPF), 0)
        IF(LMPSYNOP)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 1)
        ENDIF
        IF(LMPAIREP)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 2)
        ENDIF
        IF(LMPSATOB)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 3)
        ENDIF
        IF(LMPDRIBU)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 4)
        ENDIF
        IF(LMPTEMP )             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 5)
        ENDIF
        IF(LMPPILOT)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 6)
        ENDIF
        IF(LMPSATEM)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 7)
        ENDIF
        IF(LMPPAOB )             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 8)
        ENDIF
        IF(LMPSCAT )             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 9)
        ENDIF
        IF(LMPRRAWR)             THEN
          KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF),10)
        ENDIF
      ENDIF

!*          1.61  NO. OF MODEL SURFACE VARIABLES

      KCMDDR1(NCD1MSV)=  NOMODSV

!*          1.62  NO. OF MODEL LEVELS

      KCMDDR1(NCD1MLV)=  NOMODLV

!*          1.63  NO. OF MODEL UPPERAIR VARIABLES

      KCMDDR1(NCD1MUV)=  NOMODUV

!*          1.64  64 NO. OF BUFR INPUT 6HR TIME SLOTS

      KCMDDR1(NCD1NBS)=  NOBF

!*          1.65  65-74 BUFR TIME SLOT DATES AND TIMES

      KCMDDR1(NCD11BSD)=  NBFDATE( 1)
      KCMDDR1(NCD11BST)=  NBFTIME( 1)
      KCMDDR1(NCD12BSD)=  NBFDATE( 2)
      KCMDDR1(NCD12BST)=  NBFTIME( 2)
      KCMDDR1(NCD13BSD)=  NBFDATE( 3)
      KCMDDR1(NCD13BST)=  NBFTIME( 3)
      KCMDDR1(NCD14BSD)=  NBFDATE( 4)
      KCMDDR1(NCD14BST)=  NBFTIME( 4)
      KCMDDR1(NCD15BSD)=  NBFDATE( 5)
      KCMDDR1(NCD15BST)=  NBFTIME( 5)

!*          1.75  NO. OF 1D VAR (SSMI/TRMM) RETREIVED LEVELS

      KCMDDR1(NCD11DLS)=  NO1DVLVS

!*          1.76  NO. OF 1D VAR (SSMI/TRMM) UPPERAIR RETREIVED
!                 VARIABLES

      KCMDDR1(NCD11DVS)=  NO1DVVAS

!*          1.77  NO. OF 1D VAR (SSMI/TRMM) SINGLE LEVEL RETREIVED
!                 VARIABLES

      KCMDDR1(NCD11DSS)=  NO1DSLVS

!*          1.78  NO. OF 1D VAR (LEVEL-1C) RETREIVED LEVELS

      KCMDDR1(NCD11DLA)=  NO1DVLVA

!*          1.79  NO. OF 1D VAR (LEVEL-1C) UPPERAIR RETREIVED VARIABLES

      KCMDDR1(NCD11DVA)=  NO1DVVAA

!*          1.80  NO. OF 1D VAR (LEVEL-1C) SINGLE LEVEL RETREIVED VARIABLES

      KCMDDR1(NCD11DSA)=  NO1DVSLVA

!*          1.81  TOVS/LEVEL-1C/SSMI/TRMM CMA OPTIONAL HEADER PART
!                 CONTENT

      KCMDDR1(NCD1SOH)=  0
      IF(LTOVSOH)                   THEN
        KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH), 0)
        IF(LTOPASS)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH), 1)
        ENDIF
        IF(LTO1DVA)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH), 2)
        ENDIF
        IF(LTO1DSL)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH), 3)
        ENDIF
        IF(LTO1DUL)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH), 4)
        ENDIF
        IF(LTOBICO)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH), 5)
        ENDIF
      ENDIF
      IF(LSSMIOH)              THEN
        KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),10)
        IF(LSSPASS)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),11)
        ENDIF
        IF(LSS1DVA)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),12)
        ENDIF
        IF(LSS1DSL)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),13)
        ENDIF
        IF(LSS1DUL)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),14)
        ENDIF
      ENDIF
      IF(LATOVOH)              THEN
        KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),20)
        IF(LATPASS)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),21)
        ENDIF
        IF(LAT1DVA)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),22)
        ENDIF
        IF(LAT1DSL)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),23)
        ENDIF
        IF(LAT1DUL)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),24)
        ENDIF
        IF(LATBICO)                   THEN
          KCMDDR1(NCD1SOH) = IBSET(KCMDDR1(NCD1SOH),25)
        ENDIF
      ENDIF

!*          1.82  82-1024 NOT DEFINED

      DO JRES = 82, KCMDDR1(NCD1IL )
        KCMDDR1(JRES   )=  NMDI
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.       FIRST CMA DDR FORMAT (REAL SECTION)
!                 ------------------------------------


!*          2.1   1-1024 NOT DEFINED

      KCMDDR1(NCD1LFS)=  1024
      IST = KCMDDR1(NCD1IL ) + 1
      IEND= KCMDDR1(NCD1IL ) + KCMDDR1(NCD1LFS)
      DO JRES = IST , IEND
        PCMDDR1(JRES   )=  RMDI
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       FIRST CMA DDR FORMAT (CHARACTER SECTION)
!                 -----------------------------------------

      IOFF = KCMDDR1(NCD1IL ) + KCMDDR1(NCD1LFS)

!*          3.1   PRE-PROCESSOR VERSION NO.

      WRITE(CLPROCV(1:4),'(A4)') NPPROCV1
      WRITE(CLPROCV(5:8),'(A4)') NPPROCV2
      CALL CHAR2INT(CLPROCV,IPPROCV,1,8,8)

!*          3.1.1 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV1)=  IPPROCV( 1)

!*          3.1.2 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV2)=  IPPROCV( 2)

!*          3.1.3 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV3)=  IPPROCV( 3)

!*          3.1.4 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV4)=  IPPROCV( 4)

!*          3.1.5 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV5)=  IPPROCV( 5)

!*          3.1.6 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV6)=  IPPROCV( 6)

!*          3.1.7 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV7)=  IPPROCV( 7)

!*          3.1.8 PRE-PROCESSOR VERSION NO.

      KCMDDR1(IOFF+NCD1PV8)=  IPPROCV( 8)

!*          3.2   EXPERIMENT NAME


!*          3.2.1 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN1 )

!*          3.2.2 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN2 )

!*          3.2.3 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN3 )

!*          3.2.4 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN4 )

!*          3.2.5 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN5 )

!*          3.2.6 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN6 )

!*          3.2.7 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN7 )

!*          3.2.8 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN8 )

!*          3.2.9 EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN9 )

!*          3.2.10EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN10)

!*          3.2.11EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN11)

!*          3.2.12EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN12)

!*          3.2.13EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN13)

!*          3.2.14EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN14)

!*          3.2.15EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN15)

!*          3.2.16EXPERIMENT NAME

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1EN16)

!*          3.3   VARIATIONAL JOB TYPE

      read(CL_1H,'(a1)') KCMDDR1(IOFF+NCD1VAT)

!*          3.4   27-1024 NOT DEFINED

      IST = IOFF + 26
      IEND= KCMDDR1(NCD1IL ) + KCMDDR1(NCD1LFS) + KCMDDR1(NCD1LSS)
      DO JRES = IST , IEND
        read(CL_1H,'(a1)') KCMDDR1(JRES   )
      ENDDO

!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE CMADDR1
