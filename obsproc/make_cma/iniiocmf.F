      SUBROUTINE INIIOCMF(CDRUN,KSLOT)

!**** SUBROUTINE INIIOCMF - INITIALISE INPUT OLD CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        INPUT OLD CMA FILE(S) INITIIALISATION

!**   INTERFACE
!     ---------

!        CALL INIIOCMF(CDRUN,KSLOT)
!     WHERE:
!           CDRUN    = RUN TYPE
!           KSLOT    = TIME SLOT INDEX

!        INIIOCMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE OLD CMA FILE IS OPENED AND DDR READ.

!     EXTERNALS
!     ---------

!        IOREQ  - IO
!        READU  - READ A RECORD
!        CHECKIO- CHECK I/O COMPLITION
!        ENDRUN - ABORT

!-----------------------------------------------------------------------


      USE PAROCMA  , ONLY : JPXOCMDL

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & ZOCMADDR(JPXOCMDL)

!-----------------------------------------------------------------------

      INTEGER
     & IOCMADDR(JPXOCMDL)

     & ,IDUMMY  (       1) 

!-----------------------------------------------------------------------

#ifdef OCMA
      EQUIVALENCE
     & (ZOCMADDR(1),IOCMADDR(1))
#endif

!-----------------------------------------------------------------------


!        1.             INPUT OLD CMA FILE INITIALISATION
!                       ---------------------------------

#ifdef CRAY
      WRITE(NOUT,'(''0SUBROUTINE INIIOCMF'')')
      WRITE(NOUT,'('' INPUT OLD CMA OBS. FILE INITIALISATION'')')

!*          1.1         OPEN OLD CMA OBS. UNIT

      IAUNIT   = 0
      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NOCMAIO(KSLOT)
      CLUNIT   = COCMAIO(KSLOT)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)
      IORQTYP  = NIORQTYP( 3)
      CALL IOREQ(IORQTYP ,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZOCMADDR,ILENIN,ILENOUT,IAUNIT         )
      NOCMAIO(KSLOT) = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             FIRST DDR
!                       ---------


!*          2.0         GET (READ) DDR

      IUNIT    = NOCMAIO(KSLOT)
      ILENIN   = NMXOCMDL
      IDUMLN=1
      CALL READU(IUNIT,ZOCMADDR,ILENIN,     1,IDUMMY,IDUMLN,
     &                 0,ILENIN                                    )

      IUNITS = 0
      CALL CHECKIO(IUNIT,IUNITS)
      IF(IUNITS.LT.0)                                   GO TO 210
      WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
      IF(IUNITS.EQ.0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
      CALL ENDRUN

!*          2.1   GET PREOB VERSION NO.

 210  CONTINUE
      IVRNO=31
      NPREOBVN = IOCMADDR(IVRNO)
      IF(NPREOBVN.NE.8HV.NO.003)      THEN
        WRITE(NOUT,'('' PREOB VERSION NO.: '',A,
     &   '' NOT SUPPORTED'')') NPREOBVN
        CALL ENDRUN
      ENDIF

!*          2.2         GET EXP. NAME

!     IEXNA1=32
!     IEXNA2=33
!     NNMEXP1  = IOCMADDR(IEXNA1)
!     NNMEXP2  = IOCMADDR(IEXNA2)
!     WRITE(CNMEXP ,'(2A8)') NNMEXP1,NNMEXP2

!*          2.3         GET NO. OF UPDATES

!     INOUPD=34
!     NNOUPD   = IOCMADDR(INOUPD)

!*          2.4         NCONF AND NSTEP
!     INCONF=35
!     INSTOP=36
!     NNCONF   = IOCMADDR(INCONF)
!     NNSTOP   = IOCMADDR(INSTOP)

!*          2.5         VARIATIONAL JOB TYPE
!     IVATYP=37
!     NVARTYP  = IOCMADDR(IVATYP)

!*          2.6         EXTRACT DATE AND TIME, AND CONSTRUCT THE CENTURY DAY
!                       AND TIME IN MINUTES
      IAD=14
      IAT=13
      IANDAT=IOCMADDR(IAD)
      IANTIM=IOCMADDR(IAT)
      WRITE(NOUT,'('' INIIOCMF; ANALYSIS DATE:'',I10)') IANDAT
      WRITE(NOUT,'('' INIIOCMF. ANALYSIS TIME:'',I10)') IANTIM

      IOD=10
      IOBDAT=IOCMADDR(IOD)
      ITM=9
      ICTU=11
      ITIM=IOCMADDR(ITM)*IOCMADDR(ICTU)
      IOBMIN=ITIM/60
      ISEC=ITIM-IOBMIN*60
      IHR=IOBMIN/60
      IMIN=IOBMIN-IHR*60
      IOBTIM=(IHR*100+IMIN)*100+ISEC
      WRITE(NOUT,'('' INIIOCMF; OBSERVATION DATE:'',I10)') IOBDAT
      WRITE(NOUT,'('' INIIOCMF; OBSERVATION TIME:'',I10)') IOBTIM

!*          2.7         NO. OF ADD. DEPARTURES

      NOODEPT = 0
      NORESUPD= 0
      NOUSDUPD= 0
      LOINCREM= .FALSE.
      ICHWORD = IOCMADDR(NOCM101)
      IF(ICHWORD.GE.1000)    THEN
        LOINCREM = .TRUE.
        NOUSDUPD = ICHWORD/100000
        NORESUPD = ((ICHWORD/1000)*1000-
     &   (ICHWORD/100000)*100000) / 1000
        NOODEPT  = ICHWORD - (ICHWORD/1000)*1000
      ELSE
        NOODEPT  = IOCMADDR(NOCM101)
      ENDIF

      IF((NOODEPT .NE.NODEPT ).OR.
     &   (NORESUPD.NE.NRESUPD).OR.
     &   (NOUSDUPD.NE.NUSDUPD)    )     THEN
        WRITE(NOUT,'(''0ERROR IN INIIOCMF'')')
        WRITE(NOUT,'('' UPDATE STRUCTURE DIFFERS:'')')
        WRITE(NOUT,'('' NO. OF ADD. DEP. (OLD CMA):'',I10)') NOODEPT
        WRITE(NOUT,'('' NO. OF ADD. DEP. (NEW CMA):'',I10)') NODEPT
        WRITE(NOUT,'('' NO. OF RES. UPD. (OLD CMA):'',I10)') NORESUPD
        WRITE(NOUT,'('' NO. OF RES. UPD. (NEW CMA):'',I10)') NRESUPD
        WRITE(NOUT,'('' NO. OF USD. UPD. (OLD CMA):'',I10)') NOUSDUPD
        WRITE(NOUT,'('' NO. OF USD. UPD. (NEW CMA):'',I10)') NUSDUPD
        CALL ENDRUN
      ENDIF

      IF(LOINCREM)      THEN
        IF(.NOT.LINCREM ) THEN
          WRITE(NOUT,'(''0ERROR IN INIIOCMF'')')
          WRITE(NOUT,'('' INCREMENTAL STRUCTURE DIFFERS:'')')
          WRITE(NOUT,'('' INCREM. RUN (OLD CMA) :'',L1)')  LOINCREM
          WRITE(NOUT,'('' INCREM. RUN (NEW CMA) :'',L1)')  LINCREM
          CALL ENDRUN
        ENDIF
      ELSE
        IF(LINCREM )      THEN
          WRITE(NOUT,'(''0ERROR IN INIIOCMF'')')
          WRITE(NOUT,'('' INCREMENTAL STRUCTURE DIFFERS:'')')
          WRITE(NOUT,'('' INCREM. RUN (OLD CMA) :'',L1)')  LOINCREM
          WRITE(NOUT,'('' INCREM. RUN (NEW CMA) :'',L1)')  LINCREM
          CALL ENDRUN
        ENDIF
      ENDIF

!*          2.8         MAX. DATA REC. LEN.

      IMXDRL  =19
      ILNOCMRA=IOCMADDR(IMXDRL)
      WRITE(NOUT,'('' MAX DATA RECORD LEN.='',I10,'' FROM OLD CMA'')')
     &      ILNOCMRA

!*          2.9         EXTRACT MAXIMUM OBSERVATION LENGTH FROM DDR

      IMX=20
      IMXLOB=IOCMADDR(IMX)
      WRITE(NOUT,'('' MAX REPORT LEN='',I4,'' FROM OLD CMA'')')
     &      IMXLOB

!*          2.10        GET MAX. NO. OF DATA RECORDS

      IRECMX =  21
      NLATM  =  IOCMADDR(IRECMX) - 1
      WRITE(NOUT,'('' MAX NO OF DATA RECORDS='',I4,'' FROM OLD CMA'')')
     &      NLATM+1

!*          2.11        NO. OF ADDITIONA OBS. DEP. IN CMA
!                       (FREE SLOT NUMBER IN COF CASE)

!     NODEPT = IOCMADDR(NOCM1SL)

!*          2.12        CMA FILE SEQUNCE NUMBER

      ICMNUM = IOCMADDR(NOCM1SQ)

!*          2.13        TOTAL NO. OF CMA FILES

      ICMTNUM = IOCMADDR(NOCM1NF)

!*          2.14        NO. OF TIME SLOTS

      IUMTIM = IOCMADDR(NOCM1TM)

!*          2.15        TOTAL NO. OF OBSERVATIONS

!     NTOTOB(ICMNUM) = IOCMADDR(NOCM1TO)
!     NOBTOS         = MAX0(NOBTOS,IOCMADDR(NOCM1TO))

!*          2.16        TOTAL NUMBER OF NON-TOVS OBS.

!     NNONTOV(ICMNUM) = IOCMADDR(NOCM1NT)

!*          2.17        ACTUAL LENGTH OF CMA

!     NTOTLN(ICMNUM) = IOCMADDR(NOCM1AL)

!*          2.18        CMA HEADER LEN.

      NHEACM = IOCMADDR(NOCM1NC)

!*          2.19        TOTAL NO. OF SCAT. DATA

!     NSCAOB(ICMNUM) = IOCMADDR(NOCM1SC)

!*          2.20        PRINT DDR

      IF(LOPRCMD)              THEN
        IF(CDRUN.NE.'DUMMY')     THEN
          CALL PRTOCDDR('DDR 1',IOCMADDR,ZOCMADDR)
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             SECOND DDR
!                       ----------


!*          3.0         GET (READ) DDR

      IUNIT    = NOCMAIO(KSLOT)
      ILENIN   = NMXOCMDL
      IDUMLN=1
      CALL READU(IUNIT,ZOCMADDR,ILENIN,     2,IDUMMY,IDUMLN,
     &                 0,ILENIN                                    )

      IUNITS = 0
      CALL CHECKIO(IUNIT,IUNITS)
      IF(IUNITS.LT.0)                                   GO TO 3100
      WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
      IF(IUNITS.EQ.0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
      CALL ENDRUN

!*          3.10  NUMBER OF CLEAR SATEM THICKNESS LAYERS

 3100 CONTINUE
      NOCLESTL = IOCMADDR(NOCM2TL )

!*          3.11  NUMBER OF CLOUDY SATEM THICKNESS LAYERS

      NOCLOSTL = IOCMADDR(NOCM2TY )

!*          3.12  NUMBER OF MICROWAVE SATEM THICKNESS LAYERS

      NOMICSTL = IOCMADDR(NOCM2TM )

!*          3.13        NO. OF SIMULATIONS

      ISIM4D   = IOCMADDR(NOCM2NS)

!*          3.14        NO. OF FOLLOWING WORDS USED FOR DEPARTURE LIST

      IWORDS   = IOCMADDR(NOCM2SD)

!*          3.15        LIST OF ADD. DEPARTURES

      IF(IWORDS.NE.NMDI)          THEN
!        DO 31501 JBL = NOCM2FB,IWORDS+NOCM2FB-1
!        DO 31502 JBIT=1,NOBITS
!        NDEPLIST(IOFF+JBIT-1) = IBITS (IOCMADDR(JBL),JBIT-1,NBITS (1))
!31502    CONTINUE
!31501    CONTINUE
      ENDIF

!*          3.30        COF ANALYSIS DATE AND TIME

      IWORDS   = IOCMADDR(NOCM2SD)
      IF(IOCMADDR(NOCM2DT).EQ.NMDI)    THEN
        ICFANDAT = IANDAT
        ICFANTIM = IANTIM
      ELSE
        ICFANDAT = IOCMADDR(NOCM2DT)/1000000
        ICFANTIM = IOCMADDR(NOCM2DT) - ICFANDAT*1000000
      ENDIF

!*          3.32        PRINT DDR

      IF(LOPRCMD)              THEN
        IF(CDRUN.NE.'DUMMY')     THEN
          CALL PRTOCDDR('DDR 2',IOCMADDR,ZOCMADDR)
        ENDIF
      ENDIF
#endif
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIIOCMF
