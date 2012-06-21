      SUBROUTINE PRTCMA(PREPORT,KREPORT,KREPL)

!**** SUBROUTINE PRTCMA - PRINT CMA REPORT

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        CMA REPORT PRINT OUT

!**   INTERFACE
!     ---------

!        CALL PRTCMA(PREPORT,KREPORT,KREPL)
!     WHERE:
!           PREPORT = REPORT TO BE PRINTED
!           KREPORT = REPORT TO BE PRINTED
!           KREPL   = REPORT LEN.

!        PRTCMA IS CALLED BY

!     METHOD
!     ------

!        A CHOSEN CMA REPORT IS PRINTED IN EXPANDED FORM.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES
!        SRGEVENT - EVENT PROCESSING

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXRE1  ,JPMXRE2  ,JPMXDE1  ,JPMXDE2  ,
     &            JPMXRBLE ,JPMXDBLE
      USE YOMCMA   , ONLY : NODEPT   ,NRESUPD  ,NO1DVLV  ,NO1DVVA  ,
     &            NO1DVLVA ,NO1DVVAA ,NO1DVLVS ,NO1DVVAS ,NOMODLV  ,
     &            NOMODSV  ,LMODPRF  ,LMPSYNOP ,LMPAIREP ,LMPSATOB ,
     &            LMPDRIBU ,LMPTEMP  ,LMPPILOT ,LMPSATEM ,LMPPAOB  ,
     &            LMPSCAT  ,LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,
     &            LTO1DUL  ,LTOBICO  ,
     &            LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,
     &            LATOVOH  ,LATPASS  ,LAT1DVA  ,LAT1DSL  ,LAT1DUL  ,
     &                      LATBICO
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMRBLE  ,NCMBOX   ,NCMSTD   ,
     &            NCMSID   ,NCMSID2  ,NCMSID3  ,NCMSID4  ,NCMSID5  ,
     &            NCMSID6  ,NCMSID7  ,NCMSID8  ,NCMLAT   ,NCMLON   ,
     &            NCMALT   ,NCMMOR   ,NCMTLA   ,NCMTLO   ,NCDTBP   ,
     &            NCDTOC   ,NINSTBP  ,NINSTOC  ,NRETTBP  ,NRETTOC  ,
     &            NARETBP  ,NARETOC  ,NLTFLBP  ,NLTFLOC  ,NLNFLBP  ,
     &            NLNFLOC  ,NDTFLBP  ,NDTFLOC  ,NTMFLBP  ,NTMFLOC  ,
     &            NALFLBP  ,NALFLOC  ,NHMSBP   ,NHMSOC   ,NQCSBP   ,
     &            NQCSOC   ,NORFBP   ,NORFOC   ,NFLGBP   ,NFLGOC   ,
     &            NCMRACBP ,NCMRACOC ,NCMRPABP ,NCMRPAOC ,NCMRREBP ,
     &            NCMRREOC ,NCMRBLBP ,NCMRBLOC ,NCMINS   ,NCMREV2  ,
     &            NCMMOPR  ,NCMSBCMM ,NCMSBIUP ,NCMSBDPT ,NCMSBQI1 ,
     &            NCMSBQI2 ,NCMSBQI3 ,NCMSOE
      USE YOMCMHDR , ONLY :
     &            NCMCHU   ,NCMDPT   ,NCMSLC   ,NCMVS1   ,NCMOZO   ,
     &            NCMVS2   ,NCMPP1   ,NCMCLC   ,NCMVS3   ,NCMLSQ   ,
     &            NCMHLS   ,NCMSKT   ,NCMPP2   ,NCMVS4   ,NCM1DIT  ,
     &            NCM1DER  ,NCM1DCU  ,NCM1DCU1 ,NCM1DPF  ,NCM11DIN ,
     &            NCM11DFI ,NCM11DS  ,NCM1DBP  ,NCM1DAP  ,NCM1DBST ,
     &            NCM1DAST ,NCM1DB2T ,NCM1DA2T ,NCM1DB2Q ,NCM1DA2Q ,
     &            NCM1DBME ,NCM1DAME ,NCM1DBTO ,NCM1DATO ,NCM1DBCP ,
     &            NCM1DACP ,NCM1DBCA ,NCM1DACA ,NCM11DL  ,NCM1DVP  ,
     &            NCM1DVT1 ,NCM1DVT2 ,NCM1DVQ1 ,NCM1DVQ2 ,NCM1DVO1 ,
     &            NCM1DVO2 ,NCM1BCP1 ,NCM1BCP2 ,NCM1BCP3 ,NCM1BCP4 ,
     &            NCM1BCP5 ,NCM1BCP6 ,NCM1BCP7 ,NCM1BCP8 ,
     &            NCMSSIA  ,NCMSCLA  ,NCMFOVA  ,
     &            NCMSTHA  ,NCMSAZA  ,NCMSABA  ,NCMSOZA  ,NCMSOBA  ,
     &            NCMCLCA  ,NCMVS3A  ,NCMLSQA  ,NCMHLSA  ,NCMSKTA  ,
     &            NCMPP2A  ,NCMVS4A  ,NCM1DITA ,NCM1DERA ,NCM1DCUA
      USE YOMCMHDR , ONLY :
     &            NCM1DCU1A,NCM1DPFA ,NCM11DINA,NCM11DFIA,NCM11DSA ,
     &            NCM1DBPA ,NCM1DAPA ,NCM1DBSTA,NCM1DASTA,NCM1DB2TA,
     &            NCM1DA2TA,NCM1DB2QA,NCM1DA2QA,NCM1DBMEA,NCM1DAMEA,
     &            NCM1DBTOA,NCM1DATOA,NCM1DBCPA,NCM1DACPA,NCM1DBCAA,
     &            NCM1DACAA,NCM11DLA ,NCM1DVPA ,NCM1DVT1A,NCM1DVT2A,
     &            NCM1DVQ1A,NCM1DVQ2A,NCM1DVO1A,NCM1DVO2A,NCM1BCP1A,
     &            NCM1BCP2A,NCM1BCP3A,NCM1BCP4A,NCM1BCP5A,NCM1BCP6A,
     &            NCM1BCP7A,NCM1BCP8A,
     &            NCM1BCP9A,
     &            NCM1BCP10A,NCM1BCP11A,NCM1BCP12A,NCM1BCP13A,
     &            NCM1BCP14A,
     &            NCM1BCP15A,NCM1BCP16A,
     &            NCMSCSAT ,
     &            NCMSCCNO ,NCMSCPFL ,NCMORNO  ,NCMSLNO  ,NCMPNAS  ,
     &            NCMTOS   ,NCMVSG   ,NCME1LA  ,NCME1LO  ,NCME1TQ  ,
     &            NCME1DA  ,NCME1TI  ,NCME1TS  ,NCME1VS  ,NCME1BT1 ,
     &            NCME1BT2 ,NCME2LA  ,NCME2LO  ,NCME2TQ  ,NCME2DA
      USE YOMCMHDR , ONLY :
     &            NCME2TI  ,NCME2TS  ,NCME2VS  ,NCME2BT1 ,NCME2BT2 ,
     &            NCME3LA  ,NCME3LO  ,NCME3TQ  ,NCME3DA  ,NCME3TI  ,
     &            NCME3TS  ,NCME3VS  ,NCME3BT1 ,NCME3BT2 ,NCM11DSS ,
     &            NCM11DLS ,NCMSSMST ,NCM1DSTQ ,NCM1DNIT ,NCM1DFIN ,
     &            NCMIES   ,NCMSSISI ,NCM1DERR ,NCMSSERR ,NCM1DREP ,
     &            NCM1DREW ,NCM1DREC ,NCMIEREP ,NCMIEREW ,NCMIEREC ,
     &            NCM1BPS  ,NCM1BSTS ,NCM1B2TS ,NCM1B2QS ,NCM1BPWS ,
     &            NCM1BCLS ,NCM1BSUS ,NCM1BSVS ,NCM1A2QS ,NCM1APWS ,
     &            NCM1ACLS ,NCM1ASWS ,NCMSIPWS ,NCMSICLS ,NCMSISWS ,
     &            NCM1DVPS ,NCM1DVBT ,NCM1DVAT ,NCM1DVBQ ,NCM1DVAQ ,
     &            NCM1DVBC ,NCM1DVAC ,NCMITBP  ,NCMITOC  ,NPHFLBP  ,
     &            NPHFLOC  ,NSBI1BP  ,NSBI1OC  ,NSBI2BP  ,NSBI2OC  ,
     &            NDK2BP   ,NDK2OC   ,NDK3BP   ,NDK3OC   ,NDK4BP   ,
     &            NDK4OC   ,NSMI3BP  ,NSMI3OC  ,NSMI2BP  ,NSMI2OC  ,
     &            NSMI4BP  ,NSMI4OC  ,NSMI1BP  ,NSMI1OC  ,NTOAABP  ,
     &            NTOAAOC  ,NTOBBBP  ,NTOBBOC  ,NTOCCBP  ,NTOCCOC  ,
     &            NTOVVBP  ,NTOVVOC  ,NTOWWBP  ,NTOWWOC  ,NTOXXBP  ,
     &            NTOXXOC  ,NTOYYBP  ,NTOYYOC  ,NTOZZBP  ,NTOZZOC
      USE YOMCMHDR , ONLY :
     &            NCMZAN
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMVCO   ,NCMRDFL  ,
     &            NCMFLG   ,NCMDSTA  ,NCMDEV1  ,NCMDBLE  ,NCMESQN  ,
     &            NCMPPP   ,NCMPRL   ,NCMVAR   ,NCMOMN   ,NCMOMF   ,
     &            NCMFOE   ,NCMOER   ,NCMRER   ,NCMPER   ,NCMFGE   ,
     &            NCMFGC1  ,NCMFGC2  ,NCMBPFBP ,NCMBPFOC ,NCMBVFBP ,
     &            NCMBVFOC ,NCMBHSBP ,NCMBHSOC ,NCMBQSBP ,NCMBQSOC ,
     &            NCMBORBP ,NCMBOROC ,NCMBFLBP ,NCMBFLOC ,NCMBSHBP ,
     &            NCMBSHOC ,NCMBPABP ,NCMBPAOC ,NCMBUABP ,NCMBUAOC ,
     &            NCMAFFBP ,NCMAFFOC ,NCMAGFBP ,NCMAGFOC ,NCMADFBP ,
     &            NCMADFOC ,NCMAVFBP ,NCMAVFOC ,NCMABFBP ,NCMABFOC ,
     &            NCMDACBP ,NCMDACOC ,NCMDPABP ,NCMDPAOC ,NCMDREBP ,
     &            NCMDREOC ,NCMDBLBP ,NCMDBLOC ,NCMRBLN  ,NCMIOM0  ,
     &            NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,NCMIOMSN ,NCMRBVC  ,
     &            NCMRBPIO ,NCMRBOE  ,NCMDEV2  ,NCMSYPC  ,NCMTELID ,
     &            NCMTETII ,NCMTELTI ,NCMTELNI ,NCMPILID ,NCMPITII ,
     &            NCMPILTI ,NCMPILNI ,NCMTORB  ,NCM1DVC  ,NCMTORDE
      USE YOMCMBDY , ONLY :
     &            NCMSCBAA ,NCMSCBIA ,NCMSCKP  ,NCMSCIRF ,NCMSCIRS ,
     &            NCMSCDIS ,NTLIDBP  ,NTLIDOC  ,NTMWLBP  ,NTMWLOC  ,
     &            NTTROBP  ,NTTROOC  ,NTDPABP  ,NTDPAOC  ,NTCPABP  ,
     &            NTCPAOC  ,NTBPABP  ,NTBPAOC  ,NTAPABP  ,NTAPAOC  ,
     &            NTSURBP  ,NTSUROC  ,NTSWLBP  ,NTSWLOC  ,NTSTLBP  ,
     &            NTSTLOC  ,NPLIDBP  ,NPLIDOC  ,NPMWLBP  ,NPMWLOC  ,
     &            NPTROBP  ,NPTROOC  ,NPDPABP  ,NPDPAOC  ,NPCPABP  ,
     &            NPCPAOC  ,NPBPABP  ,NPBPAOC  ,NPAPABP  ,NPAPAOC  ,
     &            NPSURBP  ,NPSUROC  ,NPSWLBP  ,NPSWLOC  ,NPSTLBP  ,
     &            NPSTLOC  ,
     &            NCMSSCCF ,NCMSSCBW ,NCMSSANP
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NSTBCD   ,
     &            NSTB86   ,NSTB87   ,NSST     ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,
     &            NSCATT   ,NRARAD
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,EPSMAC
      USE YOMNMEV  , ONLY : NMXREV1  ,NR1EVENT ,NMXREV2  ,NR2EVENT ,
     &            NMXDEV1  ,ND1EVENT ,NMXDEV2  ,ND2EVENT ,NMXRBLE  ,
     &            NRBLEVEN ,NMXDBLE  ,NDBLEVEN
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT(KREPL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(KREPL)

     & ,IREPEV1(JPMXRE1),IREPBLE(JPMXRBLE),IREPEV2(JPMXRE2)
     & ,IDATEV1(JPMXDE1),IDATBLE(JPMXDBLE),IDATEV2(JPMXDE2)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PRINT CMA REPORT HEADER
!                       -----------------------


!*          1.0         CRACK REPORT PACKED INFO.


!*          1.0.1       REPORT FLAGS

      ILTFLG = IBITS(KREPORT(NCMRFL),NLTFLBP,NLTFLOC)
      IHMLAT = IBITS(ILTFLG,NHMSBP,NHMSOC)
      IQCLAT = IBITS(ILTFLG,NQCSBP,NQCSOC)
      IORLAT = IBITS(ILTFLG,NORFBP,NORFOC)
      IFLLAT = IBITS(ILTFLG,NFLGBP,NFLGOC)
      IHQLAT = IBITS(ILTFLG,NHMSBP,NHMSOC)

      ILNFLG = IBITS(KREPORT(NCMRFL),NLNFLBP,NLNFLOC)
      IHMLON = IBITS(ILNFLG,NHMSBP,NHMSOC)
      IQCLON = IBITS(ILNFLG,NQCSBP,NQCSOC)
      IORLON = IBITS(ILNFLG,NORFBP,NORFOC)
      IFLLON = IBITS(ILNFLG,NFLGBP,NFLGOC)
      IHQLON = IBITS(ILNFLG,NHMSBP,NHMSOC)

      IDTFLG = IBITS(KREPORT(NCMRFL),NDTFLBP,NDTFLOC)
      IHMDAT = IBITS(IDTFLG,NHMSBP,NHMSOC)
      IQCDAT = IBITS(IDTFLG,NQCSBP,NQCSOC)
      IORDAT = IBITS(IDTFLG,NORFBP,NORFOC)
      IFLDAT = IBITS(IDTFLG,NFLGBP,NFLGOC)
      IHQDAT = IBITS(IDTFLG,NHMSBP,NHMSOC)

      ITMFLG = IBITS(KREPORT(NCMRFL),NTMFLBP,NTMFLOC)
      IHMTIM = IBITS(ITMFLG,NHMSBP,NHMSOC)
      IQCTIM = IBITS(ITMFLG,NQCSBP,NQCSOC)
      IORTIM = IBITS(ITMFLG,NORFBP,NORFOC)
      IFLTIM = IBITS(ITMFLG,NFLGBP,NFLGOC)
      IHQTIM = IBITS(ITMFLG,NHMSBP,NHMSOC)

      IALFLG = IBITS(KREPORT(NCMRFL),NALFLBP,NALFLOC)
      IHMALT = IBITS(IALFLG,NHMSBP,NHMSOC)
      IQCALT = IBITS(IALFLG,NQCSBP,NQCSOC)
      IORALT = IBITS(IALFLG,NORFBP,NORFOC)
      IFLALT = IBITS(IALFLG,NFLGBP,NFLGOC)
      IHQALT = IBITS(IALFLG,NHMSBP,NHMSOC)

!*          1.0.2       REPORT STATUS

      IRACT  = IBITS(KREPORT(NCMRST),NCMRACBP,NCMRACOC)
      IRPAS  = IBITS(KREPORT(NCMRST),NCMRPABP,NCMRPAOC)
      IRREJ  = IBITS(KREPORT(NCMRST),NCMRREBP,NCMRREOC)
      IRBLI  = IBITS(KREPORT(NCMRST),NCMRBLBP,NCMRBLOC)

!*          1.0.3       REPORT EVENTS (PART 1)

      DO JRE1 = 1 , NMXREV1
        CALL SRGEVENT('GET E',KREPORT(NCMREV1),NR1EVENT(JRE1),
     &   IREPEV1(JRE1)                   )
      ENDDO

!*          1.0.4       REPORT BLACKLIST EVENTS

      DO JRBLE= 1 , NMXRBLE
        CALL SRGEVENT('GET E',KREPORT(NCMRBLE),NRBLEVEN(JRBLE),
     &   IREPBLE(JRBLE)                   )
      ENDDO

!*          1.0.5       INSTRUMENT TYPE/CODE TYPE/RETRIEVAL TYPE ETC.

      ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )
      INSTYP = IBITS(KREPORT(NCMOCH),NINSTBP,NINSTOC)
      IRETYP = IBITS(KREPORT(NCMOCH),NRETTBP,NRETTOC)
      IGAREA = IBITS(KREPORT(NCMOCH),NARETBP,NARETOC)

!*          1.1         PRINT FIXED PART

      WRITE(NOUT,
     &     '(''0*************************CMA REPORT*************'',
     &       ''*************'')')

      WRITE(NOUT,'(''0'',8(I9,1X))')
     &                   KREPORT(NCMRLN  ),KREPORT(NCMIRLN ),
     &                   KREPORT(NCMHLN  ),KREPORT(NCMIHLN ),
     &                   KREPORT(NCMHFLN ),KREPORT(NCMFHILN),
     &                   KREPORT(NCMFHCLN),KREPORT(NCMOHILN)
      WRITE(NOUT,'('' '',8(I9,1X))')
     &                   KREPORT(NCMBLN  ),KREPORT(NCMBILN ),
     &                   KREPORT(NCMBFL  ),KREPORT(NCMBFIL ),
     &                   KREPORT(NCMBRL  ),KREPORT(NCMBRIL ),
     &                   KREPORT(NCMBTL  ),KREPORT(NCMBTIL )
      WRITE(NOUT,'('' '',6(I9,1X))')
     &                   KREPORT(NCMONM  ),
     &                   KREPORT(NCMOTP  ),ICDTYP           ,
     &                   INSTYP           ,IRETYP           ,
     &                   KREPORT(NCMSTD  )

      WRITE(NOUT,'('' '',4(I9,1X),1X,8(A1),1X,1X,I9)')
     &                   KREPORT(NCMDAT ),KREPORT(NCMETM ),
     &                   KREPORT(NCMNLV ),KREPORT(NCMBOX ),
     &                   KREPORT(NCMSID ),KREPORT(NCMSID2),
     &                   KREPORT(NCMSID3),KREPORT(NCMSID4),
     &                   KREPORT(NCMSID5),KREPORT(NCMSID6),
     &                   KREPORT(NCMSID7),KREPORT(NCMSID8),
     &                   IGAREA

      ZLAT =  PREPORT(NCMLAT)*RDEGREE
      ZLON =  PREPORT(NCMLON)*RDEGREE
      WRITE(NOUT,'('' '',6(F9.2,1X))')
     &                   ZLAT            ,ZLON            ,
     &                   PREPORT(NCMTLA ),PREPORT(NCMTLO ),
     &                   PREPORT(NCMALT ),PREPORT(NCMMOR )

      WRITE(NOUT,'('' '',5(I1,1X),1X,
     &                   5(I1,1X),1X,
     &                   5(I1,1X),1X,
     &                   5(I1,1X),1X,
     &                   5(I1,1X)    )')
     &             IHMLAT,IQCLAT,IORLAT,IFLLAT,IHQLAT,
     &             IHMLON,IQCLON,IORLON,IFLLON,IHQLON,
     &             IHMDAT,IQCDAT,IORDAT,IFLDAT,IHQDAT,
     &             IHMTIM,IQCTIM,IORTIM,IFLTIM,IHQTIM,
     &             IHMALT,IQCALT,IORALT,IFLALT,IHQALT

      WRITE(NOUT,'('' '',4(I1,1X))') IRACT,IRPAS,IRREJ,IRBLI

      WRITE(NOUT,'('' '',30(I1,1X))') IREPEV1
      WRITE(NOUT,'('' '',30(I1,1X))') IREPBLE

!*          1.2         OBS./CODE TYPE DEPENDENT PART

      IOFF   = NCMFHL
      IOBTYP = KREPORT(NCMOTP)
      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)  

!*          1.3         SYNOP

      IF(IOBTYP.EQ.NSYNOP)                     THEN

!*          1.3.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.3.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

        WRITE(NOUT,'('' '',I9,1X)') INSTRTP

!*          1.3.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO

        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.3.3       MODEL PROFILE

        IF(LMODPRF.AND.LMPSYNOP)     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.3.3.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.3.3.2     UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.4         AIREP

      ELSEIF(IOBTYP.EQ.NAIREP)                THEN

!*          1.4.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.4.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

!*          1.4.1.2     FLIGHT PHASE

        IPHASE  = IBITS(INSSPEC,NPHFLBP(ICDSQNO        ),
     &   NPHFLOC(ICDSQNO        ) )

        WRITE(NOUT,'('' '',2(I9,1X))') INSTRTP,IPHASE

!*          1.4.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO
        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.4.3       MODEL PROFILE

        IF(LMODPRF.AND.LMPAIREP)     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) -1

!*          1.4.3.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.4.3.2     UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4) 
          ENDDO
        ENDIF

!*          1.5         SATOB

      ELSEIF(IOBTYP.EQ.NSATOB)                THEN

!*          1.5.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.5.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

!*          1.5.1.2     I1

        I1      = IBITS(INSSPEC,NSBI1BP(ICDSQNO        ),
     &   NSBI1OC(ICDSQNO        ) )

!*          1.5.1.3     I2I2

        I2I2    = IBITS(INSSPEC,NSBI2BP(ICDSQNO        ),
     &   NSBI2OC(ICDSQNO        ) ) 

        WRITE(NOUT,'('' '',3(I9,1X))') INSTRTP,I1,I2I2

!*          1.5.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO

        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.5.3       CLOUD MOTION COMP. METHOD

        ZCLMCM = PREPORT(IOFF+NCMSBCMM)

!*          1.5.4       INS. DATA USED IN PROC.

        ZIDUIP = PREPORT(IOFF+NCMSBIUP)

        IF( ICDTYP.EQ.NSTBCD.OR.
     &      ICDTYP.EQ.NSTB86.OR.
     &      ICDTYP.EQ.NSST      )     THEN

!*          1.5.5       DATA PROC. TECHNIQUE USED

          ZDPTU  = PREPORT(IOFF+NCMSBDPT)

          WRITE(NOUT,'('' '',3(F9.2,1X))') ZCLMCM,ZIDUIP,ZDPTU

        ELSEIF( ICDTYP.EQ.NSTB87 )     THEN

!*          1.5.6       QUALITY INDICATOR 1,2,3

          ZAMQI1 = PREPORT(IOFF+NCMSBQI1)
          ZAMQI2 = PREPORT(IOFF+NCMSBQI2)
          ZAMQI3 = PREPORT(IOFF+NCMSBQI3)

          WRITE(NOUT,'('' '',5(F9.2,1X))')
     &               ZCLMCM,ZIDUIP,ZAMQI1,ZAMQI2,ZAMQI3

        ENDIF

!*          1.5.6       MODEL PROFILE

        IF(LMODPRF.AND.LMPSATOB)     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.5.6.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.5.6.2     UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.6         DRIBU

      ELSEIF(IOBTYP.EQ.NDRIBU)                THEN

!*          1.6.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.6.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

!*          1.6.1.2     K2

        IK2     = IBITS(INSSPEC,NDK2BP (ICDSQNO        ),
     &   NDK2OC (ICDSQNO        ) )

!*          1.6.1.3     K3

        IK3     = IBITS(INSSPEC,NDK3BP (ICDSQNO        ),
     &   NDK3OC (ICDSQNO        ) ) 

!*          1.6.1.4     K4

        IK4     = IBITS(INSSPEC,NDK4BP (ICDSQNO        ),
     &   NDK4OC (ICDSQNO        ) ) 

        WRITE(NOUT,'('' '',4(I9,1X))') INSTRTP,IK2,IK3,IK4

!*          1.6.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO
        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.6.3       MODEL PROFILE

        IF(LMODPRF.AND.LMPDRIBU)     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) -1

!*          1.6.3.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.6.3.2     UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.7         TEMP

      ELSEIF(IOBTYP.EQ.NTEMP )                THEN

!*          1.7.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.7.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

        WRITE(NOUT,'('' '',I9,1X)') INSTRTP

!*          1.7.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO

        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.7.3       MODEL PROFILE

        IF(LMODPRF.AND.LMPTEMP )     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.7.3.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.7.3.2     UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.8         PILOT

      ELSEIF(IOBTYP.EQ.NPILOT)                THEN

!*          1.8.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.8.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

        WRITE(NOUT,'('' '',I9,1X)') INSTRTP

!*          1.8.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO

        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.8.3       MODEL PROFILE

        IF(LMODPRF.AND.LMPPILOT)     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.8.3.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.8.3.2     UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.9         SATEM/TOVS/LEVEL-1C/SSMI/TRMM

      ELSEIF(IOBTYP.EQ.NSATEM)                THEN

!*          1.9.1       INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.9.1.1     INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

!*          1.9.1.2     SATEM

        IF(ICDTYP.EQ.NSTMCD)               THEN
          II3   = IBITS(INSSPEC,NSMI3BP(ICDSQNO        ),
     &     NSMI3OC(ICDSQNO        ) )
          II4   = IBITS(INSSPEC,NSMI4BP(ICDSQNO        ),
     &     NSMI4OC(ICDSQNO        ) )
          II2I2 = IBITS(INSSPEC,NSMI2BP(ICDSQNO        ),
     &     NSMI2OC(ICDSQNO        ) )
          II1   = IBITS(INSSPEC,NSMI1BP(ICDSQNO        ),
     &     NSMI1OC(ICDSQNO        ) )

          WRITE(NOUT,'('' '',5(I9,1X))') INSTRTP,II3,II4,II2I2,II1

!*          1.9.1.3     LOW/HIGH RES. TOVS

        ELSEIF(ICDTYP.EQ.NSTOVS.OR.
     &   ICDTYP.EQ.NGTHR2.OR.
     &   ICDTYP.EQ.NGTHR1    )     THEN
          IA    = IBITS(INSSPEC,NTOAABP(ICDSQNO        ),
     &     NTOAAOC(ICDSQNO        ) )
          IB    = IBITS(INSSPEC,NTOBBBP(ICDSQNO        ),
     &     NTOBBOC(ICDSQNO        ) )
          IC    = IBITS(INSSPEC,NTOCCBP(ICDSQNO        ),
     &     NTOCCOC(ICDSQNO        ) )
          IV    = IBITS(INSSPEC,NTOVVBP(ICDSQNO        ),
     &     NTOVVOC(ICDSQNO        ) )
          IW    = IBITS(INSSPEC,NTOWWBP(ICDSQNO        ),
     &     NTOWWOC(ICDSQNO        ) )
          IX    = IBITS(INSSPEC,NTOXXBP(ICDSQNO        ),
     &     NTOXXOC(ICDSQNO        ) )
          IY    = IBITS(INSSPEC,NTOYYBP(ICDSQNO        ),
     &     NTOYYOC(ICDSQNO        ) )
          IZ    = IBITS(INSSPEC,NTOZZBP(ICDSQNO        ),
     &     NTOZZOC(ICDSQNO        ) )

          WRITE(NOUT,'('' '',9(I9,1X))') INSTRTP,IA,IB,IC,IV,IW,IX,
     &     IY,IZ

!*          1.9.1.4     LEVEL-1C RADIANCES

        ELSEIF(ICDTYP.EQ.NGTHRB    )     THEN
          IA    = IBITS(INSSPEC,NTOAABP(ICDSQNO        ),
     &     NTOAAOC(ICDSQNO        ) )
          IB    = IBITS(INSSPEC,NTOBBBP(ICDSQNO        ),
     &     NTOBBOC(ICDSQNO        ) )
          IC    = IBITS(INSSPEC,NTOCCBP(ICDSQNO        ),
     &     NTOCCOC(ICDSQNO        ) )
          IV    = IBITS(INSSPEC,NTOVVBP(ICDSQNO        ),
     &     NTOVVOC(ICDSQNO        ) )
          IW    = IBITS(INSSPEC,NTOWWBP(ICDSQNO        ),
     &     NTOWWOC(ICDSQNO        ) )
          IX    = IBITS(INSSPEC,NTOXXBP(ICDSQNO        ),
     &     NTOXXOC(ICDSQNO        ) )
          IY    = IBITS(INSSPEC,NTOYYBP(ICDSQNO        ),
     &     NTOYYOC(ICDSQNO        ) )
          IZ    = IBITS(INSSPEC,NTOZZBP(ICDSQNO        ),
     &     NTOZZOC(ICDSQNO        ) )

          WRITE(NOUT,'('' '',9(I9,1X))') INSTRTP,IA,IB,IC,IV,IW,IX,
     &     IY,IZ

!*          1.9.1.5     SSMI/TRMM

        ELSEIF(ICDTYP.EQ.NSSMI )          THEN
          WRITE(NOUT,'('' '',I9)') INSTRTP
        ENDIF

!*          1.9.2       REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO

        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.9.3       CHECK IF HIGH RES. TOVS

        IF(ICDTYP.EQ.NGTHR2.OR.
     &   ICDTYP.EQ.NGTHR1    )            THEN
          IF(LTOVSOH)                         THEN

!*          1.9.3.1     PASSED ON PARAMETERS
!                       ( 1. SOLAR ELEVATION
!                         2. SAT. CHANNEL(S) USED IN COMP.
!                         3. SAT. DATA PROCESSING TEC. USED)
!                         4. SATELLITE LOCATION COUNTER
!                         5. VERTICAL SIGNIFICANCE 1
!                         6. OZON
!                         7. VERTICAL SIGNIFICANCE 2
!                         8. PRESSURE 1
!                         9. CLOUD COVER
!                        10. VERTICAL SIGNIFICANCE 3
!                        12. HEIGHT OF LAND SURFACE
!                        13. SKIN TEMPERATURE
!                        14. PRESSURE 2
!                        15. VERTICAL SIGNIFICANCE 4 )  

            IF(LTOPASS)      THEN  
              ZSOLEL   = PREPORT(IOFF+NCMSOE )
              ZSCHAN   = PREPORT(IOFF+NCMCHU )
              ZSDPT    = PREPORT(IOFF+NCMDPT )
              ZSATLOC  = PREPORT(IOFF+NCMSLC )
              ZVERSI1  = PREPORT(IOFF+NCMVS1 )
              ZOZON    = PREPORT(IOFF+NCMOZO )
              ZVERSI2  = PREPORT(IOFF+NCMVS2 )
              ZPRES1   = PREPORT(IOFF+NCMPP1 )
              ZCLCOV   = PREPORT(IOFF+NCMCLC )
              ZVERSI3  = PREPORT(IOFF+NCMVS3 )
              ZLSQUA   = PREPORT(IOFF+NCMLSQ )
              ZHEILS   = PREPORT(IOFF+NCMHLS )
              ZSKINT   = PREPORT(IOFF+NCMSKT )
              ZPRES2   = PREPORT(IOFF+NCMPP2 )
              ZVERSI4  = PREPORT(IOFF+NCMVS4 )

              WRITE(NOUT,'('' '',6(F9.2,1X))')
     &         ZSOLEL,ZSCHAN,ZSDPT,ZSATLOC,ZVERSI1,ZOZON
              WRITE(NOUT,'('' '',6(F9.2,1X))')
     &         ZVERSI2,ZPRES1,ZCLCOV,ZVERSI3,ZLSQUA,ZHEILS
              WRITE(NOUT,'('' '',3(F9.2,1X))')
     &         ZSKINT,ZPRES2,ZVERSI4
            ENDIF

!*          1.9.3.2     1D VAR PARAMETERS:

            IF(LTO1DVA)        THEN

!*          1.9.3.2.1   VARIAOIUS 1D VAR INFORMATIONS:
!                        1. ITERRATION NUMBER
!                        2. ERROR(S)
!                        3. SATELLITE CHANNEL(S) USED
!                        4. SATELLITE CHANNEL(S) USED
!                        5. PRESAT SUMMARY FLAGS
!                        6. NO. OF ITERATIONS FOR CONVERGENCE
!                        7. FAILURE INDICATOR

              Z1DVITN= PREPORT(IOFF+NCM1DIT)

              Z1DVER = PREPORT(IOFF+NCM1DER)

              Z1DVCU = PREPORT(IOFF+NCM1DCU )
              Z1DVCU1= PREPORT(IOFF+NCM1DCU1)

              Z1DVPF = PREPORT(IOFF+NCM1DPF)

              Z1DVIT = PREPORT(IOFF+NCM11DIN)

              Z1DVFI = PREPORT(IOFF+NCM11DFI)

              WRITE(NOUT,'('' '',7(F9.2,1X))')
     &         Z1DVITN,Z1DVER,Z1DVCU,Z1DVCU1,Z1DVPF,
     &         Z1DVIT ,Z1DVFI
            ENDIF

!*          1.9.3.2.2   1D VAR SINGLE LEVEL VARIABLE

            IF(LTO1DSL)        THEN
              IAUXOFF = IOFF + NCM11DS - 1
              ZBSURP  = PREPORT(IAUXOFF+NCM1DBP )
              ZASURP  = PREPORT(IAUXOFF+NCM1DAP )
              ZBSKIT  = PREPORT(IAUXOFF+NCM1DBST)
              ZASKIT  = PREPORT(IAUXOFF+NCM1DAST)
              ZB2MT   = PREPORT(IAUXOFF+NCM1DB2T)
              ZA2MT   = PREPORT(IAUXOFF+NCM1DA2T)
              ZB2MQ   = PREPORT(IAUXOFF+NCM1DB2Q)
              ZA2MQ   = PREPORT(IAUXOFF+NCM1DA2Q)
              ZBMSE   = PREPORT(IAUXOFF+NCM1DBME)
              ZAMSE   = PREPORT(IAUXOFF+NCM1DAME)
              ZBTCO   = PREPORT(IAUXOFF+NCM1DBTO)
              ZATCO   = PREPORT(IAUXOFF+NCM1DATO)
              ZBCTP   = PREPORT(IAUXOFF+NCM1DBCP)
              ZACTP   = PREPORT(IAUXOFF+NCM1DACP)
              ZBCLA   = PREPORT(IAUXOFF+NCM1DBCA)
              ZACLA   = PREPORT(IAUXOFF+NCM1DACA)

              WRITE(NOUT,'('' '',8(F9.2,1X))')  
     &         ZBSURP,ZBSKIT,ZB2MT,ZB2MQ,ZBMSE,ZBTCO,ZBCTP,ZBCLA
              WRITE(NOUT,'('' '',8(F9.2,1X))')  
     &         ZASURP,ZASKIT,ZA2MT,ZA2MQ,ZAMSE,ZATCO,ZACTP,ZACLA
            ENDIF

!*          1.9.3.2.3   1D VAR LEVELS X 5/7 VARIABLES(1. P
!                                                     2. T
!                                                     3. T
!                                                     4. Q
!                                                     5. Q
!                                                     6. O
!                                                     7. O)

            IF(LTO1DUL)       THEN
              IAUXOFF = IOFF + NCM11DL - 1
              IF(NO1DVVA.EQ.5.OR.NO1DVVA.EQ.7) THEN
                DO JLEV = 1 , NO1DVLV
                  ILEV = JLEV - 1

                  IPPPOIN = NCM1DVP + ILEV*NO1DVVA
                  Z1DVPP  = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVT1+ ILEV*NO1DVVA
                  Z1DVTT1 = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVT2+ ILEV*NO1DVVA
                  Z1DVTT2 = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVQ1+ ILEV*NO1DVVA
                  Z1DVQQ1 = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVQ2+ ILEV*NO1DVVA
                  Z1DVQQ2 = PREPORT(IAUXOFF+IPPPOIN)

                  IF(NO1DVVA.EQ.7) THEN
                    IPPPOIN = NCM1DVO1+ ILEV*NO1DVVA
                    Z1DVOO1 = PREPORT(IAUXOFF+IPPPOIN)

                    IPPPOIN = NCM1DVO2+ ILEV*NO1DVVA

                    Z1DVOOO = PREPORT(IAUXOFF+IPPPOIN)
                    WRITE(NOUT,'('' '',7(F9.2,1X))')
     &               Z1DVPP ,Z1DVTT1,Z1DVTT2,Z1DVQQ1,Z1DVQQ2,
     &               Z1DVOO1,Z1DVOOO
                  ELSE
                    WRITE(NOUT,'('' '',5(F9.2,1X))')
     &               Z1DVPP,Z1DVTT1,Z1DVTT2,Z1DVQQ1,Z1DVQQ2
                  ENDIF

                ENDDO
              ELSE
                WRITE(NOUT,'(''0ERROR IN PRTCMA'')')
                WRITE(NOUT,'('' PROBLEM WITH TOVS'',
     &           '' 1D VAR NO. OF VARIABLES'')')
                CALL ENDRUN
              ENDIF
            ENDIF

!*          1.9.3.2.4   BIAS CORRECTION SECTION

            IF(LTOBICO)       THEN
              ZBICOP1= PREPORT(IOFF+NCM1BCP1)
              ZBICOP2= PREPORT(IOFF+NCM1BCP2)
              ZBICOP3= PREPORT(IOFF+NCM1BCP3)
              ZBICOP4= PREPORT(IOFF+NCM1BCP4)
              ZBICOP5= PREPORT(IOFF+NCM1BCP5)
              ZBICOP6= PREPORT(IOFF+NCM1BCP6)
              ZBICOP7= PREPORT(IOFF+NCM1BCP7)
              ZBICOP8= PREPORT(IOFF+NCM1BCP8)
              WRITE(NOUT,'('' '',8(F9.2,1X))')
     &         ZBICOP1,ZBICOP2,ZBICOP3,ZBICOP4,ZBICOP5,ZBICOP6,
     &         ZBICOP7,ZBICOP8
            ENDIF
          ENDIF
        ENDIF

!*          1.9.4       CHECK IF LEVEL-1C RADIANCES

        IF(ICDTYP.EQ.NGTHRB    )            THEN
          IF(LATOVOH)                         THEN

!*          1.9.4.1     PASSED ON PARAMETERS
!                       ( 1. SOLAR ELEVATION
!                         2. SAT. CHANNEL(S) USED IN COMP.
!                         3. SAT. DATA PROCESSING TEC. USED)
!                         4. SATELLITE LOCATION COUNTER
!                         5. VERTICAL SIGNIFICANCE 1
!                         6. OZON
!                         7. VERTICAL SIGNIFICANCE 2
!                         8. PRESSURE 1
!                         9. CLOUD COVER
!                        10. VERTICAL SIGNIFICANCE 3
!                        11. LAND/SEA QUALIFIER
!                        12. HEIGHT OF LAND SURFACE
!                        13. SKIN TEMPERATURE
!                        14. PRESSURE 2
!                        15. VERTICAL SIGNIFICANCE 4 )  

            IF(LATPASS)                         THEN
              ZSOLEL   = PREPORT(IOFF+NCMSSIA)
              ZSCHAN   = PREPORT(IOFF+NCMSCLA)
              ZSDPT    = PREPORT(IOFF+NCMFOVA)
              ZSATLOC  = PREPORT(IOFF+NCMSTHA)
              ZVERSI1  = PREPORT(IOFF+NCMSAZA)
              ZOZON    = PREPORT(IOFF+NCMSABA)
              ZVERSI2  = PREPORT(IOFF+NCMSOZA)
              ZPRES1   = PREPORT(IOFF+NCMSOBA)
              ZCLCOV   = PREPORT(IOFF+NCMCLCA)
              ZVERSI3  = PREPORT(IOFF+NCMVS3A)
              ZLSQUA   = PREPORT(IOFF+NCMLSQA)
              ZHEILS   = PREPORT(IOFF+NCMHLSA)
              ZSKINT   = PREPORT(IOFF+NCMSKTA)
              ZPRES2   = PREPORT(IOFF+NCMPP2A)
              ZVERSI4  = PREPORT(IOFF+NCMVS4A)

              WRITE(NOUT,'('' '',6(F9.2,1X))')
     &         ZSOLEL,ZSCHAN,ZSDPT,ZSATLOC,ZVERSI1,ZOZON
              WRITE(NOUT,'('' '',6(F9.2,1X))')
     &         ZVERSI2,ZPRES1,ZCLCOV,ZVERSI3,ZLSQUA,ZHEILS
              WRITE(NOUT,'('' '',3(F9.2,1X))')
     &         ZSKINT,ZPRES2,ZVERSI4
            ENDIF

!*          1.9.4.2     1D VAR PARAMETERS:


!*          1.9.4.2.1   VARIAOIUS 1D VAR INFORMATIONS:
!                        1. ITERRATION NUMBER
!                        2. ERROR(S)
!                        3. SATELLITE CHANNEL(S) USED
!                        4. SATELLITE CHANNEL(S) USED
!                        5. PRESAT SUMMARY FLAGS
!                        6. NO. OF ITERATIONS FOR CONVERGENCE
!                        7. FAILURE INDICATOR

            IF(LAT1DVA)                         THEN
              Z1DVITN= PREPORT(IOFF+NCM1DITA)

              Z1DVER = PREPORT(IOFF+NCM1DERA)

              Z1DVCU = PREPORT(IOFF+NCM1DCUA )
              Z1DVCU1= PREPORT(IOFF+NCM1DCU1A)

              Z1DVPF = PREPORT(IOFF+NCM1DPFA)

              Z1DVIT = PREPORT(IOFF+NCM11DINA)

              Z1DVFI = PREPORT(IOFF+NCM11DFIA)

              WRITE(NOUT,'('' '',7(F9.2,1X))')
     &         Z1DVITN,Z1DVER,Z1DVCU,Z1DVCU1,Z1DVPF,
     &         Z1DVIT ,Z1DVFI
            ENDIF

!*          1.9.4.2.2   1D VAR SINGLE LEVEL VARIABLE

            IF(LAT1DSL)                         THEN
              IAUXOFF = IOFF + NCM11DSA - 1
              ZBSURP  = PREPORT(IAUXOFF+NCM1DBPA )
              ZASURP  = PREPORT(IAUXOFF+NCM1DAPA )
              ZBSKIT  = PREPORT(IAUXOFF+NCM1DBSTA)
              ZASKIT  = PREPORT(IAUXOFF+NCM1DASTA)
              ZB2MT   = PREPORT(IAUXOFF+NCM1DB2TA)
              ZA2MT   = PREPORT(IAUXOFF+NCM1DA2TA)
              ZB2MQ   = PREPORT(IAUXOFF+NCM1DB2QA)
              ZA2MQ   = PREPORT(IAUXOFF+NCM1DA2QA)
              ZBMSE   = PREPORT(IAUXOFF+NCM1DBMEA)
              ZAMSE   = PREPORT(IAUXOFF+NCM1DAMEA)
              ZBTCO   = PREPORT(IAUXOFF+NCM1DBTOA)
              ZATCO   = PREPORT(IAUXOFF+NCM1DATOA)
              ZBCTP   = PREPORT(IAUXOFF+NCM1DBCPA)
              ZACTP   = PREPORT(IAUXOFF+NCM1DACPA)
              ZBCLA   = PREPORT(IAUXOFF+NCM1DBCAA)
              ZACLA   = PREPORT(IAUXOFF+NCM1DACAA)

              WRITE(NOUT,'('' '',8(F9.2,1X))')  
     &         ZBSURP,ZBSKIT,ZB2MT,ZB2MQ,ZBMSE,ZBTCO,ZBCTP,ZBCLA
              WRITE(NOUT,'('' '',8(F9.2,1X))')  
     &         ZASURP,ZASKIT,ZA2MT,ZA2MQ,ZAMSE,ZATCO,ZACTP,ZACLA
            ENDIF

!*          1.9.4.2.3   1D VAR LEVELS X 5/7 VARIABLES(1. P
!                                                     2. T
!                                                     3. T
!                                                     4. Q
!                                                     5. Q
!                                                     6. O
!                                                     7. O)

            IF(LAT1DUL)                         THEN
              IAUXOFF = IOFF + NCM11DLA - 1
              IF(NO1DVVAA.EQ.5.OR.NO1DVVAA.EQ.7) THEN
                DO JLEV = 1 , NO1DVLVA
                  ILEV = JLEV - 1

                  IPPPOIN = NCM1DVPA + ILEV*NO1DVVAA
                  Z1DVPP  = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVT1A+ ILEV*NO1DVVAA
                  Z1DVTT1 = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVT2A+ ILEV*NO1DVVAA
                  Z1DVTT2 = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVQ1A+ ILEV*NO1DVVAA
                  Z1DVQQ1 = PREPORT(IAUXOFF+IPPPOIN)

                  IPPPOIN = NCM1DVQ2A+ ILEV*NO1DVVAA
                  Z1DVQQ2 = PREPORT(IAUXOFF+IPPPOIN)

                  IF(NO1DVLVA.EQ.7)    THEN
                    IPPPOIN = NCM1DVO1A+ ILEV*NO1DVVAA
                    Z1DVOO1 = PREPORT(IAUXOFF+IPPPOIN)

                    IPPPOIN = NCM1DVO2A+ ILEV*NO1DVVAA
                    Z1DVOO2 = PREPORT(IAUXOFF+IPPPOIN)
                    WRITE(NOUT,'('' '',7(F9.2,1X))')
     &               Z1DVPP ,Z1DVTT1,Z1DVTT2,Z1DVQQ1,Z1DVQQ2,
     &               Z1DVOO1,Z1DVOO2
                  ELSE
                    WRITE(NOUT,'('' '',5(F9.2,1X))')
     &               Z1DVPP,Z1DVTT1,Z1DVTT2,Z1DVQQ1,Z1DVQQ2
                  ENDIF

                ENDDO
              ELSE
                WRITE(NOUT,'(''0ERROR IN PRTCMA'')')
                WRITE(NOUT,'('' PROBLEM WITH LEVEL-1C RADIANCES'',
     &           '' 1D VAR NO. OF VARIABLES'')')
                CALL ENDRUN
              ENDIF
            ENDIF

!*          1.9.4.2.4   BIAS CORRECTION SECTION

            IF(LATBICO)       THEN
              ZBICOP1= PREPORT(IOFF+NCM1BCP1A)
              ZBICOP2= PREPORT(IOFF+NCM1BCP2A)
              ZBICOP3= PREPORT(IOFF+NCM1BCP3A)
              ZBICOP4= PREPORT(IOFF+NCM1BCP4A)
              ZBICOP5= PREPORT(IOFF+NCM1BCP5A)
              ZBICOP6= PREPORT(IOFF+NCM1BCP6A)
              ZBICOP7= PREPORT(IOFF+NCM1BCP7A)
              ZBICOP8= PREPORT(IOFF+NCM1BCP8A)
              ZBICOP9= PREPORT(IOFF+NCM1BCP9A)
              ZBICOP10= PREPORT(IOFF+NCM1BCP10A)
              ZBICOP11= PREPORT(IOFF+NCM1BCP11A)
              ZBICOP12= PREPORT(IOFF+NCM1BCP12A)
              ZBICOP13= PREPORT(IOFF+NCM1BCP13A)
              ZBICOP14= PREPORT(IOFF+NCM1BCP14A)
              ZBICOP15= PREPORT(IOFF+NCM1BCP15A)
              ZBICOP16= PREPORT(IOFF+NCM1BCP16A)
              WRITE(NOUT,'('' '',8(F9.2,1X))')
     &         ZBICOP1,ZBICOP2,ZBICOP3,ZBICOP4,ZBICOP5,ZBICOP6,
     &         ZBICOP7,ZBICOP8,
     &         ZBICOP9,ZBICOP10,ZBICOP11,ZBICOP12,ZBICOP13,
     &         ZBICOP14,
     &         ZBICOP15,ZBICOP16 
            ENDIF
          ENDIF
        ENDIF

!*          1.9.5       CHECK IF SSMI/TRMM

        IF(ICDTYP.EQ.NSSMI )                THEN
          IF(LSSMIOH)                         THEN

!*          1.9.5.0     MANDTORY PARAMETERS

            ZORBNO   = PREPORT(IOFF+NCMORNO )
            ZSCANLN  = PREPORT(IOFF+NCMSLNO )
            ZPNASCA  = PREPORT(IOFF+NCMPNAS )
            ZTOSUR   = PREPORT(IOFF+NCMTOS  )
            ZVERSG   = PREPORT(IOFF+NCMVSG  )
            ZENITA   = PREPORT(IOFF+NCMZAN  )
            WRITE(NOUT,'('' '',6(F11.2,1X))')
     &       ZORBNO,ZSCANLN,ZPNASCA,ZTOSUR,ZVERSG,ZENITA

!*          1.9.5.1     PASSED ON PARAMETERS

            IF(LSSPASS)            THEN

              ZLAT1    = PREPORT(IOFF+NCME1LA )
              ZLON1    = PREPORT(IOFF+NCME1LO )
              ZTOSUR1  = PREPORT(IOFF+NCME1TS )
              ZVERSG1  = PREPORT(IOFF+NCME1VS )
              ZBRT11   = PREPORT(IOFF+NCME1BT1)
              ZBRT12   = PREPORT(IOFF+NCME1BT2)
              WRITE(NOUT,'('' '',6(F11.2,1X))')
     &         ZLAT1,ZLON1,ZTOSUR1,ZVERSG1,ZBRT11,ZBRT12

              ZLAT2    = PREPORT(IOFF+NCME2LA )
              ZLON2    = PREPORT(IOFF+NCME2LO )
              ZTOSUR2  = PREPORT(IOFF+NCME2TS )
              ZVERSG2  = PREPORT(IOFF+NCME2VS )
              ZBRT21   = PREPORT(IOFF+NCME2BT1)
              ZBRT22   = PREPORT(IOFF+NCME2BT2)
              WRITE(NOUT,'('' '',6(F11.2,1X))')
     &         ZLAT2,ZLON2,ZTOSUR2,ZVERSG2,ZBRT21,ZBRT22

              ZLAT3    = PREPORT(IOFF+NCME3LA )
              ZLON3    = PREPORT(IOFF+NCME3LO )
              ZTOSUR3  = PREPORT(IOFF+NCME3TS )
              ZVERSG3  = PREPORT(IOFF+NCME3VS )
              ZBRT31   = PREPORT(IOFF+NCME3BT1)
              ZBRT32   = PREPORT(IOFF+NCME3BT2)
              WRITE(NOUT,'('' '',6(F11.2,1X))')
     &         ZLAT3,ZLON3,ZTOSUR3,ZVERSG3,ZBRT31,ZBRT32

              ZTIMQ1   = PREPORT(IOFF+NCME1TQ )
              ZDATE1   = PREPORT(IOFF+NCME1DA )
              ZTIME1   = PREPORT(IOFF+NCME1TI )
              WRITE(NOUT,'('' '',3(F11.2,1X))')
     &         ZTIMQ1,ZDATE1,ZTIME1

              ZTIMQ2   = PREPORT(IOFF+NCME2TQ )
              ZDATE2   = PREPORT(IOFF+NCME2DA )
              ZTIME2   = PREPORT(IOFF+NCME2TI )
              WRITE(NOUT,'('' '',3(F11.2,1X))')
     &         ZTIMQ2,ZDATE2,ZTIME2

              ZTIMQ3   = PREPORT(IOFF+NCME3TQ )
              ZDATE3   = PREPORT(IOFF+NCME3DA )
              ZTIME3   = PREPORT(IOFF+NCME3TI )
              WRITE(NOUT,'('' '',3(F11.2,1X))')
     &         ZTIMQ3,ZDATE3,ZTIME3
            ENDIF

!*          1.9.5.2     1D VAR SSMI/TRMM RELATED PARAMETERS:
!                        1. SSMI/TRMM SURFACE TYPE
!                        2. 1D VAR SURFACE TYPE QC
!                        3. 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                        4. 1D VAR FAILURE INDICATOR
!                        5. 1D VAR ESTIMATE OF SCATTERING
!                        6. SSMI/TRMM INDEPENDENT SCATTERING INDEX
!                        7. 1D VAR ESTIMATE OF RAIN RATE
!                        8. SSMI/TRMM INDEPENDENT ESTIMATE OF RAIN RATE
!                        9. 1D VAR RETRIEVED ERROR FOR TPW
!                       10. 1D VAR RETRIEVED ERROR FOR WIND SPEED
!                       11. 1D VAR RETRIEVED ERROR FOR CLOUD LIQUIED
!                           WATER PATH
!                       12. INDEPENDENT ESTIMATE OF ERROR FOR TPW
!                       13. INDEPENDENT ESTIMATE OF ERROR FOR WIND
!                           SPEED
!                       14. INDEPENDENT ESTIMATE OF ERROR FOR CLOUD
!                           LIQUIED WATER PATH

            IF(LSS1DVA)               THEN
              ZSURTYP  = PREPORT(IOFF+NCMSSMST)
              ZSURTQC  = PREPORT(IOFF+NCM1DSTQ)
              ZNOITER  = PREPORT(IOFF+NCM1DNIT)
              ZFAILIN  = PREPORT(IOFF+NCM1DFIN)
              Z1DESSC  = PREPORT(IOFF+NCMIES  )
              ZSSMISI  = PREPORT(IOFF+NCMSSISI)
              Z1DVERR  = PREPORT(IOFF+NCM1DERR)
              ZSSMERR  = PREPORT(IOFF+NCMSSERR)
              Z1DVETP  = PREPORT(IOFF+NCM1DREP)
              Z1DVEWI  = PREPORT(IOFF+NCM1DREW)
              Z1DVECL  = PREPORT(IOFF+NCM1DREC)
              ZINEETP  = PREPORT(IOFF+NCMIEREP)
              ZINEEWI  = PREPORT(IOFF+NCMIEREW)
              ZINEECL  = PREPORT(IOFF+NCMIEREC)
              WRITE(NOUT,'('' '',7(F11.2,1X))')
     &         ZSURTYP,ZSURTQC,ZNOITER,ZFAILIN,Z1DESSC,ZSSMISI,Z1DVERR
              WRITE(NOUT,'('' '',7(F11.2,1X))')
     &         ZSSMERR,Z1DVETP,Z1DVEWI,Z1DVECL,ZINEETP,ZINEEWI,ZINEECL
            ENDIF

!*          1.9.5.3     1D VAR SINGLE LEVEL VARIABLE

            IF(LSS1DSL)               THEN
              IAUXOFF = IOFF + NCM11DSS - 1
              ZBSURP  = PREPORT(IAUXOFF+NCM1BPS )
              ZBSKINT = PREPORT(IAUXOFF+NCM1BSTS)
              ZB2MTEM = PREPORT(IAUXOFF+NCM1B2TS)
              WRITE(NOUT,'('' '',3(F11.2,1X))')
     &         ZBSURP,ZBSKINT,ZB2MTEM

              ZB2MQ   = PREPORT(IAUXOFF+NCM1B2QS)
              ZA2MQ   = PREPORT(IAUXOFF+NCM1A2QS)
              WRITE(NOUT,'('' '',2(F11.2,1X))')
     &         ZB2MQ,ZA2MQ

              ZBPWC   = PREPORT(IAUXOFF+NCM1BPWS)
              ZAPWC   = PREPORT(IAUXOFF+NCM1APWS)
              ZIPWC   = PREPORT(IAUXOFF+NCMSIPWS)
              WRITE(NOUT,'('' '',3(F11.2,1X))')
     &         ZBPWC,ZAPWC,ZIPWC

              ZBCLW   = PREPORT(IAUXOFF+NCM1BCLS)
              ZACLW   = PREPORT(IAUXOFF+NCM1ACLS)
              ZICLW   = PREPORT(IAUXOFF+NCMSICLS)
              WRITE(NOUT,'('' '',3(F11.2,1X))')
     &         ZBCLW,ZACLW,ZICLW

              ZB10U   = PREPORT(IAUXOFF+NCM1BSUS)
              ZB10V   = PREPORT(IAUXOFF+NCM1BSVS)
              ZA10W   = PREPORT(IAUXOFF+NCM1ASWS)
              ZI10W   = PREPORT(IAUXOFF+NCMSISWS)
              WRITE(NOUT,'('' '',4(F11.2,1X))')
     &         ZB10U,ZB10V,ZA10W,ZI10W
            ENDIF

!*          1.9.5.4     1D VAR LEVELS X 7 VARIABLES

            IF(LSS1DUL)               THEN
              IAUXOFF = IOFF + NCM11DLS - 1
              DO JLEV = 1 , NO1DVLVS
                ILEV = JLEV - 1

                IPPPOIN = NCM1DVPS + ILEV*NO1DVVAS
                Z1DVPP  = PREPORT(IAUXOFF+IPPPOIN)

                IPPPOIN = NCM1DVBT + ILEV*NO1DVVAS
                Z1DVBTT = PREPORT(IAUXOFF+IPPPOIN)
                IPPPOIN = NCM1DVAT + ILEV*NO1DVVAS
                Z1DVATT = PREPORT(IAUXOFF+IPPPOIN)

                IPPPOIN = NCM1DVBQ + ILEV*NO1DVVAS
                Z1DVBQQ = PREPORT(IAUXOFF+IPPPOIN)
                IPPPOIN = NCM1DVAQ + ILEV*NO1DVVAS
                Z1DVAQQ = PREPORT(IAUXOFF+IPPPOIN)

                IPPPOIN = NCM1DVBC + ILEV*NO1DVVAS
                Z1DVBCL = PREPORT(IAUXOFF+IPPPOIN)
                IPPPOIN = NCM1DVAC + ILEV*NO1DVVAS
                Z1DVACL = PREPORT(IAUXOFF+IPPPOIN)

                WRITE(NOUT,'('' '',7(F11.2,1X))')
     &           Z1DVPP,Z1DVBTT,Z1DVATT,Z1DVBQQ,Z1DVAQQ
     &           ,              Z1DVBCL,Z1DVACL

              ENDDO
            ENDIF
          ENDIF
        ENDIF

!*          1.9.6       MODEL PROFILE

        IF(LMODPRF.AND.LMPSATEM)     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.9.6.1     SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.9.6.2     UPPERAIR VARIABLES

          DO JU = 0 , NOMODLV-1
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.10        PAOB

      ELSEIF(IOBTYP.EQ.NPAOB )                THEN

!*          1.10.1      INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.10.1.1    INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

        WRITE(NOUT,'('' '',I9,1X)') INSTRTP

!*          1.10.2      REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO
        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.10.3      MODEL PROFILE

        IF(LMODPRF.AND.LMPPAOB )     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.10.3.1    SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.10.3.2    UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.11        SCATT

      ELSEIF(IOBTYP.EQ.NSCATT)                THEN

!*          1.11.1      INSTRUMENT SPECIFICATION

        INSSPEC = KREPORT(IOFF+NCMINS (ICDSQNO,IOTSQNO))

!*          1.11.1.1    INSTRUMENT TYPE

        INSTRTP = IBITS(INSSPEC,NCMITBP(ICDSQNO,IOTSQNO),
     &   NCMITOC(ICDSQNO,IOTSQNO) )

        WRITE(NOUT,'('' '',I9,1X)') INSTRTP

!*          1.11.2      REPORT EVENTS (PART 2)

        IREVEN2 = KREPORT(IOFF+NCMREV2(ICDSQNO,IOTSQNO))
        DO JRE2 = 1 , NMXREV2
          CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),
     &     IREPEV2(JRE2)                   )
        ENDDO

        WRITE(NOUT,'('' '',30(I1,1X))') IREPEV2

!*          1.11.3      SATELLITE TRACK/CELL NO./PRODUCT FLAG

        ZSATTRA = PREPORT(IOFF+NCMSCSAT)
        ICELLNO = KREPORT(IOFF+NCMSCCNO)
        IPROFLG = KREPORT(IOFF+NCMSCPFL)

        WRITE(NOUT,'('' '',F9.2,1X,I9,1X,I10)')
     &   ZSATTRA,ICELLNO,IPROFLG

!*          1.11.4      MODEL PROFILE

        IF(LMODPRF.AND.LMPSCAT )     THEN
          IOFFM = IOFF + NCMMOPR(ICDSQNO,IOTSQNO) - 1

!*          1.11.4.1    SURFACE VARIABLES

          DO JS = 1 , NOMODSV
            WRITE(NOUT,'('' '',F9.2,1X)') PREPORT(IOFFM+JS)
          ENDDO
          IOFFM = IOFFM + NOMODSV

!*          1.11.4.2    UPPERAIR VARIABLES

          DO JU = 1 , NOMODLV
            WRITE(NOUT,'('' '',4(F9.2,1X))') 
     &            PREPORT(IOFFM+JU+1),
     &            PREPORT(IOFFM+JU+2),
     &            PREPORT(IOFFM+JU+3),
     &            PREPORT(IOFFM+JU+4)
          ENDDO
        ENDIF

!*          1.12        RAW RADIANCE

      ELSEIF(IOBTYP.EQ.NRARAD)                THEN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             PRINT CMA BODY
!                       --------------


!*          2.0         LOOP OVER REPORT'S BODY

      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))
      ICMAPO = KREPORT(NCMHLN)
      DO J = ISTART,IEND,ISKIP

!*          2.1         FIXED PART

        WRITE(NOUT,'(''0'')')

!*          2.1.1       SET PRINTING MULTIPLICATION FACTOR

        ZMULV = 1.
        ZMULD = 1.
        IF(KREPORT(ICMAPO+NCMVNM).EQ.NVNUMB(63))      THEN
          ZMULV = 100000.
          ZMULD = 100000.
        ENDIF
        IF(KREPORT(ICMAPO+NCMVNM).EQ.NVNUMB( 5).OR.
     &   KREPORT(ICMAPO+NCMVNM).EQ.NVNUMB( 7)    )  THEN
          ZMULV =    100.
          ZMULD =    100.
        ENDIF

!*          2.1.2       CRACK PRESSURE/VARIABLE FLAGS

        IPPFLG = IBITS(KREPORT(ICMAPO+NCMRDFL),NCMBPFBP,NCMBPFOC)
        IPPHMF = IBITS(IPPFLG,NCMBHSBP,NCMBHSOC)
        IPPQCS = IBITS(IPPFLG,NCMBQSBP,NCMBQSOC)
        IPPORF = IBITS(IPPFLG,NCMBORBP,NCMBOROC)
        IPPFLA = IBITS(IPPFLG,NCMBFLBP,NCMBFLOC)
        IPPFSH = IBITS(IPPFLG,NCMBSHBP,NCMBSHOC)
        IPPJCO = IBITS(IPPFLG,NCMBPABP,NCMBPAOC)
        IPPUSD = IBITS(IPPFLG,NCMBUABP,NCMBUAOC)

        IVAFLG = IBITS(KREPORT(ICMAPO+NCMRDFL),NCMBVFBP,NCMBVFOC)
        IVAHMF = IBITS(IVAFLG,NCMBHSBP,NCMBHSOC)
        IVAQCS = IBITS(IVAFLG,NCMBQSBP,NCMBQSOC)
        IVAORF = IBITS(IVAFLG,NCMBORBP,NCMBOROC)
        IVAFLA = IBITS(IVAFLG,NCMBFLBP,NCMBFLOC)
        IVAFSH = IBITS(IVAFLG,NCMBSHBP,NCMBSHOC)
        IVAJCO = IBITS(IVAFLG,NCMBPABP,NCMBPAOC)
        IVAUSD = IBITS(IVAFLG,NCMBUABP,NCMBUAOC)

!*          2.1.3       CRACK ANALYSIS FLAGS

        IANFLG  = KREPORT(ICMAPO+NCMFLG )
        IAFINF = IBITS(IANFLG,NCMAFFBP,NCMAFFOC)
        IAFRGF = IBITS(IANFLG,NCMAGFBP,NCMAGFOC)
        IADEPF = IBITS(IANFLG,NCMADFBP,NCMADFOC)
        IAVQCF = IBITS(IANFLG,NCMAVFBP,NCMAVFOC)
        IABLAF = IBITS(IANFLG,NCMABFBP,NCMABFOC)

!*          2.1.4       CRACK DATUM STATUS

        IDACT  = IBITS(KREPORT(ICMAPO+NCMDSTA),NCMDACBP,NCMDACOC)
        IDPAS  = IBITS(KREPORT(ICMAPO+NCMDSTA),NCMDPABP,NCMDPAOC)
        IDREJ  = IBITS(KREPORT(ICMAPO+NCMDSTA),NCMDREBP,NCMDREOC)
        IDBLI  = IBITS(KREPORT(ICMAPO+NCMDSTA),NCMDBLBP,NCMDBLOC)

!*          2.1.5       CRACK DATUM EVENTS (PART 1)

        IDEV1   = KREPORT(ICMAPO+NCMDEV1)
        DO JDE1 = 1 , NMXDEV1
          CALL SRGEVENT('GET E',IDEV1,ND1EVENT(JDE1),
     &     IDATEV1(JDE1)        )
        ENDDO

!*          2.1.6       CRACK DATUM BLACKLIST EVENTS

        IDBLE   = KREPORT(ICMAPO+NCMDBLE)
        DO JDBLE= 1 , NMXDBLE
          CALL SRGEVENT('GET E',IDBLE,NDBLEVEN(JDBLE),
     &     IDATBLE(JDBLE)       )
        ENDDO

!*          2.1.7       PRINT IT


        WRITE(NOUT,'('' '',3(I9,1X),2(F9.2,1X))')
     &   KREPORT(ICMAPO+NCMVNM ),
     &   KREPORT(ICMAPO+NCMESQN),
     &   KREPORT(ICMAPO+NCMVCO ),
     &   PREPORT(ICMAPO+NCMPPP ),
     &   PREPORT(ICMAPO+NCMPRL )

        ZVAR = PREPORT(ICMAPO+NCMVAR)
        ZOMF = PREPORT(ICMAPO+NCMOMF)
        ZOMA = PREPORT(ICMAPO+NCMOMN)
        IF(ZVAR.NE.RMDI) ZVAR = ZVAR * ZMULV
        IF(ZOMF.NE.RMDI) ZOMF = ZOMF * ZMULD
        IF(ZOMA.NE.RMDI) ZOMA = ZOMA * ZMULD
        WRITE(NOUT,'('' '',3(F9.2,1X))')
     &   ZVAR,ZOMF,ZOMA

        ZOER = PREPORT(ICMAPO+NCMOER)
        ZFER = PREPORT(ICMAPO+NCMFOE)
        ZRER = PREPORT(ICMAPO+NCMRER)
        ZFGE = PREPORT(ICMAPO+NCMFGE)
        ZPER = PREPORT(ICMAPO+NCMPER)
        ZFGC1= PREPORT(ICMAPO+NCMFGC1)
        ZFGC2= PREPORT(ICMAPO+NCMFGC2)
        IF(ZOER .NE.RMDI)   ZOER  = ZOER  * ZMULV
        IF(ZFER .NE.RMDI)   ZFER  = ZFER  * ZMULV
        IF(ZRER .NE.RMDI)   ZRER  = ZRER  * ZMULV
        IF(ZFGE .NE.RMDI)   ZFGE  = ZFGE  * ZMULV
        IF(ZPER .NE.RMDI)   ZPER  = ZPER  * ZMULV
        IF(ZFGC1.NE.RMDI)   ZFGC1 = ZFGC1 * 100.
        WRITE(NOUT,'('' '',7(F9.2,1X))')
     &   ZOER,ZFER,ZRER,ZFGE,ZPER,ZFGC1,ZFGC2

        WRITE(NOUT,'('' '',7(I1,1X),5X,7(I1,1X))')
     &   IPPHMF,IPPQCS,IPPORF,IPPFLA,IPPFSH,IPPJCO,IPPUSD,
     &   IVAHMF,IVAQCS,IVAORF,IVAFLA,IVAFSH,IVAJCO,IVAUSD

        WRITE(NOUT,'('' '',5(I1,1X))') IAFINF,IAFRGF,IADEPF,IAVQCF,
     &   IABLAF

        WRITE(NOUT,'('' '',4(I1,1X))') IDACT,IDPAS,IDREJ,IDBLI

        WRITE(NOUT,'('' '',30(I1,1X))') IDATEV1
        WRITE(NOUT,'('' '',30(I1,1X))') IDATBLE

!*          2.2         RUN DEPENDENT PART

        ICMARPO = ICMAPO + NCMFBL
        IF(LINCREM)   THEN

!*          2.2.1       INCREMENTAL

          DO JUADD = 1 , NRESUPD  
            ZIOM0 = PREPORT(ICMARPO+NCMIOM0(JUADD))
            ZIFC1 = PREPORT(ICMARPO+NCMIFC1(JUADD))
            ZIFC2 = PREPORT(ICMARPO+NCMIFC2(JUADD))
            ZIOMN = PREPORT(ICMARPO+NCMIOMN(JUADD))
            IF(ZIOM0.NE.RMDI)  ZIOM0 = ZIOM0 * ZMULD
            IF(ZIFC1.NE.RMDI)  ZIFC1 = ZIFC1 * ZMULD
            IF(ZIFC2.NE.RMDI)  ZIFC2 = ZIFC2 * ZMULD
            IF(ZIOMN.NE.RMDI)  ZIOMN = ZIOMN * ZMULD
            WRITE(NOUT,'('' '','' UPDATE: '',I5)') JUADD
            WRITE(NOUT,'('' '',4(F9.2,1X))') ZIOM0,ZIFC1,ZIFC2,ZIOMN
            IF(NODEPT.GT.0)      THEN
              DO JDEP = 1 , NODEPT
                ZDEP = PREPORT(ICMARPO+NCMIOMSN(JDEP,JUADD))
                IF(ZDEP.NE.RMDI)  ZDEP = ZDEP * ZMULD
                WRITE(NOUT,'('' '',F9.2,1X)') ZDEP
              ENDDO
            ENDIF
          ENDDO

!*          2.2.1.1     CANARI (FRENCH OI)

          IF(LCANARI)      THEN
            WRITE(NOUT,'('' '',I9,1X,2(F9.2,1X))')
     &      KREPORT(ICMARPO+NCMRBVC ),
     &      PREPORT(ICMARPO+NCMRBPIO),PREPORT(ICMARPO+NCMRBOE)
          ENDIF

!*          2.2.2       NON-INCREMENTAL

        ELSE
          IF(NODEPT.GT.0)      THEN
            DO JDEP = 1 , NODEPT
              ZDEP = PREPORT(ICMARPO+NCMIOMSN(JDEP,    1))
              IF(ZDEP.NE.RMDI)  ZDEP = ZDEP * ZMULD
              WRITE(NOUT,'('' '',F10.2,1X)') ZDEP
            ENDDO
          ENDIF

          IF(LCANARI)      THEN
            WRITE(NOUT,'('' '',I9,1X,2(F9.2,1X))')
     &      KREPORT(ICMARPO+NCMRBVC ),
     &      PREPORT(ICMARPO+NCMRBPIO),PREPORT(ICMARPO+NCMRBOE)
          ENDIF
        ENDIF

!*          2.3         OBS./CODE TYPE DEPENDENT PART

        ICMATPO = ICMAPO + NCMFBL + NCMRBLN

!*          2.4         SYNOP

        IF(IOBTYP.EQ.NSYNOP)                     THEN

!*          2.4.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.4.2       PRESSURE CODE

          WRITE(NOUT,'('' '',I9,1X)') KREPORT(ICMATPO+NCMSYPC)

!*          2.5         AIREP

        ELSEIF(IOBTYP.EQ.NAIREP)                THEN

!*          2.5.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.6         SATOB

        ELSEIF(IOBTYP.EQ.NSATOB)                THEN

!*          2.6.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.7         DRIBU

        ELSEIF(IOBTYP.EQ.NDRIBU)                THEN

!*          2.7.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.8         TEMP

        ELSEIF(IOBTYP.EQ.NTEMP )                THEN

!*          2.8.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.8.2       LEVEL ID.

          ILEVID = IBITS(KREPORT(ICMATPO+NCMTELID),NTLIDBP,NTLIDOC)
          IMAXW  = IBITS(ILEVID,NTMWLBP,NTMWLOC)
          ITROP  = IBITS(ILEVID,NTTROBP,NTTROOC)
          IDPART = IBITS(ILEVID,NTDPABP,NTDPAOC)
          ICPART = IBITS(ILEVID,NTCPABP,NTCPAOC)
          IBPART = IBITS(ILEVID,NTBPABP,NTBPAOC)
          IAPART = IBITS(ILEVID,NTAPABP,NTAPAOC)
          ISURF  = IBITS(ILEVID,NTSURBP,NTSUROC)
          ISIGW  = IBITS(ILEVID,NTSWLBP,NTSWLOC)
          ISIGT  = IBITS(ILEVID,NTSTLBP,NTSTLOC)

          WRITE(NOUT,'('' '',9(I1,1X))') 
     &     IMAXW,ITROP,IDPART,ICPART,IBPART,IAPART,ISURF,ISIGW,ISIGT

!*          2.8.3       TIME/LAT/LON INCREMENTS

          ZTIMINC = PREPORT(ICMATPO+NCMTETII)
          ZLATINC = PREPORT(ICMATPO+NCMTELTI)
          ZLONINC = PREPORT(ICMATPO+NCMTELNI)

          WRITE(NOUT,'('' '',3(F9.2,1X))') ZTIMINC,ZLATINC,ZLONINC

!*          2.9         PILOT

        ELSEIF(IOBTYP.EQ.NPILOT)                THEN

!*          2.9.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.9.2       LEVEL ID.

          ILEVID = IBITS(KREPORT(ICMATPO+NCMPILID),NPLIDBP,NPLIDOC)
          IMAXW  = IBITS(ILEVID,NPMWLBP,NPMWLOC)
          ITROP  = IBITS(ILEVID,NPTROBP,NPTROOC)
          IDPART = IBITS(ILEVID,NPDPABP,NPDPAOC)
          ICPART = IBITS(ILEVID,NPCPABP,NPCPAOC)
          IBPART = IBITS(ILEVID,NPBPABP,NPBPAOC)
          IAPART = IBITS(ILEVID,NPAPABP,NPAPAOC)
          ISURF  = IBITS(ILEVID,NPSURBP,NPSUROC)
          ISIGW  = IBITS(ILEVID,NPSWLBP,NPSWLOC)
          ISIGT  = IBITS(ILEVID,NPSTLBP,NPSTLOC)

          WRITE(NOUT,'('' '',9(I1,1X))') 
     &     IMAXW,ITROP,IDPART,ICPART,IBPART,IAPART,ISURF,ISIGW,ISIGT

!*          2.9.3       TIME/LAT/LON INCREMENTS

          ZTIMINC = PREPORT(ICMATPO+NCMPITII)
          ZLATINC = PREPORT(ICMATPO+NCMPILTI)
          ZLONINC = PREPORT(ICMATPO+NCMPILNI)

          WRITE(NOUT,'('' '',3(F9.2,1X))') ZTIMINC,ZLATINC,ZLONINC

!*          2.10        SATEM

        ELSEIF(IOBTYP.EQ.NSATEM)                THEN

!*          2.10.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.10.2      IF TOVS RADIANCE(2. RADIANCE BIAS
!                                        3. 1D VAR RADIANCE COST
!                                        4. RADIANCE DEPARTURE  )

          IF(ICDTYP.EQ.NGTHR2.OR.
     &     ICDTYP.EQ.NGTHR1    )   THEN
            ZRADBIA =  PREPORT(ICMATPO+NCMTORB )
            ZRADCOS =  PREPORT(ICMATPO+NCM1DVC )
            ZRADDEP =  PREPORT(ICMATPO+NCMTORDE)

            WRITE(NOUT,'('' '',3(F9.2,1X))') ZRADBIA,ZRADCOS,ZRADDEP
          ENDIF

!*          2.10.3      IF LEVEL-1C RADIANCE(2. RADIANCE BIAS
!                                         3. 1D VAR RADIANCE COST
!                                         4. RADIANCE DEPARTURE  )

          IF(ICDTYP.EQ.NGTHRB    )   THEN
            ZRADBIA =  PREPORT(ICMATPO+NCMTORB )
            ZRADCOS =  PREPORT(ICMATPO+NCM1DVC )
            ZRADDEP =  PREPORT(ICMATPO+NCMTORDE)

            WRITE(NOUT,'('' '',3(F9.2,1X))') ZRADBIA,ZRADCOS,ZRADDEP
          ENDIF

!*          2.10.4      IF SSMI/TRMM RADIANCE(2. RADIANCE BIAS
!                                             3. 1D VAR RADIANCE COST
!                                             4. RADIANCE DEPARTURE
!                                             5. CHANNEL C. FREQUENCY
!                                             6. CHANNEL BAND WIDTH
!                                             7. ANTENNA POLARISATION)

          IF(ICDTYP.EQ.NSSMI     )   THEN
            ZRADBIA =  PREPORT(ICMATPO+NCMTORB )
            ZRADCOS =  PREPORT(ICMATPO+NCM1DVC )
            ZRADDEP =  PREPORT(ICMATPO+NCMTORDE)
            ZCHCEFR =  PREPORT(ICMATPO+NCMSSCCF)
            ZCHBAWI =  PREPORT(ICMATPO+NCMSSCBW)
            ZANTPO  =  PREPORT(ICMATPO+NCMSSANP)

            WRITE(NOUT,'('' '',6(F9.2,1X))')
     &       ZRADBIA,ZRADCOS,ZRADDEP,ZCHCEFR,ZCHBAWI,ZANTPO
          ENDIF

!*          2.11        PAOB

        ELSEIF(IOBTYP.EQ.NPAOB )                THEN

!*          2.11.1       DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.12        SCATT

        ELSEIF(IOBTYP.EQ.NSCATT)                THEN

!*          2.12.1      DATUM EVENTS (PART 2)

          IDEV2 = KREPORT(ICMATPO+NCMDEV2(ICDSQNO,IOTSQNO))
          DO JDE2 = 1 , NMXDEV2
            CALL SRGEVENT('GET E',IDEV2,ND2EVENT(JDE2,IOTSQNO),
     &       IDATEV2(JDE2)                   )
          ENDDO

          WRITE(NOUT,'('' '',30(I1,1X))') IDATEV2

!*          2.12.2      BEAM AZIMUTH/INCIDENCE ANGELS, Kp, RESIDUALS
!                       AND DIRECTIONAL SKILL

          ZBEAMAZ = PREPORT(ICMATPO+NCMSCBAA)
          ZBEAMIA = PREPORT(ICMATPO+NCMSCBIA)
          ZKP     = PREPORT(ICMATPO+NCMSCKP )
          ZRESFS  = PREPORT(ICMATPO+NCMSCIRF)
          ZRESSS  = PREPORT(ICMATPO+NCMSCIRS)
          ZDIRSK  = PREPORT(ICMATPO+NCMSCDIS)

          WRITE(NOUT,'('' '',6(F9.2,1X))')
     &     ZBEAMAZ,ZBEAMIA,ZKP,ZRESFS,ZRESSS,ZDIRSK

!*          2.13        RAW RADIANCE

        ELSEIF(IOBTYP.EQ.NRARAD)                THEN
        ENDIF

!*          2.15        ADJUST INNER POINTER

        ICMAPO=ICMAPO+KREPORT(NCMBLN)

!*          2.16        ADJUST INNER POINTER

      ENDDO
!*
!-----------------------------------------------------------------------

!        3.            RETURN
!                      ------

      RETURN
      END SUBROUTINE PRTCMA
