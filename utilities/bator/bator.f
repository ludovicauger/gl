C 1 "bator.f"
      PROGRAM BATOR
C
C--------------------------------------------------------------------
C  DK BATOR : constitution d'un CMAFOC a partir d'un fichier d'obser-
C  --------   vations idoine, issu de la BDM (via OULAN)
C  Auteur                : Ph. Caille                  04/01/96
C  Derniere modification :
C--------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 14 "bator.f"
C
C
C--------------------------------------------------------------------
C
C  - 1 -  Initialisations generales
C         -------------------------
C
 100  CONTINUE
C
      CALL BATOR_INIT
C
C--------------------------------------------------------------------
C
C  - 2 -  Traitement des observations
C         ---------------------------
C
 200  CONTINUE
C
      CALL BATOR_TICOLI
C
C
C-------------------------------------------------------------------
C
      STOP
      END
C 1 "bator_aero.f"
      SUBROUTINE BATOR_AERO(KOBS,POBS,KDIM,KNBOBS,KADRO,CDSID,
     S                      KNBAI,KPROAI)
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

C 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV  = 68    , JPNOTP  = 10    , JPPDDR  = 1024  )
      PARAMETER ( JPTDDR  = 3072  , JPNXBDM = 250   , JPXOLN  = 10000 )
      PARAMETER ( JPNVAS  = 9     , JPNBDB  = 10000 , JPONCZ  = 14    )
      PARAMETER ( JPNNCZ  = 7     , JPONCH  = 3     , JPNNCH  = 3     )
      PARAMETER ( JPXSAT  = 6     , JPXCAN  = 27    , JPXANG  = 18    )
      PARAMETER ( JPXNBV  = 2000  , JPXNBMV = 500                     )
      PARAMETER ( JPEOTO  = 5     , JPEOPO  = 5     , JPNVS   = 19    )
      PARAMETER ( JPXDIMI = 7500000         , JPXDIMO = 20000000      )
C-----------------------------------------------------------------------------------------
C 12 "bator_aero.f"

C 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
C 13 "bator_aero.f"

C 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
C 14 "bator_aero.f"

C 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
C 15 "bator_aero.f"

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 16 "bator_aero.f"

C 1 "yomatms.h"
C-----------------------------------------------------------------------------------------
C  CD YOMATMS  : comdeck des tableaux et constantes relatifs a la definition
C  ----------    de l'athmosphere standard
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      REAL   RATMSZ(JPNVAS),RATMST(JPNVAS),RATMSP(JPNVAS),RDTDZ(JPNVAS)
C
      COMMON / YOMATMS / RATMSZ,RATMST,RATMSP,RDTDZ
C-----------------------------------------------------------------------------------------
C 17 "bator_aero.f"

C 1 "yomctpm.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCTPM  : comdeck des types de messages dans la BDM
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      CHARACTER CLNMS(JPNXBDM)*10
C
      COMMON / YOMCTPM / CLNMS
C-----------------------------------------------------------------------------------------
C 18 "bator_aero.f"

C 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme BATOR
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMDIRS / LMODAI,LINCRE,NRESUPD,NODEPT
C-----------------------------------------------------------------------
C 19 "bator_aero.f"

C 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : comdeck contenant la date et le reseau du fichier traite
C  ----------
C  Auteur        : Ph. Caille                                  01/97
C-----------------------------------------------------------------------
      COMMON / YOMDATE / NDATE,NRESO
C-----------------------------------------------------------------------
C 20 "bator_aero.f"
C
      CHARACTER CDSID(KNBOBS)*8
      INTEGER   KOBS(KDIM),KADRO(KNBOBS)
      INTEGER   KPROTP(JPNOTP)
      REAL      POBS(KDIM)
C
      CHARACTER CLSD*8,CLSDA*8,CLSIDA(KNBAI)*8,CLSTR(JPXNBV)*8
      CHARACTER CLDRES*14,CLDREF*14,CLDOBS*14,CLAMJ*8,CLHMS*6
      INTEGER   IADRA(KNBAI),IADRAP(KNBAI)
      INTEGER   INBAV(JPXNBV),IPRAV(JPXNBV),ICODAC(JPXNBMV)
C
      INTEGER   ISUITE(1,KNBAI),IWORK(65536),INDEX(KNBAI)
C
      INBAI = 0
      INBAM = 0
      INBAC = 0
C
C-------------------------------------------------------------------
C
C  - 1 -  Tri des messages
C         ----------------
C
C  - 1.1 -  tri par indicatif d'aeronef
C           ---------------------------
C
      INBSID = 0
      DO J=1,KNBAI
        IADO  = KADRO(KPROAI+J)
        CLSDA = CDSID(KPROAI+J)
        IOCH  = MOD( KOBS(IADO+NCIOCH) , 1000 )
        IF ( IOCH.EQ.NAIRCD ) THEN
          INBAI = INBAI + 1
        ELSE IF ( IOCH.EQ.NAMDAR ) THEN
          INBAM = INBAM + 1
        ELSE IF ( IOCH.EQ.NACARS ) THEN
          INBAC = INBAC + 1
        ENDIF
        ILELA = 0
        DO JS=1,INBSID
          IF ( CLSDA.EQ.CLSTR(JS) ) ILELA = JS
        ENDDO
        IF ( ILELA.EQ.0 ) THEN
          INBSID        = INBSID + 1
          CLSTR(INBSID) = CLSDA
          ILELA         = INBSID
        ENDIF
        ISUITE(1,J) = ILELA*100000 + J
      ENDDO
C
      IMODE   = 0
C
      CALL BATOR_TRI(IMODE,IWORK,ISUITE,INDEX,KNBAI)
C
      DO J=1,KNBAI
        INDICE    = MOD( ISUITE(1,INDEX(J)) , 100000 )
        IADRA(J)  = KADRO(KPROAI+INDICE)
        CLSIDA(J) = CDSID(KPROAI+INDICE)
      ENDDO
C
      INBAV = 0
      IPRAV = -1
      CLSD  = '        '
      INBV  = 0
C
      DO J=1,KNBAI
        IF ( CLSIDA(J).NE.CLSD ) THEN
          INBV        = INBV + 1
          IPRAV(INBV) = J - 1
          CLSD        = CLSIDA(J)
        ENDIF
        INBAV(INBV) = INBAV(INBV) + 1
      ENDDO
C
C  - 1.2 -  pour chaque indicatif d'aeronef, tri par heure du message
C           ---------------------------------------------------------
C
      WRITE (CLDRES( 1: 8),'(  I8)') NDATE
      WRITE (CLDRES( 9:14),'(I6.6)') NRESO
      IMOINS = -43200
      CALL DAPLUSS(CLDRES,IMOINS,CLDREF)
      INBSID = 0
      DO JV=1,INBV
         DO JA=1,INBAV(JV)
          IADO = IADRA(IPRAV(JV)+JA)
          WRITE (CLDOBS( 1: 8),'(  I8)') KOBS(IADO+NCIDAT)
          WRITE (CLDOBS( 9:14),'(I6.6)') KOBS(IADO+NCIETM)
C         CALL ECARTDS(CLDOBS,CLDREF,INBSEC)
          CALL ECARTDS(CLDREF,CLDOBS,INBSEC)
          ISUITE(1,JA) = INBSEC*10000 + JA
        ENDDO
C
        IMODE   = 0
C
        CALL BATOR_TRI(IMODE,IWORK,ISUITE,INDEX,INBAV(JV))
C
        DO JA=1,INBAV(JV)
          INDICE               = MOD( ISUITE(1,INDEX(JA)) , 10000 )
          IADRAP(IPRAV(JV)+JA) = IADRA(IPRAV(JV)+INDICE)
        ENDDO
        DO JA=1,INBAV(JV)
          IADRA(IPRAV(JV)+JA) = IADRAP(IPRAV(JV)+JA)
        ENDDO
      ENDDO
C
C  - 1.3 -  controle
C           --------
C
      ICTRL = 0
      IF ( ICTRL.EQ.1 ) THEN
        DO JV=1,INBV
          WRITE (0,*) ' '
          WRITE (0,*) ' vol ',JV
          WRITE (0,*) ' '
          DO JA=1,INBAV(JV)
            IADO = IADRA(IPRAV(JV)+JA)
            IDAT = KOBS(IADO+NCIDAT)
            IETM = KOBS(IADO+NCIETM)
            IPPP = INT(POBS(IADO+NCILET+NCIPPP))
            IPHV = MOD( KOBS(IADO+NCIOCH)/10000 , 10 )
            WRITE (0,*) ' sid ',CLSIDA(IPRAV(JV)+JA),' dat ',IDAT,
     S                  ' etm ',IETM,' phv ',IPHV,' ppp ',IPPP
          ENDDO
        ENDDO
      ENDIF
C
C-------------------------------------------------------------------
C
C  - 2 -  Traitement sequentiel des vols
C         ------------------------------
C
C  Pour chaque vol    ICODAC  -1  non defini
C                              0  palier
C                              1  montee
C                              2  descente
C                              3  croisiere
C
      ITAERO  = 0
      INAISUP = 0
      INCMU   = 0
      INCMD   = 0
      INUI    = 0
      INDI    = 0
      INCI    = 0
      INII    = 0
      INAI    = 0
      INUO    = 0
      INDO    = 0
      INCO    = 0
      INCOG   = 0
      INPO    = 0
      INAO    = 0
      IFIN    = 0
      INBACM  = 0
C
      DO JV=1,INBV
        ITAERO = ITAERO + INBAV(JV)
        ICODAC = -1
C
C  - 2.1 -  levee d'ambiguite sur les phases de vol non definies
C           ----------------------------------------------------
C
        IPHVDEF = 0
        DO JA=1,INBAV(JV)
          IADO = IADRA(IPRAV(JV)+JA)
          IPHV = MOD( KOBS(IADO+NCIOCH)/10000 , 10 )
          IF ( IPHV.GE.3 .AND. IPHV.LE.6 ) IPHVDEF = 1
          IF ( IPHV.EQ.3 .OR. IPHV.EQ.4 ) THEN
            INCI = INCI + 1
          ELSE IF ( IPHV.EQ.5 ) THEN
            INUI = INUI + 1
          ELSE IF ( IPHV.EQ.6 ) THEN
            INDI = INDI + 1
          ELSE IF ( IPHV.EQ.7 ) THEN
            INII = INII + 1
          ELSE
            INAI = INAI + 1
          ENDIF
        ENDDO
C
C  - 2.2 -  traitement
C           ----------
C
        IOCH = MOD( KOBS(IADRA(IPRAV(JV)+1)+NCIOCH) , 1000 )
        IF ( IOCH.EQ.NAIRCD ) CYCLE

        IF ( INBAV(JV).EQ.1 ) THEN
          IADO = IADRA(IPRAV(JV)+1)
          IPHV = MOD( KOBS(IADO+NCIOCH)/10000 , 10 )
          IF ( IPHV.EQ.5 ) THEN
            INUO  = INUO + 1
          ELSE IF ( IPHV.EQ.6 ) THEN
            INDO  = INDO + 1
          ELSE IF ( IPHV.EQ.3 .OR. IPHV.EQ.4 ) THEN
            INCO  = INCO + 1
            INCOG = INCOG + 1
          ELSE
            INAO  = INAO + 1
          ENDIF
          CYCLE
        ENDIF
C
        DO JA=1,INBAV(JV)
          IAD1  = IADRA(IPRAV(JV)+JA)
          IPHV1 = MOD( KOBS(IAD1+NCIOCH)/10000 , 10 )
          IF ( ICODAC(JA).EQ.0 ) CYCLE
C
C  - 2.2.1 -  vol de croisiere
C             ----------------
C
          IF ( IPHV1.EQ.3 .OR. IPHV1.EQ.4 ) THEN
            ICODAC(JA) = 3
            IF ( JA.LT.INBAV(JV) ) THEN
              IAD2  = IADRA(IPRAV(JV)+JA+1)
              IPHV2 = MOD( KOBS(IAD2+NCIOCH)/10000 , 10 )
              IF ( IPHV2.EQ.7 ) ICODAC(JA+1) = 0
            ENDIF
C
C  - 2.2.2 -  cas de montee
C             -------------
C
          ELSE IF ( IPHV1.EQ.5 ) THEN
            INOUP      = INOUP + 1
            ICODAC(JA) = 1
            IF ( INOUP.EQ.1 ) INCMU  = INCMU + 1
C
            IF ( JA.EQ.INBAV(JV) ) THEN
              INOUP = 0
              INWUP = 0
            ELSE
              IAD2  = IADRA(IPRAV(JV)+JA+1)
              IPHV2 = MOD( KOBS(IAD2+NCIOCH)/10000 , 10 )
              IF ( IPHV2.EQ.5 ) THEN
                ICODAC(JA+1) = 1
              ELSE IF ( IPHV2.EQ.3 .OR. IPHV2.EQ.4
     S                             .OR. IPHV2.EQ.6 ) THEN
                INOUP        = 0
                ICODAC(JA+1) = ( (10-IPHV2)/3 ) + 1
              ELSE IF ( IPHV2.EQ.7 ) THEN
                ICODAC(JA+1) = 0
              ELSE
                ZP1   = POBS(IAD1+NCILET+NCIPPP)
                ZP2   = POBS(IAD2+NCILET+NCIPPP)
                IFLG1 = KOBS(IAD1+NCILET+NCIFLG)
                IFLGP = 0
                IF ( IFLG1.NE.NABSI ) IFLGP = MOD(IFLG1/10,10)/5
                IF ( IFLGP.GE.1 ) THEN
                  ICOEF  = 1
                  ZLIMDP = 50.
                ELSE
                  ICOEF  = -1
                  ZLIMDP = 500.
                ENDIF
                ZDIFP = ICOEF * ( ZP2 - ZP1 )
                IF ( ZDIFP.GT.ZLIMDP ) THEN
                  ICODAC(JA+1) = 1
                ELSE IF ( ZDIFP.LT.-ZLIMDP ) THEN
                  ICODAC(JA+1) = 2
                  INOUP = 0
                ELSE
                  DZLA = ABS( POBS(IAD1+NCILAT) - POBS(IAD2+NCILAT) )
                  DZLO = ABS( POBS(IAD1+NCILON) - POBS(IAD2+NCILON) )
                  IF ( DZLA.LE.0.05 .AND. DZLO.LE.0.05 ) THEN
                    ICODAC(JA+1) = 0
                  ELSE
                    ICODAC(JA+1) = 3
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
C
C  - 2.2.3 -  cas de descente
C             ---------------
C
          ELSE IF ( IPHV1.EQ.6 ) THEN
            INODN      = INODN + 1
            ICODAC(JA) = 2
            IF ( INODN.EQ.1 ) INCMD  = INCMD + 1
C
            IF ( JA.EQ.INBAV(JV) ) THEN
              INODN = 0
            ELSE
              IAD2  = IADRA(IPRAV(JV)+JA+1)
              IPHV2 = MOD( KOBS(IAD2+NCIOCH)/10000 , 10 )
              IF ( IPHV2.EQ.6 ) THEN
                ICODAC(JA+1) = 2
              ELSE IF ( IPHV2.EQ.3 .OR. IPHV2.EQ.4
     S                             .OR. IPHV2.EQ.5 ) THEN
                INODN = 0
                IF ( IPHV2.EQ.3 .OR. IPHV2.EQ.4  ) THEN
                  ICODAC(JA+1) = 3
                ELSE IF ( IPHV2.EQ.5  ) THEN
                  ICODAC(JA+1) = 1
                ENDIF
              ELSE IF ( IPHV2.EQ.7 ) THEN
                ICODAC(JA+1) = 0
              ELSE
                ZP1   = POBS(IAD1+NCILET+NCIPPP)
                ZP2   = POBS(IAD2+NCILET+NCIPPP)
                IFLG1 = KOBS(IAD1+NCILET+NCIFLG)
                IFLGP = 0
                IF ( IFLG1.NE.NABSI ) IFLGP = MOD(IFLG1/10,10)/5
                IF ( IFLGP.GE.1 ) THEN
                  ICOEF  = 1
                  ZLIMDP = 50.
                ELSE
                  ICOEF  = -1
                  ZLIMDP = 500.
                ENDIF
                ZDIFP = ICOEF * ( ZP2 - ZP1 )
                IF ( ZDIFP.GT.ZLIMDP ) THEN
                  ICODAC(JA+1) = 1
                ELSE IF ( ZDIFP.LT.-ZLIMDP ) THEN
                  INODN = 0
                  ICODAC(JA+1) = 2
                ELSE
                  DZLA = ABS( POBS(IAD1+NCILAT) - POBS(IAD2+NCILAT) )
                  DZLO = ABS( POBS(IAD1+NCILON) - POBS(IAD2+NCILON) )
                  IF ( DZLA.LE.0.05 .AND. DZLO.LE.0.05 ) THEN
                    ICODAC(JA+1) = 0
                  ELSE
                    ICODAC(JA+1) = 3
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
C
C  - 2.2.4 -  cas ou la phase de vol n'est pas indiquee
C             -----------------------------------------
C
          ELSE IF ( IPHV1.EQ.7 ) THEN
            IF ( IPHVDEF.EQ.1 ) THEN
              ICODAC(JA) = 0
              CYCLE
            ENDIF
            IF ( JA.LT.INBAV(JV) ) THEN
              IAD2  = IADRA(IPRAV(JV)+JA+1)
              IDIFP = 1
            ELSE
              IAD2  = IADRA(IPRAV(JV)+JA-1)
              IDIFP = -1
            ENDIF
            IPHV2 = MOD( KOBS(IAD2+NCIOCH)/10000 , 10 )
            IF ( IPHV2.GE.3 .AND. IPHV2.LE.6 ) THEN
              ICODAC(JA) = 0
              CYCLE
            ENDIF
            ZP1   = POBS(IAD1+NCILET+NCIPPP)
            ZP2   = POBS(IAD2+NCILET+NCIPPP)
            IFLG1 = KOBS(IAD1+NCILET+NCIFLG)
            IFLGP = 0
            IF ( IFLG1.NE.NABSI ) IFLGP = MOD(IFLG1/10,10)/5
            IF ( IFLGP.GE.1 ) THEN
              ICOEF  = 1
              ZLIMDP = 50.
            ELSE
              ICOEF  = -1
              ZLIMDP = 500.
            ENDIF
            ZDIFP = ICOEF * IDIFP * ( ZP2 - ZP1 )
C
C  - 2.2.4.1 -  ca monte
C               --------
C
            IF ( ZDIFP.GT.ZLIMDP ) THEN
              IF ( INODN.GT.0 ) THEN
                INODN = 0
              ENDIF
              INOUP      = INOUP + 1
              ICODAC(JA) = 1
              IF ( INOUP.EQ.1 ) THEN
                INCMU  = INCMU + 1
              ENDIF
              IF ( JA.EQ.INBAV(JV) ) THEN
                INOUP = 0
              ENDIF
C
C  - 2.2.4.2 -  ca descend
C               ----------
C
            ELSE IF ( ZDIFP.LT.-ZLIMDP ) THEN
              IF ( INOUP.GT.0 ) THEN
                INOUP = 0
              ENDIF
              INODN = INODN + 1
              ICODAC(JA) = 2
              IF ( INODN.EQ.1 ) THEN
                INCMD  = INCMD + 1
              ENDIF
              IF ( JA.EQ.INBAV(JV) ) THEN
                INODN = 0
              ENDIF
C
C  - 2.2.4.3 -  ca roule
C               --------
C
            ELSE
              IF ( INOUP.GT.0 ) THEN
                INOUP = 0
              ELSE IF ( INODN.GT.0 ) THEN
                INODN = 0
              ENDIF
            ENDIF
          ENDIF
        ENDDO
C
C  - 2.3 -  suppression des messages stockes
C           --------------------------------
C
        ICROIS = 0
        DO JA=1,INBAV(JV)
          ISUP = 0
          IADO = IADRA(IPRAV(JV)+JA)
          IPHV = MOD( KOBS(IADO+NCIOCH)/10000 , 10 )
          IOCH = MOD( KOBS(IADO+NCIOCH) , 1000 )
          IF ( ICODAC(JA).NE.-1 .AND. ICODAC(JA).NE.3 ) THEN
            IF ( IOCH.EQ.NAMDAR ) THEN
              KOBS(IADO+NCISTD) = MOD( KOBS(IADO+NCISTD) , 1000000 )
     S                             + 2000000
            ELSE
              KOBS(IADO+NCISTD) = MOD( KOBS(IADO+NCISTD) , 1000000 )
     S                             + 1000000
              INAISUP = INAISUP + 1
              ISUP    = 1
            ENDIF
          ENDIF
C
C  on ne garde que 1 vol de croisiere sur 5
C
          IF ( ICODAC(JA).EQ.3 .OR. ICODAC(JA).EQ.-1 ) THEN
            ICROIS = ICROIS + 1
            IF ( MOD(ICROIS,5).NE.1 ) THEN
              IF ( IOCH.EQ.NAMDAR ) THEN
                KOBS(IADO+NCISTD) = MOD( KOBS(IADO+NCISTD) , 1000000 )
     S                               + 2000000
              ELSE
                KOBS(IADO+NCISTD) = MOD(KOBS(IADO+NCISTD),1000000)
     S                               + 1000000
                INAISUP = INAISUP + 1
                ISUP    = 1
              ENDIF
            ELSE
              INCOG   = INCOG + 1
            ENDIF
          ENDIF
C
          IF ( ICODAC(JA).EQ.0 ) THEN
            INPO = INPO + 1
          ELSE IF ( ICODAC(JA).EQ.1 ) THEN
            INUO = INUO + 1
          ELSE IF ( ICODAC(JA).EQ.2 ) THEN
            INDO = INDO + 1
          ELSE IF ( ICODAC(JA).EQ.3 ) THEN
            INCO = INCO + 1
          ELSE
            INAO = INAO + 1
          ENDIF
C
          IDAT = KOBS(IADO+NCIDAT)
          IETM = KOBS(IADO+NCIETM)
          IPPP = INT(POBS(IADO+NCILET+NCIPPP))
          IPHV = MOD( KOBS(IADO+NCIOCH)/10000 , 10 )
        ENDDO
      ENDDO
C
C-------------------------------------------------------------------
C
C  - 3 -  Impressions recapitulatives
C         ---------------------------
C
      IVG = 1
      IF ( IVG.EQ.0 ) THEN
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' messages d''aeronefs initiaux '
      WRITE (NULOUT,*) ' ---------------------------- '
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   nombre de messages    ',ITAERO
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   nombre d''AIREP        ',INBAI
      WRITE (NULOUT,*) '   nombre d''AMDAR        ',INBAM
      WRITE (NULOUT,*) '   nombre d''ACAR         ',INBAC
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   phases montantes      ',INUI
      WRITE (NULOUT,*) '   phases descendantes   ',INDI
      WRITE (NULOUT,*) '   phases de croisiere   ',INCI
      WRITE (NULOUT,*) '   phases non definies   ',INII
      WRITE (NULOUT,*) '   autres                ',INAI
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' messages d''aeronefs apres modifications '
      WRITE (NULOUT,*) ' --------------------------------------- '
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   nombre de messages supprimes          ',
     s                 INAISUP
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   nombre de messages montants crees     ',INCMU
      WRITE (NULOUT,*) '   nombre de messages descendants crees  ',INCMD
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   phases montantes      ',INUO
      WRITE (NULOUT,*) '   phases descendantes   ',INDO
      WRITE (NULOUT,*) '   phases de palier      ',INPO
      WRITE (NULOUT,*) '   phases de croisiere   ',INCO
      WRITE (NULOUT,*) '   phases non definies   ',INAO
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) '   phases de croisiere conservees   ',INCOG
      WRITE (NULOUT,*) ' '
      ENDIF
C
C  controle
C  --------
C
      RETURN
      END
C 1 "bator_erreur.f"
      SUBROUTINE BATOR_ERREUR( CPLANTE )
C-----------------------------------------------------------------------
C  SP BATOR_ERREUR : fin d'execution sur erreur
C  ---------------
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 9 "bator_erreur.f"
C-----------------------------------------------------------------------
      CHARACTER   CPLANTE*15
C
      WRITE (NULOUT,101) CPLANTE
 101  FORMAT(//,' Fin d''execution sur erreur dans le sous-programme ',
     S       A15,//)
C
C-----------------------------------------------------------------------
C
      STOP
      END
C 1 "bator_init.f"
      SUBROUTINE BATOR_INIT
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

C 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV  = 68    , JPNOTP  = 10    , JPPDDR  = 1024  )
      PARAMETER ( JPTDDR  = 3072  , JPNXBDM = 250   , JPXOLN  = 10000 )
      PARAMETER ( JPNVAS  = 9     , JPNBDB  = 10000 , JPONCZ  = 14    )
      PARAMETER ( JPNNCZ  = 7     , JPONCH  = 3     , JPNNCH  = 3     )
      PARAMETER ( JPXSAT  = 6     , JPXCAN  = 27    , JPXANG  = 18    )
      PARAMETER ( JPXNBV  = 2000  , JPXNBMV = 500                     )
      PARAMETER ( JPEOTO  = 5     , JPEOPO  = 5     , JPNVS   = 19    )
      PARAMETER ( JPXDIMI = 7500000         , JPXDIMO = 20000000      )
C-----------------------------------------------------------------------------------------
C 11 "bator_init.f"

C 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NSSM,NCD1AL,
     S                    NCD1TVA,NCD1CON,NCD1NST,NCD1NC,NCD1BLB,
     S                    NCD11DL,NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,
     S                    NCD1MLV,NCD1MUV,NCD1NBS,NCD11BSD,NCD11BST,
     S                    NCD12BSD,NCD12BST,NCD13BSD,NCD13BST,NCD14BSD,
     S                    NCD14BST,NCD15BSD,NCD15BST,NCD11DLS,NCD11DVS,
     S                    NCD11DSS
C
      COMMON / YOMDDR1S / NCD1TSL_WORDS,
     S                    NCD1TSL_INIT_DATE,NCD1TSL_INIT_TIME,
     S                    NCD1TSL_BACKWARD_TIME,NCD1TSL_FORWARD_TIME,
     S                    NCD1TSL_TIME_DELTA,NCD1TSL_NUMSLOTS,
     S                    NCD1TSL_TIMESLOT_NO,NCD1TSL_END_DATE,
     S                    NCD1TSL_END_TIME,NCD1TSL_DATALEN,
     S                    NCD1TSL_NOBS,NCD1TSL_WEIGHT,NCD1TSL_NWLAT,
     S                    NCD1TSL_NWLON,NCD1TSL_SELAT,NCD1TSL_SELON,
     S                    NCD1TSL_OBSTYPE1,NCD1TSL_OBSTYPE2,
     S                    NCD1TSL_OBSTYPE3,NCD1TSL_OBSTYPE4,
     S                    NCD1TSL_OBSTYPE5,NCD1TSL_OBSTYPE6,
     S                    NCD1TSL_OBSTYPE7,NCD1TSL_OBSTYPE8,
     S                    NCD1TSL_OBSTYPE9,NCD1TSL_OBSTYPE10
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
C 12 "bator_init.f"

C 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
C 13 "bator_init.f"

C 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
C 14 "bator_init.f"

C 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
C 15 "bator_init.f"

C 1 "yomatms.h"
C-----------------------------------------------------------------------------------------
C  CD YOMATMS  : comdeck des tableaux et constantes relatifs a la definition
C  ----------    de l'athmosphere standard
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      REAL   RATMSZ(JPNVAS),RATMST(JPNVAS),RATMSP(JPNVAS),RDTDZ(JPNVAS)
C
      COMMON / YOMATMS / RATMSZ,RATMST,RATMSP,RDTDZ
C-----------------------------------------------------------------------------------------
C 16 "bator_init.f"

C 1 "yomctpm.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCTPM  : comdeck des types de messages dans la BDM
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      CHARACTER CLNMS(JPNXBDM)*10
C
      COMMON / YOMCTPM / CLNMS
C-----------------------------------------------------------------------------------------
C 17 "bator_init.f"

C 1 "nadirs.h"
C-----------------------------------------------------------------------
C  NA NADIRS : NAMELIST NADIRS, contenant les directives pour le
C  ---------   programme BATOR
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      NAMELIST / NADIRS / LMODAI,LINCRE,NRESUPD,NODEPT
C-----------------------------------------------------------------------
C 18 "bator_init.f"

C 1 "nanbob.h"
C-----------------------------------------------------------------------
C  NA NANBOB: NAMELIST contenant les nombres maximums d'observations a
C  ---------  extraire, par types de messages
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      NAMELIST / NANBOB / NBSYNOP,NBSHIP,NBSYNOR,NBSPEMET,NBAIREP,
     S                    NBAMDAR,NBACAR,NBSATOB,NBBUOY,NBBATHY,NBTESAC,
     S                    NBWAVEOB,NBTRACKOB,NBPSEUTEMP,NBTEMP,
     S                    NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                    NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                    NBRADIANCE,NBMETAR,NBTAF
C-----------------------------------------------------------------------
C 19 "bator_init.f"

C 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme BATOR
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMDIRS / LMODAI,LINCRE,NRESUPD,NODEPT
C-----------------------------------------------------------------------
C 20 "bator_init.f"

C 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBSPEMET,NBAIREP,
     S                   NBAMDAR,NBACAR,NBSATOB,NBBUOY,NBBATHY,NBTESAC,
     S                   NBWAVEOB,NBTRACKOB,NBPSEUTEMP,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,
     S                   NBTOVS120,NBRADIANCE,NBMETAR,NBTAF
C-----------------------------------------------------------------------
C 21 "bator_init.f"

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 22 "bator_init.f"

C 1 "yomsigo.h"
C-----------------------------------------------------------------------------------------
C  CD YOMSIGO  : profil de reference des parametres du modele statistique
C  ----------
C  Ph. Caille    10.03.1998
C-----------------------------------------------------------------------------------------
C  REF_STAT(x,1) : pression de reference
C  REF_STAT(x,2) : ecart-type d'erreur de reference pour le geopotentiel
C  REF_STAT(x,3) : ecart-type d'erreur de reference pour la temperature
C  REF_STAT(x,4) : ecart-type d'erreur de reference pour le vent
C  REF_STAT(x,5) : portee verticale de reference
C  REF_STAT(x,6) : portee horizontale de reference
C
C  REF_SST       : portee horizontale de reference pour la SST
C-----------------------------------------------------------------------------------------
      REAL REF_STAT(JPNVS,6),REF_SST
      REAL ECTERO(JPNOTP,JPEOTO,JPEOPO,JPNVS)
      REAL ETEOST(JPNVS*(JPNVS-1)/2),ETEOHU(3)
C
      COMMON / YOMSIGO / REF_STAT,REF_SST,ECTERO,ETEOST,ETEOHU
C-----------------------------------------------------------------------------------------

C 23 "bator_init.f"
C
      REAL*8   ZUN
      REAL     ZCOEF(5)
C

C 1 "yomfonc.h"
C-----------------------------------------------------------------------------------------
C  CD YOMFONC  : fonctions statistiques "inline"
C  ----------
C  Ph. Caille    10.03.1998
C-----------------------------------------------------------------------------------------
      FDLP2(P1,P2)                  = (P2-P1) * (P2-P1)
      FV(P1,P2,PK)                  = 1. / (1. + PK * FDLP2(P1,P2))
      FRVZZ(P1,P2,PKZ)              = FV(P1,P2,PKZ)
      FSIGDZ(PETZS,PETZI,PS,PI,PKZ) =
     &  SQRT( PETZS**2 + PETZI**2 - 2. *PETZS*PETZI*FRVZZ(PS,PI,PKZ) )
C-----------------------------------------------------------------------------------------

C 28 "bator_init.f"
C
      ZUN = 1.
C
C--------------------------------------------------------------------
C
C  - 1 -  initialisation comdeck YOMDDRP
C         ------------------------------
C
 100  CONTINUE
C
      NLENCD1  = 3072
      NLEND1I  = 1024
      NLEND1C  = 1024
      NLEND1R  = 1024
C
      NCD1LN   =   1
      NCD1IS   =   2
      NCD1TF   =   3
      NCD1TS   =   4
      NCD1IL   =   5
      NCD1LFS  =   6
      NCD1LSS  =   7
      NCD1NL   =   8
      NCD1CT   =   9
      NCD1CD   =  10
      NCD1OT   =  11
      NCD1OD   =  12
      NCD1NS   =  13
      NCD1OP   =  14
      NCD1NPU  =  15
      NCD1NUP  =  16
      NCD1AD   =  17
      NCD1ND   =  18
      NCD1DR   =  19
      NCD1LD   =  20
      NCD1MR   =  21
      NCD1RM   =  22
      NCD1NF   =  23
      NCD1SQ   =  24
      NCD1TM   =  25
      NCD1MOT  =  26
      NCD1TO   =  27
      NCD1NSY  =  28
      NCD1NAI  =  29
      NCD1NSA  =  30
      NCD1NDB  =  31
      NCD1NTE  =  32
      NCD1NPI  =  33
      NCD1NSM  =  34
      NCD1NT   =  35
      NCD1NPA  =  36
      NCD1NSC  =  37
      NCD1NRR  =  38
      NCD1NSSM =  39
      NCD1AL   =  51
      NCD1TVA  =  52
      NCD1CON  =  53
      NCD1NST  =  54
      NCD1NC   =  55
      NCD1BLB  =  56
      NCD11DL  =  57
      NCD11DV  =  58
      NCD11DS  =  59
      NCD1MPF  =  60
      NCD1MSV  =  61
      NCD1MLV  =  62
      NCD1MUV  =  63
      NCD1NBS  =  64
      NCD11BSD =  65
      NCD11BST =  66
      NCD12BSD =  67
      NCD12BST =  68
      NCD13BSD =  69
      NCD13BST =  70
      NCD14BSD =  71
      NCD14BST =  72
      NCD15BSD =  73
      NCD15BST =  74
      NCD11DLS =  75
      NCD11DVS =  76
      NCD11DSS =  77
C
      NCD1TSL_NUMSLOTS      = 101
      NCD1TSL_WORDS         = 102
      NCD1TSL_INIT_DATE     = 103
      NCD1TSL_INIT_TIME     = 104
      NCD1TSL_BACKWARD_TIME = 105
      NCD1TSL_FORWARD_TIME  = 106
      NCD1TSL_TIME_DELTA    = 107
      NCD1TSL_TIMESLOT_NO   = 108
      NCD1TSL_END_DATE      = 109
      NCD1TSL_END_TIME      = 110
      NCD1TSL_DATALEN       = 111
      NCD1TSL_NOBS          = 112
      NCD1TSL_WEIGHT        = 113
      NCD1TSL_NWLAT         = 114
      NCD1TSL_NWLON         = 115
      NCD1TSL_SELAT         = 116
      NCD1TSL_SELON         = 117
      NCD1TSL_OBSTYPE1      = 118
      NCD1TSL_OBSTYPE2      = 119
      NCD1TSL_OBSTYPE3      = 120
      NCD1TSL_OBSTYPE4      = 121
      NCD1TSL_OBSTYPE5      = 122
      NCD1TSL_OBSTYPE6      = 123
      NCD1TSL_OBSTYPE7      = 124
      NCD1TSL_OBSTYPE8      = 125
      NCD1TSL_OBSTYPE9      = 126
      NCD1TSL_OBSTYPE10     = 127
C
      NCD1PV1  =   1
      NCD1PV2  =   2
      NCD1PV3  =   3
      NCD1PV4  =   4
      NCD1PV5  =   5
      NCD1PV6  =   6
      NCD1PV7  =   7
      NCD1PV8  =   8
      NCD1EN1  =   1 + NCD1PV8
      NCD1EN2  =   2 + NCD1PV8
      NCD1EN3  =   3 + NCD1PV8
      NCD1EN4  =   4 + NCD1PV8
      NCD1EN5  =   5 + NCD1PV8
      NCD1EN6  =   6 + NCD1PV8
      NCD1EN7  =   7 + NCD1PV8
      NCD1EN8  =   8 + NCD1PV8
      NCD1EN9  =   9 + NCD1PV8
      NCD1EN10 =  10 + NCD1PV8
      NCD1EN11 =  11 + NCD1PV8
      NCD1EN12 =  12 + NCD1PV8
      NCD1EN13 =  13 + NCD1PV8
      NCD1EN14 =  14 + NCD1PV8
      NCD1EN15 =  15 + NCD1PV8
      NCD1EN16 =  16 + NCD1PV8
      NCD1VAT  =   1 + NCD1EN16
C
      NLENCD2  = 3072
      NLEND2I  = 1024
      NLEND2C  = 1024
      NLEND2R  = 1024
C
      NCD2LN   =    1
      NCD2NI   =    2
      NCD2T1   =    3
      NCD2T2   =    4
      NCD2IL   =    5
      NCD2LFS  =    6
      NCD2LSS  =    7
      NCD2LND  =    8
      NCD2TL   =    9
      NCD2TY   =   10
      NCD2TM   =   11
      NCD2SAI1 =   12
      NCD2SAT1 =   13
      NCD2SAI2 =   14
      NCD2SAT2 =   15
      NCD2SAI3 =   16
      NCD2SAT3 =   17
      NCD2SAI4 =   18
      NCD2SAT4 =   19
      NCD2SAI5 =   20
      NCD2SAT5 =   21
      NCD2SAI6 =   22
      NCD2SAT6 =   23
      NCD2NS   =   26
      NCD2SD   =   27
C
      NINTESC  =    1
      NREALSC  =    2
      NCHARSC  =    3
C
C--------------------------------------------------------------------
C
C  - 2 -  initialisation comdeck YOMLWP
C         -----------------------------
C
 200  CONTINUE
C
      NLNFHI   =   28
      NLNFHC   =    8
      NLNFHR   =    6
      NLNOHI   =    0
      NLNOHC   =    0
      NLNOHR   =    0
      NLNFBI   =    8
      NLNFBC   =    0
      NLNFBR   =   12
      NLNRBI   =    1
      NLNRBC   =    0
      NLNRBR   =    2
      NLNOBI   =    0
      NLNOBC   =    0
      NLNOBR   =    0
C
      NCMFHL   = NLNFHI + NLNFHR + NLNFHC
      NCMOHL   = NLNOHI + NLNOHR + NLNOHC
      NCMFBL   = NLNFBI + NLNFBR + NLNFBC
      NCMRBL   = NLNRBI + NLNRBR + NLNRBC
      NCMOBL   = NLNOBI + NLNOBR + NLNOBC
C
      NCMLET   = NCMFHL + NCMOHL
      NCMLBO   = NCMFBL + NCMRBL + NCMOBL
C
      NCMRLN   =    1
      NCMIRLN  =    2
      NCMHLN   =    3
      NCMIHLN  =    4
      NCMHFLN  =    5
      NCMFHILN =    6
      NCMFHCLN =    7
      NCMOHILN =    8
      NCMBLN   =    9
      NCMBILN  =   10
      NCMBFL   =   11
      NCMBFIL  =   12
      NCMBRL   =   13
      NCMBRIL  =   14
      NCMBTL   =   15
      NCMBTIL  =   16
      NCMONM   =   17
      NCMOTP   =   18
      NCMOCH   =   19
      NCMDAT   =   20
      NCMETM   =   21
      NCMNLV   =   22
      NCMRFL   =   23
      NCMRST   =   24
      NCMREV1  =   25
      NCMRBLE  =   26
      NCMBOX   =   27
      NCMSTD   =   28
C
      NCMSID   =   29
      NCMSID2  =   30
      NCMSID3  =   31
      NCMSID4  =   32
      NCMSID5  =   33
      NCMSID6  =   34
      NCMSID7  =   35
      NCMSID8  =   36
C
      NCMLAT   =   37
      NCMLON   =   38
      NCMALT   =   39
      NCMMOR   =   40
      NCMTLA   =   41
      NCMTLO   =   42
C
      NO1DVLV  =  40
      NO1DVVA  =   5
      NO1DVSLV =  16
C
      NCMINS   =    1
      NCMREV2  =    2
      NCMSOE   =    3
      NCMCHU   =    4
      NCMDPT   =    5
      NCMSLC   =    6
      NCMVS1   =    7
      NCMOZO   =    8
      NCMVS2   =    9
      NCMPP1   =   10
      NCMCLC   =   11
      NCMVS3   =   12
      NCMLSQ   =   13
      NCMHLS   =   14
      NCMSKT   =   15
      NCMPP2   =   16
      NCMVS4   =   17
      NCM1DIT  =   18
      NCM1DER  =   19
      NCM1DCU  =   20
      NCM1DCU1 =   21
      NCM1DPF  =   22
      NCM11DIN =   23
      NCM11DFI =   24
      NCM11DS  =   25
      NCM1DBP  =    1
      NCM1DAP  =    2
      NCM1DBST =    3
      NCM1DAST =    4
      NCM1DB2T =    5
      NCM1DA2T =    6
      NCM1DB2Q =    7
      NCM1DA2Q =    8
      NCM1DBME =    9
      NCM1DAME =   10
      NCM1DBTO =   11
      NCM1DATO =   12
      NCM1DBCP =   13
      NCM1DACP =   14
      NCM1DBCA =   15
      NCM1DACA =   16
      NCM1DVP  =    1
      NCM1DVT1 =    2
      NCM1DVT2 =    3
      NCM1DVQ1 =    4
      NCM1DVQ2 =    5
C
      NLNOHITOV = 2
      NCM11DL   = NCM11DS + NO1DVSLV
      NLNOHTOV  = NCM11DS + NCM11DL + NO1DVLV*NO1DVVA
C
      NCMVNM   =    1
      NCMVCO   =    2
      NCMRDFL  =    3
      NCMFLG   =    4
      NCMDSTA  =    5
      NCMDEV1  =    6
      NCMDBLE  =    7
      NCMESQN  =    8
C
      NCMPPP   =    9
      NCMPRL   =   10
      NCMVAR   =   11
      NCMOMN   =   12
      NCMOMF   =   13
      NCMFOE   =   14
      NCMOER   =   15
      NCMRER   =   16
      NCMPER   =   17
      NCMFGE   =   18
      NCMFGC1  =   19
      NCMFGC2  =   20
C
      NCMRBVC  =    1
      NCMRBPIO =    1
      NCMRBOE  =    2
C
C--------------------------------------------------------------------
C
C  - 3 -  initialisation comdeck YOMTOMV
C         ------------------------------
C
 300  CONTINUE
C
      NSYNOP   =    1
      NAIREP   =    2
      NSATOB   =    3
      NDRIBU   =    4
      NTEMP    =    5
      NPILOT   =    6
      NSATEM   =    7
      NPAOB    =    8
      NSCATT   =    9
      NRAWRA   =   10
C
      NSRSCD   =   11
      NATSCD   =   14
      NSYNOR   =   15
      NSHSCD   =   21
      NABSCD   =   22
      NSHRED   =   23
      NATSHS   =   24
      NAIRCD   =  141
      NCODAR   =   41
      NCOLBA   =  241
      NAMDAR   =  144
      NACARS   =  145
      NSIMAI   =  142
      NSTBCD   =   88
      NSST     =  188
      NDRBCD   =  165
      NBATHY   =   63
      NTESAC   =   64
      NDERS1   =  160
      NLDTCD   =   35
      NSHTCD   =   36
      NTDROP   =  135
      NROCOB   =   39
      NROCSH   =   40
      NMBTMP   =   37
      NSIMTE   =  137
      NLDPCD   =   32
      NSHPCD   =   33
      NWPPCD   =   34
      NSTMCD   =   86
      NSTOVS   =  186
      NSTDWL   =  185
      NSTTOV   =  184
      NGTSTB   =  200
      NGTST1   =  201
      NGTST2   =  202
      NGTHRB   =  210
      NGTHR1   =  211
      NGTHR2   =  212
      NSSMI    =  215
      NPABCD   =  180
      NSCAT1   =    8
      NSCAT2   =  122
      NSCAT3   =  123
      NRARA1   =    1
C
      NPRESVC  =    1
      NHEIGVC  =    2
      NTOVCVC  =    3
      NSCACVC  =    4
C
      NVNUMB( 1) =   3
      NVNUMB( 2) =   4
      NVNUMB( 3) =   1
      NVNUMB( 4) =  57
      NVNUMB( 5) =  29
      NVNUMB( 6) =   9
      NVNUMB( 7) =  58
      NVNUMB( 8) =   2
      NVNUMB( 9) =  59
      NVNUMB(10) =  39
      NVNUMB(11) =  40
      NVNUMB(12) =  11
      NVNUMB(13) =  30
      NVNUMB(14) =  60
      NVNUMB(15) =  61
      NVNUMB(16) =  62
      NVNUMB(17) =  63
      NVNUMB(18) =  64
      NVNUMB(19) =  65
      NVNUMB(20) =  66
      NVNUMB(21) =  67
      NVNUMB(22) =  68
      NVNUMB(23) =  69
      NVNUMB(24) =  70
      NVNUMB(25) =  71
      NVNUMB(26) =  72
      NVNUMB(27) =  73
      NVNUMB(28) =  74
      NVNUMB(29) =  75
      NVNUMB(30) =  76
      NVNUMB(31) =  77
      NVNUMB(32) =  78
      NVNUMB(33) =  79
      NVNUMB(34) =  80
      NVNUMB(35) =  81
      NVNUMB(36) =  82
      NVNUMB(37) =  83
      NVNUMB(38) =  84
      NVNUMB(39) =  85
      NVNUMB(40) =  86
      NVNUMB(41) =  87
      NVNUMB(42) =  88
      NVNUMB(43) =  89
      NVNUMB(44) =  90
      NVNUMB(45) =  91
      NVNUMB(46) =  92
      NVNUMB(47) = 110
      NVNUMB(48) = 111
      NVNUMB(49) = 112
      NVNUMB(50) = 119
      NVNUMB(51) = 120
      NVNUMB(52) = 121
      NVNUMB(53) = 122
      NVNUMB(54) =   5
      NVNUMB(55) =   6
      NVNUMB(56) =  41
      NVNUMB(57) =  42
      NVNUMB(58) =  19
      NVNUMB(59) = 200
      NVNUMB(60) = 123
      NVNUMB(61) = 124
      NVNUMB(62) = 125
      NVNUMB(63) =   7
      NVNUMB(64) = 126
      NVNUMB(65) = 127
      NVNUMB(66) =   8
      NVNUMB(67) =  56
      NVNUMB(68) = 130
C
C--------------------------------------------------------------------
C
C  - 4 -  initialisation comdeck YOMCSTS
C         ------------------------------
C
 400  CONTINUE
C
C  4.1  unites logiques
C       ---------------
C
      NULOUT   = 6
      NULOBI   = 11
      NULOBO   = 12
      NULFLN   = 13
      NULNAM   = 14
      NULCOB   = 15
      NULCOBA  = 16
C
C  4.2  valeurs manquantes
C       ------------------
C
      NABSI    = 999999
      RABSI    = 1.7000E+38
      NABSO    = 2147483647
      RABSO    = - NABSO
C
C  4.3  constantes fondamentales
C       ------------------------
C
      RPI      = 2. * ASIN(1.)
      RCLUM    = 299792458.
      RHPLA    = 6.6260755E-34
      RKBOL    = 1.380658E-23
      RNAVO    = 6.0221367E+23
C
C  4.4  constantes astronomiques
C       ------------------------
C
      RDAY     = 86400.
      REA      = 149597870000.
      REPSM    = 0.409093
C
      RSIYEA   = 365.25 * RDAY * 2. * RPI / 6.283076
      RSIDAY   = RDAY / ( 1. + RDAY/RSIYEA )
      ROMEGA   = 2. * RPI / RSIDAY
c
C  4.5  constantes relatives a la geoide
C       --------------------------------
C
      RG       = 9.80665
      RA       = 6371229.
      R1SA     = SNGL(1.D0/DBLE(RA))
C
C  4.6  constantes radiatives
C       ---------------------
C
      RSIGMA   = 2. * RPI**5 * RKBOL**4 / ( 15.* RCLUM**2 * RHPLA**3 )
      RI0      = 1370.
C
C  4.7  constantes thermodynamique, phase gazeuse
C       -----------------------------------------
C
      R        = RNAVO * RKBOL
      RMD      = 28.9644
      RMV      = 18.0153
      RMO3     = 47.9942
      RD       = 1000. * R / RMD
      RV       = 1000. * R / RMV
      RCPD     = 3.5 * RD
      RCVD     = RCPD - RD
      RCPV     = 4. * RV
      RCVV     = RCPV - RV
      RKAPPA   = RD / RCPD
      RETV     = RV / RD - 1.
C
C  4.8  constante thermodynamique, phase liquide
C       ----------------------------------------
C
      RCW      = 4218.
C
C  4.9  constante thermodynamique, phase solide
C       ----------------------------------------
C
      RCS      = 2106.
C
C  4.10  constantes thermodynamiques, transition de phases
C        -------------------------------------------------
C
      RTT      = 273.16
      RDT      = 11.82
      RLVTT    = 2.5008E+6
      RLSTT    = 2.8345E+6
      RLVZER   = RLVTT + RTT * (RCW-RCPV)
      RLSZER   = RLSTT + RTT * (RCS-RCPV)
      RLMLT    = RLSTT - RLVTT
      RATM     = 100000.
C
C  4.11  tension de vapeur saturante
C        ---------------------------
C
      RESTT    = 611.14
      RGAMW    = (RCW-RCPV) / RV
      RBETW    = RLVTT/RV + RGAMW*RTT
      RALPW    = LOG(RESTT) + RBETW/RTT + RGAMW*LOG(RTT)
      RGAMS    = (RCS-RCPV) / RV
      RBETS    = RLSTT/RV + RGAMS*RTT
      RALPS    = LOG(RESTT) + RBETS/RTT + RGAMS*LOG(RTT)
      RGAMD    = RGAMS - RGAMW
      RBETD    = RBETS - RBETW
      RALPD    = RALPS - RALPW
C
C  4.12  autres constantes
C        -----------------
C
      RDERAD   = RPI / 180.
      RADDEG   = 180. / RPI
      RLOG10   = ALOG(10.)
      RCOEF    = RD * RLOG10 / RG
      REPSILON = 1.E-15
C
      MCQP(0)  = 1
      MCQP(1)  = 2
      MCQP(2)  = 3
      MCQP(3)  = 0
C
      MCQF(0)  = 3
      MCQF(1)  = 0
      MCQF(2)  = 1
      MCQF(3)  = 2
C
C     CCOEFB(1)  = 'COEF_BIA_202'
C     CCOEFB(2)  = 'COEF_BIA_204'
C     CCOEFB(3)  = 'COEF_BIA_205'
C     CCOEFBA(1) = 'COEF_ANG_202'
C     CCOEFBA(2) = 'COEF_ANG_204'
C     CCOEFBA(3) = 'COEF_ANG_205'
C
C--------------------------------------------------------------------
C
C  - 5 -  initialisation comdeck YOMATMS
C         ------------------------------
C
 500  CONTINUE
C
C  RATMSZ : altitude du changement de gradient vertical de temperature
C  RATMSP : pression a cette altitude
C  RATMST : temperature a cette meme altitude
C  RDTDZ  : gradient vertical de temperature au-dessus de cette altitude
C
      RATMSZ(1)    =       0.
      RATMSZ(2)    =  11 000.
      RATMSZ(3)    =  20 000.
      RATMSZ(4)    =  32 100.
      RATMSZ(5)    =  47 400.
      RATMSZ(6)    =  51 400.
      RATMSZ(7)    =  71 700.
      RATMSZ(8)    =  85 700.
      RATMSZ(9)    = 100 000.
C
      RDTDZ(1) = -6.5E-3
      RDTDZ(2) = 0.
      RDTDZ(3) = 1.E-3
      RDTDZ(4) = 2.75E-3
      RDTDZ(5) = 0.
      RDTDZ(6) = -2.75E-3
      RDTDZ(7) = -1.97E-3
      RDTDZ(8) = 0.
      RDTDZ(9) = 0.
C
      RATMST(1)    = 288.15
      RATMSP(1)    = 101325.
C
         DO 501 J=1,JPNVAS-1
         ZZDT = RDTDZ(J)
         ZZDZ = RATMSZ(J+1) - RATMSZ(J)
C
            IF ( ZZDT.NE.0. ) THEN
               RATMST(J+1) = RATMST(J) + ZZDT*ZZDZ
               RATMSP(J+1) = RATMSP(J) *
     S                      (1.+ZZDT*ZZDZ/RATMST(J))**(-RG/RD/ZZDT)
            ELSE
               RATMST(J+1) = RATMST(J)
               RATMSP(J+1) = RATMSP(J) * EXP( -RG/RD/RATMST(J)*ZZDZ )
            ENDIF
C
 501     CONTINUE
C
C--------------------------------------------------------------------
C
C  - 6 -  initialisation comdeck YOMCTPM
C         ------------------------------
C
 600  CONTINUE
C
         DO 601 J=1,JPNXBDM
         CLNMS(J) = '          '
 601     CONTINUE
C
C     CLNMS( 11) = 'SYNOP     '      SYNOP
C     CLNMS( 14) = 'SYNOP     '      SYNOP automatique
C     CLNMS( 15) = 'SYNOR     '      SYNOR
C     CLNMS( 21) = 'SHIP      '      SHIP
C     CLNMS( 24) = 'SHIP      '      SHIP automatique
C     CLNMS( 32) = 'PILOT     '      PILOT
C     CLNMS( 33) = 'PILOTSHIP '      PILOT SHIP
C     CLNMS( 35) = 'TEMP      '      TEMP
C     CLNMS( 36) = 'TEMPSHIP  '      TEMP SHIP
C     CLNMS( 37) = 'TEMPMOBIL '      TEMP mobile
C     CLNMS( 63) = 'BATHY     '      BATHY
C     CLNMS( 64) = 'TESAC     '      TESAC
C     CLNMS( 86) = 'SATEM     '      SATEM 500 km
C     CLNMS( 88) = 'SATOB     '      SATOB
C     CLNMS(135) = 'TEMPDROP  '      TEMP DROP
C     CLNMS(141) = 'AIREP     '      AIREP
C     CLNMS(144) = 'AMDAR     '      AMDAR
C     CLNMS(145) = 'ACAR      '      ACAR
C     CLNMS(165) = 'BUOY      '      BUOY
C     CLNMS(186) = 'TOVS120   '      TOVS
C     CLNMS(213) = 'RADIANCE  '      RADIANCE
C
      CLNMS( 11) = 'SYNOP     '
      CLNMS( 14) = 'SYNOP     '
      CLNMS( 15) = 'SYNOR     '
      CLNMS( 21) = 'SHIP      '
      CLNMS( 24) = 'SHIP      '
      CLNMS( 32) = 'PILOT     '
      CLNMS( 33) = 'PILOTSHIP '
      CLNMS( 35) = 'TEMP      '
      CLNMS( 36) = 'TEMPSHIP  '
      CLNMS( 37) = 'TEMPMOBIL '
      CLNMS( 63) = 'BATHY     '
      CLNMS( 64) = 'TESAC     '
      CLNMS( 86) = 'SATEM     '
      CLNMS( 88) = 'SATOB     '
      CLNMS(135) = 'TEMPDROP  '
      CLNMS(141) = 'AIREP     '
      CLNMS(144) = 'AMDAR     '
      CLNMS(145) = 'ACAR      '
      CLNMS(165) = 'BUOY      '
      CLNMS(186) = 'TOVS120   '
      CLNMS(213) = 'RADIANCE  '
C
C--------------------------------------------------------------------
C
C  - 7 -  initialisation de la NAMELIST NADIRS
C         ------------------------------------
C
 700  CONTINUE
C
      LMODAI  = .FALSE.
      LINCRE  = .FALSE.
      NRESUPD = 0
      NODEPT  = 0
C
C--------------------------------------------------------------------
C
C  - 8 -  initialisation comdeck YOMPIN
C         -----------------------------
C
 800  CONTINUE
C
      NCILET   =   12
      NCILBO   =    5
C
      NCIRLN   =    1
      NCIOTP   =    2
      NCIOCH   =    3
      NCILAT   =    4
      NCILON   =    5
      NCIDAT   =    6
      NCIETM   =    7
      NCISID   =    8
      NCIALT   =    9
      NCINLV   =   10
      NCIRFL   =   11
      NCISTD   =   12
C
      NCIVNM   =    1
      NCIPPP   =    2
      NCIPRL   =    3
      NCIVAR   =    4
      NCIFLG   =    5
C
C--------------------------------------------------------------------
C
C  - 9 -  lecture des NAMELIST
C         --------------------
C
 900  CONTINUE
C
      OPEN (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED')
      READ (NULNAM,NADIRS,ERR=901,END=903)
      CLOSE (NULNAM)
      GOTO 905
C
 901  WRITE (NULOUT,902)
 902  FORMAT(/,' erreur lecture NADIRS ',/)
      STOP
C
 903  WRITE (NULOUT,904)
 904  FORMAT(/,' fin de fichier sans NADIRS ',/)
      STOP
C
 905  IF ( LINCRE ) THEN
         NCMLBO   = NCMLBO + NRESUPD*(4+NODEPT)
         NCMRBL   = NCMRBL + NRESUPD*(4+NODEPT)
         NCMRBPIO = NRESUPD*(4+NODEPT) + 1
         NCMRBOE  = NRESUPD*(4+NODEPT) + 2
      ENDIF
C
C--------------------------------------------------------------------
C
C  - 10 -  initialisation comdeck YOMSIGO
C          ------------------------------
C
1000  CONTINUE
C
C  - 10.1 -  valeurs de reference
C            --------------------
C
      REF_STAT( 1,1) = 100000.
      REF_STAT( 2,1) =  95000.
      REF_STAT( 3,1) =  90000.
      REF_STAT( 4,1) =  85000.
      REF_STAT( 5,1) =  80000.
      REF_STAT( 6,1) =  70000.
      REF_STAT( 7,1) =  60000.
      REF_STAT( 8,1) =  50000.
      REF_STAT( 9,1) =  40000.
      REF_STAT(10,1) =  30000.
      REF_STAT(11,1) =  25000.
      REF_STAT(12,1) =  20000.
      REF_STAT(13,1) =  15000.
      REF_STAT(14,1) =  10000.
      REF_STAT(15,1) =   7000.
      REF_STAT(16,1) =   5000.
      REF_STAT(17,1) =   3000.
      REF_STAT(18,1) =   2000.
      REF_STAT(19,1) =   1000.
C
      REF_STAT( 1,2) =  8.00
      REF_STAT( 2,2) =  8.20
      REF_STAT( 3,2) =  8.60
      REF_STAT( 4,2) =  9.00
      REF_STAT( 5,2) =  9.40
      REF_STAT( 6,2) =  9.90
      REF_STAT( 7,2) = 11.50
      REF_STAT( 8,2) = 12.80
      REF_STAT( 9,2) = 14.40
      REF_STAT(10,2) = 16.40
      REF_STAT(11,2) = 17.70
      REF_STAT(12,2) = 19.20
      REF_STAT(13,2) = 22.60
      REF_STAT(14,2) = 25.00
      REF_STAT(15,2) = 27.40
      REF_STAT(16,2) = 30.00
      REF_STAT(17,2) = 33.00
      REF_STAT(18,2) = 35.50
      REF_STAT(19,2) = 40.00
C
      REF_STAT( 1,3) =  1.90
      REF_STAT( 2,3) =  1.80
      REF_STAT( 3,3) =  1.70
      REF_STAT( 4,3) =  1.60
      REF_STAT( 5,3) =  1.50
      REF_STAT( 6,3) =  1.40
      REF_STAT( 7,3) =  1.40
      REF_STAT( 8,3) =  1.40
      REF_STAT( 9,3) =  1.40
      REF_STAT(10,3) =  1.50
      REF_STAT(11,3) =  1.60
      REF_STAT(12,3) =  1.70
      REF_STAT(13,3) =  1.80
      REF_STAT(14,3) =  1.90
      REF_STAT(15,3) =  2.00
      REF_STAT(16,3) =  2.10
      REF_STAT(17,3) =  2.20
      REF_STAT(18,3) =  2.30
      REF_STAT(19,3) =  2.40
C
      REF_STAT( 1,4) =  2.50
      REF_STAT( 2,4) =  2.50
      REF_STAT( 3,4) =  2.50
      REF_STAT( 4,4) =  2.60
      REF_STAT( 5,4) =  2.70
      REF_STAT( 6,4) =  2.80
      REF_STAT( 7,4) =  3.20
      REF_STAT( 8,4) =  3.50
      REF_STAT( 9,4) =  3.90
      REF_STAT(10,4) =  4.20
      REF_STAT(11,4) =  4.40
      REF_STAT(12,4) =  4.60
      REF_STAT(13,4) =  4.60
      REF_STAT(14,4) =  4.60
      REF_STAT(15,4) =  4.60
      REF_STAT(16,4) =  4.70
      REF_STAT(17,4) =  5.00
      REF_STAT(18,4) =  5.20
      REF_STAT(19,4) =  5.40
C
      REF_SST = 300000.
C
C  - 10.2 -  normalisation
C            -------------
C
      DO JI = 1 , JPNVS
        REF_STAT(JI,2) = RG * REF_STAT(JI,2)
        REF_STAT(JI,5) = 0.5 * (RD*REF_STAT(JI,3) / REF_STAT(JI,2))**2
        REF_STAT(JI,5) = REAL(NINT(REF_STAT(JI,5)*100.)) * 0.01
        REF_STAT(JI,6) = REF_STAT(JI,2) / (REF_STAT(JI,4)*ROMEGA)
        REF_STAT(JI,6) = REAL(NINT(REF_STAT(JI,6)*0.0001)) * 10000.
      ENDDO
C
C  - 10.3 -  initialisation par defaut
C            -------------------------
C
      ECTERO = 9999.99
      ETEOST = 9999.99
C
C  - 10.4 -  alimentation ECTERO        1 = geopotentiel
C            -------------------        2 = temperature
C                                       3 = composante du vent
C                                       4 = humidite relative
C                                       5 = SST
C  SYNOP
C  -----
C
      ECTERO(NSYNOP,1,1,1) = 8.0 * RG
      ECTERO(NSYNOP,1,2,1) = 1.4
      ECTERO(NSYNOP,1,3,1) = 2.0
      ECTERO(NSYNOP,1,4,1) = 0.1
      ECTERO(NSYNOP,1,5,1) = 1.5
C
C  SHIP
C  ----
C
      ECTERO(NSYNOP,2,1,1) = 8.0 * RG
      ECTERO(NSYNOP,2,2,1) = 1.4
      ECTERO(NSYNOP,2,3,1) = 3.0
      ECTERO(NSYNOP,2,4,1) = 0.1
      ECTERO(NSYNOP,2,5,1) = 1.5
C
C  BUOY
C  ----
C
      ECTERO(NDRIBU,1,1,1) = 8.0 * RG
      ECTERO(NDRIBU,1,2,1) = 1.4
      ECTERO(NDRIBU,1,3,1) = 3.0
      ECTERO(NDRIBU,1,5,1) = 1.5
C
C  SATOB    1 METEOSAT
C  -----    2 GOES
C           3 satellite japonais
C           4 satellite indien
C           5 autre
C
      ZCOEF(1) = 1.1
      ZCOEF(2) = 1.1
      ZCOEF(3) = 1.3
      ZCOEF(4) = 1.4
      ZCOEF(5) = 1.5
C
      DO J=1,JPNVS
        DO JJ=1,5
          ECTERO(NSATOB,JJ,3,J) = REF_STAT(J,4) * ZCOEF(JJ)
        ENDDO
      ENDDO
C
C  AIREP
C  ----
C
C           vent
C
      ECTERO(NAIREP,1,3, 1) = 2.5
      ECTERO(NAIREP,1,3, 2) = 2.5
      ECTERO(NAIREP,1,3, 3) = 2.5
      ECTERO(NAIREP,1,3, 4) = 2.6
      ECTERO(NAIREP,1,3, 5) = 2.7
      ECTERO(NAIREP,1,3, 6) = 2.8
      ECTERO(NAIREP,1,3, 7) = 3.2
      ECTERO(NAIREP,1,3, 8) = 3.4
      ECTERO(NAIREP,1,3, 9) = 3.8
      ECTERO(NAIREP,1,3,10) = 4.0
      ECTERO(NAIREP,1,3,11) = 4.1
      ECTERO(NAIREP,1,3,12) = 4.2
      ECTERO(NAIREP,1,3,13) = 4.2
      ECTERO(NAIREP,1,3,14) = 4.2
      ECTERO(NAIREP,1,3,15) = 4.2
      ECTERO(NAIREP,1,3,16) = 4.3
      ECTERO(NAIREP,1,3,17) = 4.6
      ECTERO(NAIREP,1,3,18) = 4.8
      ECTERO(NAIREP,1,3,19) = 5.0
C
C           temperature
C
      ECTERO(NAIREP,1,2, 1) = 1.9
      ECTERO(NAIREP,1,2, 2) = 1.8
      ECTERO(NAIREP,1,2, 3) = 1.7
      ECTERO(NAIREP,1,2, 4) = 1.6
      ECTERO(NAIREP,1,2, 5) = 1.5
      ECTERO(NAIREP,1,2, 6) = 1.4
      ECTERO(NAIREP,1,2, 7) = 1.4
      ECTERO(NAIREP,1,2, 8) = 1.4
      ECTERO(NAIREP,1,2, 9) = 1.4
      ECTERO(NAIREP,1,2,10) = 1.5
      ECTERO(NAIREP,1,2,11) = 1.6
      ECTERO(NAIREP,1,2,12) = 1.7
      ECTERO(NAIREP,1,2,13) = 1.8
      ECTERO(NAIREP,1,2,14) = 1.9
      ECTERO(NAIREP,1,2,15) = 2.0
      ECTERO(NAIREP,1,2,16) = 2.1
      ECTERO(NAIREP,1,2,17) = 2.2
      ECTERO(NAIREP,1,2,18) = 2.3
      ECTERO(NAIREP,1,2,19) = 2.4
C
C  TEMP
C  ----
C
C           vent
C
      ECTERO(NTEMP ,1,3, 1) = 2.3
      ECTERO(NTEMP ,1,3, 2) = 2.3
      ECTERO(NTEMP ,1,3, 3) = 2.3
      ECTERO(NTEMP ,1,3, 4) = 2.4
      ECTERO(NTEMP ,1,3, 5) = 2.5
      ECTERO(NTEMP ,1,3, 6) = 2.5
      ECTERO(NTEMP ,1,3, 7) = 2.8
      ECTERO(NTEMP ,1,3, 8) = 3.0
      ECTERO(NTEMP ,1,3, 9) = 3.3
      ECTERO(NTEMP ,1,3,10) = 3.6
      ECTERO(NTEMP ,1,3,11) = 3.7
      ECTERO(NTEMP ,1,3,12) = 3.8
      ECTERO(NTEMP ,1,3,13) = 3.8
      ECTERO(NTEMP ,1,3,14) = 3.8
      ECTERO(NTEMP ,1,3,15) = 3.8
      ECTERO(NTEMP ,1,3,16) = 3.9
      ECTERO(NTEMP ,1,3,17) = 4.1
      ECTERO(NTEMP ,1,3,18) = 4.3
      ECTERO(NTEMP ,1,3,19) = 4.5
C
C           temperature
C
      ECTERO(NTEMP ,1,2, 1) = 1.7
      ECTERO(NTEMP ,1,2, 2) = 1.6
      ECTERO(NTEMP ,1,2, 3) = 1.5
      ECTERO(NTEMP ,1,2, 4) = 1.4
      ECTERO(NTEMP ,1,2, 5) = 1.4
      ECTERO(NTEMP ,1,2, 6) = 1.3
      ECTERO(NTEMP ,1,2, 7) = 1.3
      ECTERO(NTEMP ,1,2, 8) = 1.3
      ECTERO(NTEMP ,1,2, 9) = 1.3
      ECTERO(NTEMP ,1,2,10) = 1.4
      ECTERO(NTEMP ,1,2,11) = 1.5
      ECTERO(NTEMP ,1,2,12) = 1.5
      ECTERO(NTEMP ,1,2,13) = 1.6
      ECTERO(NTEMP ,1,2,14) = 1.6
      ECTERO(NTEMP ,1,2,15) = 1.6
      ECTERO(NTEMP ,1,2,16) = 1.7
      ECTERO(NTEMP ,1,2,17) = 1.8
      ECTERO(NTEMP ,1,2,18) = 1.9
      ECTERO(NTEMP ,1,2,19) = 2.0
C
C           geopotentiel
C
      ECTERO(NTEMP ,1,1, 1) =  8.0 * RG
      ECTERO(NTEMP ,1,1, 2) =  8.2 * RG
      ECTERO(NTEMP ,1,1, 3) =  8.6 * RG
      ECTERO(NTEMP ,1,1, 4) =  9.0 * RG
      ECTERO(NTEMP ,1,1, 5) =  9.4 * RG
      ECTERO(NTEMP ,1,1, 6) =  9.9 * RG
      ECTERO(NTEMP ,1,1, 7) = 11.4 * RG
      ECTERO(NTEMP ,1,1, 8) = 12.7 * RG
      ECTERO(NTEMP ,1,1, 9) = 14.0 * RG
      ECTERO(NTEMP ,1,1,10) = 16.0 * RG
      ECTERO(NTEMP ,1,1,11) = 15.7 * RG
      ECTERO(NTEMP ,1,1,12) = 17.2 * RG
      ECTERO(NTEMP ,1,1,13) = 20.1 * RG
      ECTERO(NTEMP ,1,1,14) = 22.0 * RG
      ECTERO(NTEMP ,1,1,15) = 24.4 * RG
      ECTERO(NTEMP ,1,1,16) = 27.0 * RG
      ECTERO(NTEMP ,1,1,17) = 30.0 * RG
      ECTERO(NTEMP ,1,1,18) = 31.5 * RG
      ECTERO(NTEMP ,1,1,19) = 36.0 * RG
C
C           humidite relative
C
      DO J1 = 1 , JPNVS
        ECTERO(NTEMP,1,4,J1) = 0.12
      ENDDO
C
C  PILOT
C  -----
C
      DO J1 = 1 , JPNVS
        ECTERO(NPILOT,1,3,J1) = ECTERO(NTEMP,1,3,J1)
      ENDDO
C
C  - 10.5 -  alimentation ETEOST et ETEOHU
C            -----------------------------
C
      ZEPST = 1.5
      IJ    = 0
C
      DO JB = 1 , JPNVS-1
        DO JH = JB+1 , JPNVS
          IJ = IJ + 1
          ETEOST(IJ) = ZEPST * FSIGDZ(REF_STAT(JB,2),REF_STAT(JH,2),
     &       LOG(REF_STAT(JB,1)),LOG(REF_STAT(JH,1)),REF_STAT(JH,5))
        ENDDO
      ENDDO
C
      ETEOHU(1) = 0.20
      ETEOHU(2) = 0.17
      ETEOHU(3) = 0.14
C
      ETEOST(1) = 69. * RG
      ETEOST(2) = 32. * RG
      ETEOST(3) = 40. * RG
      ETEOST(4) = 49. * RG
      ETEOST(5) = 23. * RG
      ETEOST(6) = 16. * RG
      ETEOST(7) = 18. * RG
C
C  - 10.6 -  impression
C            ----------
C
C
      WRITE (NULOUT,1001)
C
      DO J=1,JPNVS
        WRITE (NULOUT,1002) (REF_STAT(J,JJ),JJ=1,6)
      ENDDO
C
      WRITE (NULOUT,1010)
      WRITE (NULOUT,1011)
      WRITE (NULOUT,1012) ECTERO(NSYNOP,1,1,1)/RG,
     &                    (ECTERO(NSYNOP,1,JJ,1),JJ=2,4)
      WRITE (NULOUT,1013) ECTERO(NSYNOP,2,1,1)/RG,
     &                    (ECTERO(NSYNOP,2,JJ,1),JJ=2,5)
C
      WRITE (NULOUT,1020)
      WRITE (NULOUT,1021) (ECTERO(NAIREP,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1022) (ECTERO(NAIREP,1,2,J1),J1=1,JPNVS)
C
      WRITE (NULOUT,1030)
      WRITE (NULOUT,1031) (ECTERO(NSATOB,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1032) (ECTERO(NSATOB,2,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1033) (ECTERO(NSATOB,3,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1034) (ECTERO(NSATOB,4,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1035) (ECTERO(NSATOB,5,3,J1),J1=1,JPNVS)
C
      WRITE (NULOUT,1040)
      WRITE (NULOUT,1041) ECTERO(NDRIBU,1,1,1)/RG,
     &                    ECTERO(NDRIBU,1,2,1),ECTERO(NDRIBU,1,3,1),
     &                    ECTERO(NDRIBU,1,5,1)
C
      WRITE (NULOUT,1050)
      WRITE (NULOUT,1051) (ECTERO(NTEMP,1,1,J1)/RG,J1=1,JPNVS)
      WRITE (NULOUT,1052) (ECTERO(NTEMP,1,2,J1),J1=1,JPNVS)
      WRITE (NULOUT,1053) (ECTERO(NTEMP,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1054) (ECTERO(NTEMP,1,4,J1),J1=1,10)
C
      WRITE (NULOUT,1060)
      WRITE (NULOUT,1061) (ECTERO(NPILOT,1,3,J1),J1=1,JPNVS)
C
      WRITE(NULOUT,1070)
      WRITE(NULOUT,1071) (NINT(REF_STAT(J,1)*.01),J=JPNVS,2,-1)
C
      J0 = JPNVS*(JPNVS-1)/2 + 1
      DO JB = JPNVS-1 , 1 , -1
        WRITE (NULOUT,1072) NINT(REF_STAT(JB,1)*.01),
     &                      (ETEOST(J0-J1)/RG,J1=1,JPNVS-JB)
        J0 = J0 - JPNVS + JB
      ENDDO
      WRITE (NULOUT,1073) (ETEOHU(J1),J1=1,3)
C
1001  FORMAT(//,38X,53('*'),/,38X,'*   ECARTS-TYPES D''ERREURS D''OBS',
     &       'ERVATION UTILISES   *',/,38X,53('*'),//,'  Unites :   ',
     &       'niveaux pression        en hPa',/,'  ------     geopot',
     &       'entiel            en m',/,'             temperature   ',
     &       '          en degres',/,'             vent             ',
     &       '       en m/s',/,'             humidite relative      ',
     &       ' de 0 a 1',/,'             epaisseur de couche     en m',
     &       /,'             SST                     en degres',//
     &       '  Definition du modele statistique de reference ',/,2X,
     &       45('-'),//,' pression   sigma phi   sigma t  sigma uv   ',
     &       '  kp      portee',/)
1002  FORMAT(F9.0,1X,4F10.2,3X,F8.0)
     &
C
1010  FORMAT(//'  Messages SYNOP, SHIP, etc...   (NSYNOP)',/,
     &         '  ----------------------------',/)
1011  FORMAT(30X,'Z        T        u/v      Hu       SST')
1012  FORMAT('       SYNOP           ',4F9.2)
1013  FORMAT('        SHIP           ',5F9.2)
C
1020  FORMAT(//,'  Messages AIREP   (NAIREP)',/,'  --------------',/)
1021  FORMAT(' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    ',
     &       '70    50    30    20    10',/,
     &       '      u/v        ',19F6.2)
1022  FORMAT('       T         ',19F6.2)
C
1030  FORMAT(//,'  Messages SATOB   (NSATOB)   u/v',/,'  ------------',
     &       '--',//,' pression en hPa  1000   950   900   850   ',
     &       '800   700   600   500   400   300   250   200   150   ',
     &       '100    70    50    30    20    10 ',/)
1031  FORMAT('     METEOSAT    ',19F6.2)
1032  FORMAT('       GOES      ',19F6.2)
1033  FORMAT('  sat. japonais  ',19F6.2)
1034  FORMAT('   sat. indien   ',19F6.2)
1035  FORMAT('   autres sat.   ',19F6.2)
C
1040  FORMAT(//,'  Messages DRIBU  (NDRIBU)',/,'  --------------')
1041  FORMAT(/,30X,'Z        T       u/v      SST',/,
     &       '       DRIBU           ',4F9.2)
C
1050  FORMAT(//,'  Messages TEMP   (NTEMP)',/,'  -------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70',
     &       '    50    30    20    10',/)
1051  FORMAT('       Z         ',19F6.2)
1052  FORMAT('       T         ',19F6.2)
1053  FORMAT('      u/v        ',19F6.2)
1054  FORMAT(/,'   couches en hPa    sol   1000/950   950/900   900/',
     &       '850   850/800   800/700   700/600   600/500   500/400 ',
     &       '  400/300  aut. niv.',//,'       Hu     ',10F10.2,
     &       '     0.14 ')
C
1060  FORMAT(//,'  Messages PILOT   (NPILOT)',/,'  --------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70 ',
     &       '   50    30    20    10',/)
1061  FORMAT('      u/v        ',19F6.2)
C
1070  FORMAT(//,'  Messages SATEM  (NSATEM)',/,'  -------------- ',/)
1071  FORMAT(4X,19I4)
1072  FORMAT(I4,19F4.0)
1073  FORMAT(/,'      humidite ',/,'      -------- ',//,
     &       ' 1000/700   700/500   500/300 ',/,3(F8.2,2X),/)
C
C--------------------------------------------------------------------
C
C  - 11 -  fin du sous-programme
C          ---------------------
C
1100  CONTINUE
C
      RETURN
      END
C 1 "bator_satem_7c.f"
      SUBROUTINE BATOR_SATEM_7C(ROLL,MOBS,KDIMO,KADRO,KNBOBS,
     S                          KNBST,KPRST)
C-----------------------------------------------------------------------
C  Transformation d'un SATEM 14+3 couches en un SATEM 7+3 couches
C-----------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C

C 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV  = 68    , JPNOTP  = 10    , JPPDDR  = 1024  )
      PARAMETER ( JPTDDR  = 3072  , JPNXBDM = 250   , JPXOLN  = 10000 )
      PARAMETER ( JPNVAS  = 9     , JPNBDB  = 10000 , JPONCZ  = 14    )
      PARAMETER ( JPNNCZ  = 7     , JPONCH  = 3     , JPNNCH  = 3     )
      PARAMETER ( JPXSAT  = 6     , JPXCAN  = 27    , JPXANG  = 18    )
      PARAMETER ( JPXNBV  = 2000  , JPXNBMV = 500                     )
      PARAMETER ( JPEOTO  = 5     , JPEOPO  = 5     , JPNVS   = 19    )
      PARAMETER ( JPXDIMI = 7500000         , JPXDIMO = 20000000      )
C-----------------------------------------------------------------------------------------
C 11 "bator_satem_7c.f"

C 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NSSM,NCD1AL,
     S                    NCD1TVA,NCD1CON,NCD1NST,NCD1NC,NCD1BLB,
     S                    NCD11DL,NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,
     S                    NCD1MLV,NCD1MUV,NCD1NBS,NCD11BSD,NCD11BST,
     S                    NCD12BSD,NCD12BST,NCD13BSD,NCD13BST,NCD14BSD,
     S                    NCD14BST,NCD15BSD,NCD15BST,NCD11DLS,NCD11DVS,
     S                    NCD11DSS
C
      COMMON / YOMDDR1S / NCD1TSL_WORDS,
     S                    NCD1TSL_INIT_DATE,NCD1TSL_INIT_TIME,
     S                    NCD1TSL_BACKWARD_TIME,NCD1TSL_FORWARD_TIME,
     S                    NCD1TSL_TIME_DELTA,NCD1TSL_NUMSLOTS,
     S                    NCD1TSL_TIMESLOT_NO,NCD1TSL_END_DATE,
     S                    NCD1TSL_END_TIME,NCD1TSL_DATALEN,
     S                    NCD1TSL_NOBS,NCD1TSL_WEIGHT,NCD1TSL_NWLAT,
     S                    NCD1TSL_NWLON,NCD1TSL_SELAT,NCD1TSL_SELON,
     S                    NCD1TSL_OBSTYPE1,NCD1TSL_OBSTYPE2,
     S                    NCD1TSL_OBSTYPE3,NCD1TSL_OBSTYPE4,
     S                    NCD1TSL_OBSTYPE5,NCD1TSL_OBSTYPE6,
     S                    NCD1TSL_OBSTYPE7,NCD1TSL_OBSTYPE8,
     S                    NCD1TSL_OBSTYPE9,NCD1TSL_OBSTYPE10
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
C 12 "bator_satem_7c.f"

C 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
C 13 "bator_satem_7c.f"

C 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
C 14 "bator_satem_7c.f"

C 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
C 15 "bator_satem_7c.f"

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 16 "bator_satem_7c.f"

C 1 "yomctpm.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCTPM  : comdeck des types de messages dans la BDM
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      CHARACTER CLNMS(JPNXBDM)*10
C
      COMMON / YOMCTPM / CLNMS
C-----------------------------------------------------------------------------------------
C 17 "bator_satem_7c.f"
C
      INTEGER   MOBS(KDIMO),KADRO(KNBOBS)
      REAL      ROLL(KDIMO)
C
      INTEGER   IOCQZ1(JPONCZ),IOCQZ2(JPONCZ)
      INTEGER   INCQZ1(JPNNCZ),INCQZ2(JPNNCZ),IOWAG(20)
      INTEGER   IOLN(JPONCZ),INLN(JPNNCZ)
      REAL      ZPBASZ(JPNNCZ),ZPHAUTZ(JPNNCZ)
      REAL      ZODZ(JPONCZ),ZNDZ(JPNNCZ),ZNPBAS(JPNNCZ)
C
      ZPBASZ( 1) = 100000.
      ZPBASZ( 2) =  70000.
      ZPBASZ( 3) =  50000.
      ZPBASZ( 4) =  30000.
      ZPBASZ( 5) =  10000.
      ZPBASZ( 6) =   5000.
      ZPBASZ( 7) =   3000.
C
      ZPHAUTZ(1) =  70000.
      ZPHAUTZ(2) =  50000.
      ZPHAUTZ(3) =  30000.
      ZPHAUTZ(4) =  10000.
      ZPHAUTZ(5) =   5000.
      ZPHAUTZ(6) =   3000.
      ZPHAUTZ(7) =   1000.
C
C-----------------------------------------------------------------------
C
C  - 1 -  Boucle sur les messages de la categorie NSATEM
C         ----------------------------------------------
C
      DO JSTM=1,KNBST
        IOWAG  = 0
        ZODZ   = RABSI
        IOCQZ1 = 3
        IOCQZ2 = 3
        IOLN   = 0
        ZNDZ   = RABSI
        INCQZ1 = 3
        INCQZ2 = 3
        INLN   = 0
C
        ZNPBAS(:) = ZPBASZ(:)
C
        IADO = KADRO(KPRST+JSTM)
        ITPM = MOD( MOBS(IADO+NCIOCH) , 1000 )
        IF ( ITPM.NE.NSTMCD ) CYCLE
        INLV = MOBS(IADO+NCINLV)
        DO JW=1,INLV
          IADW = IADO + NCILET + (JW-1)*NCILBO
          IVNM = MOBS(IADW+NCIVNM)
          IF ( IVNM.EQ.NVNUMB(67) ) THEN
            MOBS(IADW+NCIVNM) = NVNUMB(4)
            ROLL(IADW+NCIVAR) = RCOEF*RG*ROLL(IADW+NCIVAR)*
     S         ALOG10(ROLL(IADW+NCIPRL)/ROLL(IADW+NCIPPP))
          ENDIF
        ENDDO
C
C-----------------------------------------------------------------------
C
C  - 2 -  Selection des wagons
C         --------------------
C
        IGOR  = 0
        IPREF = 0
C
        DO JW=1,INLV
          IADW   = IADO + NCILET + (JW-1)*NCILBO
          IVNM   = MOBS(IADW+NCIVNM)
          ZPPP   = ROLL(IADW+NCIPPP)
          ZPRL   = ROLL(IADW+NCIPRL)
          ZVAR   = ROLL(IADW+NCIVAR)
          IFLG   = MOBS(IADW+NCIFLG)
          INDICE = 0
C
          IF ( IVNM.EQ.NVNUMB(4) ) THEN
C
            IF ( ZPPP.EQ.85000. ) THEN
              INDICE = 1
              IF ( ZPRL.NE.ZPBASZ(1) ) ZNPBAS(1) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.70000. ) THEN
              INDICE = 2
              IF ( ZPRL.NE.ZPBASZ(1) .AND. IPREF.EQ.0 )
     S           ZNPBAS(1) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.50000. ) THEN
              INDICE = 3
              IF ( ZPRL.NE.ZPBASZ(2) .AND. IPREF.EQ.0 )
     S           ZNPBAS(2) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.40000. ) THEN
              INDICE = 4
              IF ( ZPRL.NE.ZPBASZ(3) .AND. IPREF.EQ.0 )
     S           ZNPBAS(3) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.30000. ) THEN
              INDICE = 5
              IF ( ZPRL.NE.ZPBASZ(3) .AND. IPREF.EQ.0 )
     S           ZNPBAS(3) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.25000. ) THEN
              INDICE = 6
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     S           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.20000. ) THEN
              INDICE = 7
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     S           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.15000. ) THEN
              INDICE = 8
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     S           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.10000. ) THEN
              INDICE = 9
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     S           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.7000. ) THEN
              INDICE = 10
              IF ( ZPRL.NE.ZPBASZ(5).AND.IPREF.EQ.0 )
     S           ZNPBAS(5) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.5000. ) THEN
              INDICE = 11
              IF ( ZPRL.NE.ZPBASZ(5).AND.IPREF.EQ.0 )
     S           ZNPBAS(5) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.3000. ) THEN
              INDICE = 12
              IF ( ZPRL.NE.ZPBASZ(6).AND.IPREF.EQ.0 )
     S           ZNPBAS(6) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.2000. ) THEN
              INDICE = 13
              IF ( ZPRL.NE.ZPBASZ(7).AND.IPREF.EQ.0 )
     S           ZNPBAS(7) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.1000. ) THEN
              INDICE = 14
            ELSE
              IGOR        = IGOR + 1
              IOWAG(IGOR) = JW
            ENDIF
C
            IF ( INDICE.GE.1 .AND. INDICE.LE.14 ) THEN
              ZODZ(INDICE)   = ZVAR
              IF ( IFLG.NE.NABSI ) THEN
                IOCQZ1(INDICE) = MOD(IFLG,10)
                IOCQZ2(INDICE) = MOD(IFLG/100,10)
                IOLN(INDICE)   = MOD(IFLG/1000,10)
              ENDIF
            ENDIF
C
          ELSE
            IGOR        = IGOR + 1
            IOWAG(IGOR) = JW
          ENDIF
C
        ENDDO
C
C-----------------------------------------------------------------------
C
C  - 3 -  Transformation du profil des epaisseurs
C         ---------------------------------------
C
        IF ( ZODZ(1).NE.RABSI .AND. ZODZ(2).NE.RABSI ) THEN
          ZNDZ(1) = ZODZ(1) + ZODZ(2)
        ELSE IF ( ZODZ(2).NE.RABSI ) THEN
          ZNDZ(1) = ZODZ(2)
        ENDIF
C
        IF ( ZODZ(3).NE.RABSI ) ZNDZ(2) = ZODZ(3)
C
        IF ( ZODZ(4).NE.RABSI .AND. ZODZ(5).NE.RABSI ) THEN
          ZNDZ(3) = ZODZ(4) + ZODZ(5)
        ELSE IF ( ZODZ(5).NE.RABSI ) THEN
          ZNDZ(3) = ZODZ(5)
        ENDIF
C
        IF ( ZODZ(6).NE.RABSI .AND. ZODZ(7).NE.RABSI .AND.
     S       ZODZ(8).NE.RABSI .AND. ZODZ(9).NE.RABSI       ) THEN
          ZNDZ(4) = ZODZ(6) + ZODZ(7) + ZODZ(8) + ZODZ(9)
        ELSE IF ( ZODZ(7).NE.RABSI .AND. ZODZ(8).NE.RABSI .AND.
     S            ZODZ(9).NE.RABSI                              ) THEN
          ZNDZ(4) = ZODZ(7) + ZODZ(8) + ZODZ(9)
        ELSE IF ( ZODZ(8).NE.RABSI .AND. ZODZ(9).NE.RABSI ) THEN
          ZNDZ(4) = ZODZ(8) + ZODZ(9)
        ELSE IF ( ZODZ(9).NE.RABSI ) THEN
          ZNDZ(4) = ZODZ(9)
        ENDIF
C
        IF ( ZODZ(10).NE.RABSI .AND. ZODZ(11).NE.RABSI ) THEN
          ZNDZ(5) = ZODZ(10) + ZODZ(11)
        ELSE IF ( ZODZ(11).NE.RABSI  ) THEN
          ZNDZ(5) = ZODZ(11)
        ENDIF
C
        IF ( ZODZ(12).NE.RABSI ) ZNDZ(6) = ZODZ(12)
C
        IF ( ZODZ(13).NE.RABSI .AND. ZODZ(14).NE.RABSI ) THEN
          ZNDZ(7) = ZODZ(13) + ZODZ(14)
        ELSE IF ( ZODZ(14).NE.RABSI  ) THEN
          ZNDZ(7) = ZODZ(14)
        ENDIF
C
C-----------------------------------------------------------------------
C
C  - 4 -  Modification des codes qualite
C         ------------------------------
C
        INCQZ1(1) = MAX0( MCQP(IOCQZ1(1)) , MCQP(IOCQZ1(2)) )
        INCQZ1(2) = MCQP( IOCQZ1(3) )
        INCQZ1(3) = MAX0( MCQP(IOCQZ1(4)) , MCQP(IOCQZ1(5)) )
        INCQZ1(4) = MAX0( MCQP(IOCQZ1(6)) , MCQP(IOCQZ1(7)) ,
     S                    MCQP(IOCQZ1(8)) , MCQP(IOCQZ1(9)) )
        INCQZ1(5) = MAX0( MCQP(IOCQZ1(10)) , MCQP(IOCQZ1(11)) )
        INCQZ1(6) = MCQP( IOCQZ1(12) )
        INCQZ1(7) = MAX0( MCQP(IOCQZ1(13)) , MCQP(IOCQZ1(14)) )
C
        INCQZ2(1) = MAX0( IOCQZ2(1) , IOCQZ2(2) )
        INCQZ2(2) = IOCQZ2(3)
        INCQZ2(3) = MAX0( IOCQZ2(4) , IOCQZ2(5) )
        INCQZ2(4) = MAX0( IOCQZ2(6) , IOCQZ2(7) , IOCQZ2(8) ,
     S                    IOCQZ2(9) )
        INCQZ2(5) = MAX0( IOCQZ2(10) , IOCQZ2(11) )
        INCQZ2(6) = IOCQZ2(12)
        INCQZ2(7) = MAX0( IOCQZ2(13) , IOCQZ2(14) )
C
C-----------------------------------------------------------------------
C
C  - 5 -  Modification du code liste noire
C         --------------------------------
C
        INLN(1) = MAX0( IOLN(1) , IOLN(2) )
        INLN(2) = IOLN(3)
        INLN(3) = MAX0( IOLN(4) , IOLN(5) )
        INLN(4) = MAX0( IOLN(6) , IOLN(7) , IOLN(8) , IOLN(9) )
        INLN(5) = MAX0( IOLN(10) , IOLN(11) )
        INLN(6) = IOLN(12)
        INLN(7) = MAX0( IOLN(13) , IOLN(14) )
C
C-----------------------------------------------------------------------
C
C  - 6 -  Ecriture des wagons non concernes par la transformation
C         du profil
C         -------------------------------------------------------
C
        IADW = IADO + NCILET
C
        DO JC=1,IGOR
          IOADW = IADO + NCILET + (IOWAG(JC)-1)*NCILBO
          MOBS(IADW+NCIVNM) = MOBS(IOADW+NCIVNM)
          ROLL(IADW+NCIPPP) = ROLL(IOADW+NCIPPP)
          ROLL(IADW+NCIPRL) = ROLL(IOADW+NCIPRL)
          ROLL(IADW+NCIVAR) = ROLL(IOADW+NCIVAR)
          MOBS(IADW+NCIFLG) = MOBS(IOADW+NCIFLG)
          IADW = IADW + NCILBO
        ENDDO
C
C-----------------------------------------------------------------------
C
C  - 7 -  Saisie du profil modifie
C         ------------------------
C
        DO JCZ=1,JPNNCZ
          IF ( ZNDZ(JCZ).NE.RABSI ) THEN
            MOBS(IADW+NCIVNM) = NVNUMB(4)
            ROLL(IADW+NCIPPP) = ZPHAUTZ(JCZ)
            ROLL(IADW+NCIPRL) = ZNPBAS(JCZ)
            ROLL(IADW+NCIVAR) = ZNDZ(JCZ)
            MOBS(IADW+NCIFLG) = INLN(JCZ)*1000
     S             + INCQZ2(JCZ)*100 + MCQF(INCQZ1(JCZ))
            IADW = IADW + NCILBO
          ENDIF
        ENDDO
C
        MOBS(IADO+NCINLV) = (IADW-NCILET-IADO) / NCILBO
        MOBS(IADO+NCIRLN) = NCILET + MOBS(IADO+NCINLV)*NCILBO
C
C--------------------------------------------------------------------
C
C  - 8 -  fin de la boucle sur les messages
C         ---------------------------------
C
      ENDDO
C
      RETURN
      END
C 1 "bator_select.f"
      SUBROUTINE BATOR_SELECT( ROLL , MOBS , KDIMO , MADRO , KNBOBS ,
     s                         CDSID )
C
C-----------------------------------------------------------------------
C  Recherche dans les categories NSYNOP, NDRIBU, NTEMP et NPILOT des
C  messages ayant meme origine et heures de production differentes;
C  parmi ceux trouves, seul le message dont l'heure est la plus proche
C  de celle du reseau est retenu
C-----------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C

C 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV  = 68    , JPNOTP  = 10    , JPPDDR  = 1024  )
      PARAMETER ( JPTDDR  = 3072  , JPNXBDM = 250   , JPXOLN  = 10000 )
      PARAMETER ( JPNVAS  = 9     , JPNBDB  = 10000 , JPONCZ  = 14    )
      PARAMETER ( JPNNCZ  = 7     , JPONCH  = 3     , JPNNCH  = 3     )
      PARAMETER ( JPXSAT  = 6     , JPXCAN  = 27    , JPXANG  = 18    )
      PARAMETER ( JPXNBV  = 2000  , JPXNBMV = 500                     )
      PARAMETER ( JPEOTO  = 5     , JPEOPO  = 5     , JPNVS   = 19    )
      PARAMETER ( JPXDIMI = 7500000         , JPXDIMO = 20000000      )
C-----------------------------------------------------------------------------------------
C 15 "bator_select.f"

C 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NSSM,NCD1AL,
     S                    NCD1TVA,NCD1CON,NCD1NST,NCD1NC,NCD1BLB,
     S                    NCD11DL,NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,
     S                    NCD1MLV,NCD1MUV,NCD1NBS,NCD11BSD,NCD11BST,
     S                    NCD12BSD,NCD12BST,NCD13BSD,NCD13BST,NCD14BSD,
     S                    NCD14BST,NCD15BSD,NCD15BST,NCD11DLS,NCD11DVS,
     S                    NCD11DSS
C
      COMMON / YOMDDR1S / NCD1TSL_WORDS,
     S                    NCD1TSL_INIT_DATE,NCD1TSL_INIT_TIME,
     S                    NCD1TSL_BACKWARD_TIME,NCD1TSL_FORWARD_TIME,
     S                    NCD1TSL_TIME_DELTA,NCD1TSL_NUMSLOTS,
     S                    NCD1TSL_TIMESLOT_NO,NCD1TSL_END_DATE,
     S                    NCD1TSL_END_TIME,NCD1TSL_DATALEN,
     S                    NCD1TSL_NOBS,NCD1TSL_WEIGHT,NCD1TSL_NWLAT,
     S                    NCD1TSL_NWLON,NCD1TSL_SELAT,NCD1TSL_SELON,
     S                    NCD1TSL_OBSTYPE1,NCD1TSL_OBSTYPE2,
     S                    NCD1TSL_OBSTYPE3,NCD1TSL_OBSTYPE4,
     S                    NCD1TSL_OBSTYPE5,NCD1TSL_OBSTYPE6,
     S                    NCD1TSL_OBSTYPE7,NCD1TSL_OBSTYPE8,
     S                    NCD1TSL_OBSTYPE9,NCD1TSL_OBSTYPE10
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
C 16 "bator_select.f"

C 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
C 17 "bator_select.f"

C 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
C 18 "bator_select.f"

C 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
C 19 "bator_select.f"

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 20 "bator_select.f"

C 1 "yomctpm.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCTPM  : comdeck des types de messages dans la BDM
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      CHARACTER CLNMS(JPNXBDM)*10
C
      COMMON / YOMCTPM / CLNMS
C-----------------------------------------------------------------------------------------
C 21 "bator_select.f"

C 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : comdeck contenant la date et le reseau du fichier traite
C  ----------
C  Auteur        : Ph. Caille                                  01/97
C-----------------------------------------------------------------------
      COMMON / YOMDATE / NDATE,NRESO
C-----------------------------------------------------------------------
C 22 "bator_select.f"
C
      CHARACTER CDSID(KNBOBS)*8,CLSID(JPNBDB)*8,CLTP*8,CLSY*8
      INTEGER   MOBS(KDIMO),MADRO(KNBOBS)
      REAL      ROLL(KDIMO)
C
      INTEGER   IDBADR(JPNBDB),IDBDAT(JPNBDB)
      INTEGER   IDBETM(JPNBDB),IMINDT(JPNBDB),IDIFF(JPNBDB)
      REAL      ZDBLAT(JPNBDB),ZDBLON(JPNBDB)
C
      INTEGER   INOTP(KNBOBS),INOPL(KNBOBS),INOSY(KNBOBS)
C
      IAA    = NDATE / 10000
      IMM    = MOD( NDATE/100 , 100 )
      IJJ    = MOD( NDATE , 100 )
      IHH    = NRESO
      IMN    = 0
      IAAMM  = IAA*100 + IMM
      IHHMN  = IHH*60 + IMN
C
C-------------------------------------------------------------------
C
C   - 1 -  Recherche parmi la categorie NDRIBU
C          -----------------------------------
C
 100  CONTINUE
C
      INBDRD = 0
      INBDR  = 0
C
         DO 101 J=1,JPNBDB
         IDBADR(J) = 0
         ZDBLAT(J) = 0.
         ZDBLON(J) = 0.
         IDBDAT(J) = 0
         IDBETM(J) = 0
         IMINDT(J) = 0
         IDIFF(J)  = 0
 101     CONTINUE
C
         DO 103 JO=1,KNBOBS
         IADO  = MADRO(JO)
         ITYPO = MOBS(IADO+NCIOTP)
C
            IF ( ITYPO.EQ.NDRIBU ) THEN
               INBDR = INBDR + 1
C
                  IF ( INBDR.GT.JPNBDB ) THEN
                     WRITE (NULOUT,102) JPNBDB
 102                 FORMAT(/,80(1H=),//,' A T T E N T I O N !   Le ',
     S                      'nombre maximum de DRIBU declare (',I4,
     S                      ') est depasse. ',/,' ------------------',
     S                      '-   Veuillez augmenter la valeur de JPN',
     S                      'BDB dans BATOR. ',//,80(1H=),/)
                     CALL ABORT
                  ENDIF
C
               IDBADR(INBDR) = IADO
               ZDBLAT(INBDR) = ROLL(IADO+NCILAT)
               ZDBLON(INBDR) = ROLL(IADO+NCILON)
               IDBDAT(INBDR) = MOBS(IADO+NCIDAT)
               IDBETM(INBDR) = MOBS(IADO+NCIETM)
               CLSID(INBDR)  = CDSID(JO)
C
               IAA1 = IDBDAT(INBDR)/10000
               IMM1 = MOD( IDBDAT(INBDR)/100 , 100 )
               IJJ1 = MOD( IDBDAT(INBDR)     , 100 )
               IHH1 = IDBETM(INBDR)/10000
               IMN1 = MOD( IDBETM(INBDR)/100 , 100 )
               IAM1 = IAA1*100 + IMM1
C
                  IF ( IJJ1.EQ.IJJ ) THEN
                     IDIFF(INBDR) = IABS( IHHMN - (IHH1*60+IMN1) )
                  ELSE IF ( IMM1.EQ.IMM ) THEN
C
                     IF ( IJJ1.GT.IJJ ) THEN
                        IDIFF(INBDR) = (IHH1*60+IMN1) + 24*60 - IHHMN
                     ELSE IF ( IJJ1.LT.IJJ ) THEN
                        IDIFF(INBDR) = IHHMN + 24*60 - (IHH1*60+IMN1)
                     ENDIF
C
                  ELSE IF ( IAM1.GT.IAAMM ) THEN
                     IDIFF(INBDR) = (IHH1*60+IMN1) + 24*60 - IHHMN
                  ELSE
                     IDIFF(INBDR) = IHHMN + 24*60 - (IHH1*60+IMN1)
                  ENDIF
C
            ENDIF
C
 103     CONTINUE
C
         DO 105 JDR=1,INBDR-1
         IF ( IMINDT(JDR).EQ.1 ) GOTO 105
C
            DO 104 JDRI=JDR+1,INBDR
C
               IF ( CLSID(JDR).EQ.CLSID(JDRI) ) THEN
                  ZDLAT = ABS(ZDBLAT(JDR)-ZDBLAT(JDRI))
                  ZDLON = ABS(ZDBLON(JDR)-ZDBLON(JDRI))
C
                     IF ( ZDLAT.LE.0.5 .AND. ZDLON.LE.0.5 .AND.
     S                    IMINDT(JDRI).EQ.0 ) THEN
                        INBDRD = INBDRD + 1
C
                           IF ( IDIFF(JDR).LE.IDIFF(JDRI) ) THEN
                              IMINDT(JDRI) = 1
                           ELSE
                              IMINDT(JDR) = 1
                           ENDIF
C
                     ENDIF
C
               ENDIF
C
 104        CONTINUE
C
 105     CONTINUE
C
         DO 106 JDR=1,INBDR
         MOBS(IDBADR(JDR)+NCISTD) = 1000000*IMINDT(JDR) +
     S                               MOBS(IDBADR(JDR)+NCISTD)
 106     CONTINUE
C
C-------------------------------------------------------------------
C
C   - 2 -  Recherche parmi la categorie NPILOT
C          -----------------------------------
C
 200  CONTINUE
C
      INBPLD = 0
      INBPL  = 0
      INBPLA = 0
C
         DO 201 J=1,JPNBDB
         IDBADR(J) = 0
         ZDBLAT(J) = 0.
         ZDBLON(J) = 0.
         IDBDAT(J) = 0
         IDBETM(J) = 0
         IMINDT(J) = 0
         IDIFF(J)  = 0
 201     CONTINUE
C
         DO 203 JO=1,KNBOBS
         IADO  = MADRO(JO)
         ITYPO = MOBS(IADO+NCIOTP)
C
            IF ( ITYPO.EQ.NPILOT ) THEN
               INBPL         = INBPL + 1
C
                  IF ( CDSID(JO)(1:2).EQ.'94' .OR.
     S                 CDSID(JO)(1:2).EQ.'95'      ) THEN
                     INBPLA        = INBPLA + 1
                     INOPL(INBPLA) = JO
                  ENDIF
C
                  IF ( INBPL.GT.JPNBDB ) THEN
                     WRITE (NULOUT,202) JPNBDB
 202                 FORMAT(/,80(1H=),//,' A T T E N T I O N !   Le ',
     S                      'nombre maximum de PILOT declare (',I4,
     S                      ') est depasse. ',/,' ------------------',
     S                      '-   Veuillez augmenter la valeur de JPN',
     S                      'BDB dans BATOR. ',//,80(1H=),/)
                     CALL ABORT
                  ENDIF
C
               IDBADR(INBPL) = IADO
               ZDBLAT(INBPL) = ROLL(IADO+NCILAT)
               ZDBLON(INBPL) = ROLL(IADO+NCILON)
               IDBDAT(INBPL) = MOBS(IADO+NCIDAT)
               IDBETM(INBPL) = MOBS(IADO+NCIETM)
               CLSID(INBPL)  = CDSID(JO)
C
               IAA1 = IDBDAT(INBPL)/10000
               IMM1 = MOD( IDBDAT(INBPL)/100 , 100 )
               IJJ1 = MOD( IDBDAT(INBPL)     , 100 )
               IHH1 = IDBETM(INBPL)/10000
               IMN1 = MOD( IDBETM(INBPL)/100 , 100 )
               IAM1 = IAA1*100 + IMM1
C
                  IF ( IJJ1.EQ.IJJ ) THEN
                     IDIFF(INBPL) = IABS( IHHMN - (IHH1*60+IMN1) )
                  ELSE IF ( IMM1.EQ.IMM ) THEN
C
                     IF ( IJJ1.GT.IJJ ) THEN
                        IDIFF(INBPL) = (IHH1*60+IMN1) + 24*60 - IHHMN
                     ELSE IF ( IJJ1.LT.IJJ ) THEN
                        IDIFF(INBPL) = IHHMN + 24*60 - (IHH1*60+IMN1)
                     ENDIF
C
                  ELSE IF ( IAM1.GT.IAAMM ) THEN
                     IDIFF(INBPL) = (IHH1*60+IMN1) + 24*60 - IHHMN
                  ELSE
                     IDIFF(INBPL) = IHHMN + 24*60 - (IHH1*60+IMN1)
                  ENDIF
C
            ENDIF
C
 203     CONTINUE
C
         DO 205 JPL=1,INBPL-1
         IF ( IMINDT(JPL).EQ.1 ) GOTO 205
C
            DO 204 JPLI=JPL+1,INBPL
C
               IF ( CLSID(JPL).EQ.CLSID(JPLI) ) THEN
                  ZDLAT = ABS(ZDBLAT(JPL)-ZDBLAT(JPLI))
                  ZDLON = ABS(ZDBLON(JPL)-ZDBLON(JPLI))
C
                     IF ( ZDLAT.LE.0.5 .AND. ZDLON.LE.0.5 .AND.
     S                    IMINDT(JPLI).EQ.0 ) THEN
                        INBPLD = INBPLD + 1
C
                           IF ( IDIFF(JPL).LE.IDIFF(JPLI) ) THEN
                              IMINDT(JPLI) = 1
                           ELSE
                              IMINDT(JPL) = 1
                           ENDIF
C
                     ENDIF
C
               ENDIF
C
 204        CONTINUE
C
 205     CONTINUE
C
         DO 206 JPL=1,INBPL
         MOBS(IDBADR(JPL)+NCISTD) = 1000000*IMINDT(JPL) +
     S                               MOBS(IDBADR(JPL)+NCISTD)
 206     CONTINUE
C
C-------------------------------------------------------------------
C
C   - 3 -  Recherche parmi la categorie NSYNOP
C          -----------------------------------
C
 300  CONTINUE
C
      INBSYD = 0
      INBSY  = 0
      INBSYA = 0
C
         DO 301 J=1,JPNBDB
         IDBADR(J) = 0
         ZDBLAT(J) = 0.
         ZDBLON(J) = 0.
         IDBDAT(J) = 0
         IDBETM(J) = 0
         IMINDT(J) = 0
         IDIFF(J)  = 0
 301     CONTINUE
C
         DO 303 JO=1,KNBOBS
         IADO  = MADRO(JO)
         ITYPO = MOBS(IADO+NCIOTP)
C
            IF ( ITYPO.EQ.NSYNOP ) THEN
               INBSY         = INBSY + 1
C
                  IF ( CDSID(JO)(1:2).EQ.'94' .OR.
     S                 CDSID(JO)(1:2).EQ.'95'      ) THEN
                     INBSYA        = INBSYA + 1
                     INOSY(INBSYA) = JO
                  ENDIF
C
C
                  IF ( INBSY.GT.JPNBDB ) THEN
                     WRITE (NULOUT,302) JPNBDB
 302                 FORMAT(/,80(1H=),//,' A T T E N T I O N !   Le ',
     S                      'nombre maximum de SYNOP declare (',I4,
     S                      ') est depasse. ',/,' ------------------',
     S                      '-   Veuillez augmenter la valeur de JPN',
     S                      'BDB dans BATOR. ',//,80(1H=),/)
                     CALL ABORT
                  ENDIF
C
               IDBADR(INBSY) = IADO
               ZDBLAT(INBSY) = ROLL(IADO+NCILAT)
               ZDBLON(INBSY) = ROLL(IADO+NCILON)
               IDBDAT(INBSY) = MOBS(IADO+NCIDAT)
               IDBETM(INBSY) = MOBS(IADO+NCIETM)
               CLSID(INBSY)  = CDSID(JO)
C
               IAA1 = IDBDAT(INBSY)/10000
               IMM1 = MOD( IDBDAT(INBSY)/100 , 100 )
               IJJ1 = MOD( IDBDAT(INBSY)     , 100 )
               IHH1 = IDBETM(INBSY)/10000
               IMN1 = MOD( IDBETM(INBSY)/100 , 100 )
               IAM1 = IAA1*100 + IMM1
C
                  IF ( IJJ1.EQ.IJJ ) THEN
                     IDIFF(INBSY) = IABS( IHHMN - (IHH1*60+IMN1) )
                  ELSE IF ( IMM1.EQ.IMM ) THEN
C
                     IF ( IJJ1.GT.IJJ ) THEN
                        IDIFF(INBSY) = (IHH1*60+IMN1) + 24*60 - IHHMN
                     ELSE IF ( IJJ1.LT.IJJ ) THEN
                        IDIFF(INBSY) = IHHMN + 24*60 - (IHH1*60+IMN1)
                     ENDIF
C
                  ELSE IF ( IAM1.GT.IAAMM ) THEN
                     IDIFF(INBSY) = (IHH1*60+IMN1) + 24*60 - IHHMN
                  ELSE
                     IDIFF(INBSY) = IHHMN + 24*60 - (IHH1*60+IMN1)
                  ENDIF
C
            ENDIF
C
 303     CONTINUE
C
         DO 305 JSY=1,INBSY-1
         IF ( IMINDT(JSY).EQ.1 ) GOTO 305
C
            DO 304 JSYI=JSY+1,INBSY
C
               IF ( CLSID(JSY).EQ.CLSID(JSYI) ) THEN
                  ZDLAT = ABS(ZDBLAT(JSY)-ZDBLAT(JSYI))
                  ZDLON = ABS(ZDBLON(JSY)-ZDBLON(JSYI))
C
                     IF ( ZDLAT.LE.0.5 .AND. ZDLON.LE.0.5 .AND.
     S                    IMINDT(JSYI).EQ.0 ) THEN
                        INBSYD = INBSYD + 1
C
                           IF ( IDIFF(JSY).LE.IDIFF(JSYI) ) THEN
                              IMINDT(JSYI) = 1
                           ELSE
                              IMINDT(JSY) = 1
                           ENDIF
C
                     ENDIF
C
               ENDIF
C
 304        CONTINUE
C
 305     CONTINUE
C
         DO 306 JSY=1,INBSY
         MOBS(IDBADR(JSY)+NCISTD) = 1000000*IMINDT(JSY) +
     S                               MOBS(IDBADR(JSY)+NCISTD)
 306     CONTINUE
C
C-------------------------------------------------------------------
C
C   - 4 -  Recherche parmi la categorie NTEMP
C          ----------------------------------
C
 400  CONTINUE
C
      INBTPD = 0
      INBTP  = 0
      INBTPA = 0
C
         DO 401 J=1,JPNBDB
         IDBADR(J) = 0
         ZDBLAT(J) = 0.
         ZDBLON(J) = 0.
         IDBDAT(J) = 0
         IDBETM(J) = 0
         IMINDT(J) = 0
         IDIFF(J)  = 0
 401     CONTINUE
C
         DO 403 JO=1,KNBOBS
         IADO  = MADRO(JO)
         ITYPO = MOBS(IADO+NCIOTP)
         ITYPM = MOD( MOBS(IADO+NCIOCH) , 1000 )
C
            IF ( ITYPO.EQ.NTEMP .AND. ITYPM.NE.NTDROP ) THEN
               INBTP         = INBTP + 1
C
                  IF ( CDSID(JO)(1:2).EQ.'94' .OR.
     S                 CDSID(JO)(1:2).EQ.'95'      ) THEN
                     INBTPA        = INBTPA + 1
                     INOTP(INBTPA) = JO
                  ENDIF
C
                  IF ( INBTP.GT.JPNBDB ) THEN
                     WRITE (NULOUT,402) JPNBDB
 402                 FORMAT(/,80(1H=),//,' A T T E N T I O N !   Le ',
     S                      'nombre maximum de TEMP declare (',I4,
     S                      ') est depasse. ',/,' ------------------',
     S                      '-   Veuillez augmenter la valeur de JPN',
     S                      'BDB dans BATOR. ',//,80(1H=),/)
                     CALL ABORT
                  ENDIF
C
               IDBADR(INBTP) = IADO
               ZDBLAT(INBTP) = ROLL(IADO+NCILAT)
               ZDBLON(INBTP) = ROLL(IADO+NCILON)
               IDBDAT(INBTP) = MOBS(IADO+NCIDAT)
               IDBETM(INBTP) = MOBS(IADO+NCIETM)
               CLSID(INBTP)  = CDSID(JO)
C
               IAA1 = IDBDAT(INBTP)/10000
               IMM1 = MOD( IDBDAT(INBTP)/100 , 100 )
               IJJ1 = MOD( IDBDAT(INBTP)     , 100 )
               IHH1 = IDBETM(INBTP)/10000
               IMN1 = MOD( IDBETM(INBTP)/100 , 100 )
               IAM1 = IAA1*100 + IMM1
C
                  IF ( IJJ1.EQ.IJJ ) THEN
                     IDIFF(INBTP) = IABS( IHHMN - (IHH1*60+IMN1) )
                  ELSE IF ( IMM1.EQ.IMM ) THEN
C
                     IF ( IJJ1.GT.IJJ ) THEN
                        IDIFF(INBTP) = (IHH1*60+IMN1) + 24*60 - IHHMN
                     ELSE IF ( IJJ1.LT.IJJ ) THEN
                        IDIFF(INBTP) = IHHMN + 24*60 - (IHH1*60+IMN1)
                     ENDIF
C
                  ELSE IF ( IAM1.GT.IAAMM ) THEN
                     IDIFF(INBTP) = (IHH1*60+IMN1) + 24*60 - IHHMN
                  ELSE
                     IDIFF(INBTP) = IHHMN + 24*60 - (IHH1*60+IMN1)
                  ENDIF
C
            ENDIF
C
 403     CONTINUE
C
         DO 405 JTP=1,INBTP-1
         IF ( IMINDT(JTP).EQ.1 ) GOTO 405
C
            DO 404 JTPI=JTP+1,INBTP
C
               IF ( CLSID(JTP).EQ.CLSID(JTPI) ) THEN
                  ZDLAT = ABS(ZDBLAT(JTP)-ZDBLAT(JTPI))
                  ZDLON = ABS(ZDBLON(JTP)-ZDBLON(JTPI))
C
                     IF ( ZDLAT.LE.0.5 .AND. ZDLON.LE.0.5 .AND.
     S                    IMINDT(JTPI).EQ.0 ) THEN
                        INBTPD = INBTPD + 1
C
                           IF ( IDIFF(JTP).LE.IDIFF(JTPI) ) THEN
                              IMINDT(JTPI) = 1
                           ELSE
                              IMINDT(JTP) = 1
                           ENDIF
C
                     ENDIF
C
               ENDIF
C
 404        CONTINUE
C
 405     CONTINUE
C
         DO 406 JTP=1,INBTP
         MOBS(IDBADR(JTP)+NCISTD) = 1000000*IMINDT(JTP) +
     S                               MOBS(IDBADR(JTP)+NCISTD)
 406     CONTINUE
C
C-------------------------------------------------------------------
C
C   - 5 -  Recherche des couples (TEMP,SYNOP) australiens
C          ----------------------------------------------
C
 500  CONTINUE
C
      DO JTP=1,INBTPA
      CLTP = CDSID(INOTP(JTP))
C
         DO JSY=1,INBSYA
         CLSY = CDSID(INOSY(JSY))
C
            IF ( CLTP.EQ.CLSY ) THEN
               IADOSY = MADRO(INOSY(JSY))
               INLVSY = MOBS(IADOSY+NCINLV)
               ZPSY   = 110000.
C
                  DO JW=1,INLVSY
                  IADW = IADOSY + NCILET + (JW-1)*NCILBO
                  IVNM = MOBS(IADW+NCIVNM)
                  IF ( IVNM.EQ.NVNUMB(56) )
     S               ZPSY = ABS( ROLL(IADW+NCIPPP) )
                  ENDDO
C
               ZPSY   = ZPSY - 100.
C
               IADOTP = MADRO(INOTP(JTP))
               INLVTP = MOBS(IADOTP+NCINLV)
C
                  DO JW=1,INLVTP
                  IADW = IADOTP + NCILET + (JW-1)*NCILBO
                  IVNM = MOBS(IADW+NCIVNM)
                  ZPPP = ROLL(IADW+NCIPPP)
                  IF ( ( IVNM.EQ.NVNUMB(1) .OR. IVNM.EQ.NVNUMB(2) )
     S                 .AND. ZPPP.GE.ZPSY )
     S               MOBS(IADW+NCIFLG) = 1000 + MOBS(IADW+NCIFLG)
                  ENDDO
C
            ENDIF
C
         ENDDO
C
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 6 -  fin du sous-programme
C         ---------------------
C
 600  CONTINUE
C
      RETURN
      END
C 1 "bator_sigmao.f"
      SUBROUTINE BATOR_SIGMAO(POBS,KDIM,KNBOBS,KADRO)
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

C 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV  = 68    , JPNOTP  = 10    , JPPDDR  = 1024  )
      PARAMETER ( JPTDDR  = 3072  , JPNXBDM = 250   , JPXOLN  = 10000 )
      PARAMETER ( JPNVAS  = 9     , JPNBDB  = 10000 , JPONCZ  = 14    )
      PARAMETER ( JPNNCZ  = 7     , JPONCH  = 3     , JPNNCH  = 3     )
      PARAMETER ( JPXSAT  = 6     , JPXCAN  = 27    , JPXANG  = 18    )
      PARAMETER ( JPXNBV  = 2000  , JPXNBMV = 500                     )
      PARAMETER ( JPEOTO  = 5     , JPEOPO  = 5     , JPNVS   = 19    )
      PARAMETER ( JPXDIMI = 7500000         , JPXDIMO = 20000000      )
C-----------------------------------------------------------------------------------------
C 11 "bator_sigmao.f"

C 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
C 12 "bator_sigmao.f"

C 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
C 13 "bator_sigmao.f"

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 14 "bator_sigmao.f"

C 1 "yomsigo.h"
C-----------------------------------------------------------------------------------------
C  CD YOMSIGO  : profil de reference des parametres du modele statistique
C  ----------
C  Ph. Caille    10.03.1998
C-----------------------------------------------------------------------------------------
C  REF_STAT(x,1) : pression de reference
C  REF_STAT(x,2) : ecart-type d'erreur de reference pour le geopotentiel
C  REF_STAT(x,3) : ecart-type d'erreur de reference pour la temperature
C  REF_STAT(x,4) : ecart-type d'erreur de reference pour le vent
C  REF_STAT(x,5) : portee verticale de reference
C  REF_STAT(x,6) : portee horizontale de reference
C
C  REF_SST       : portee horizontale de reference pour la SST
C-----------------------------------------------------------------------------------------
      REAL REF_STAT(JPNVS,6),REF_SST
      REAL ECTERO(JPNOTP,JPEOTO,JPEOPO,JPNVS)
      REAL ETEOST(JPNVS*(JPNVS-1)/2),ETEOHU(3)
C
      COMMON / YOMSIGO / REF_STAT,REF_SST,ECTERO,ETEOST,ETEOHU
C-----------------------------------------------------------------------------------------

C 15 "bator_sigmao.f"
C
      INTEGER   KADRO(KNBOBS)
      REAL      POBS(KDIM)
C
      INTEGER   INVTPM(JPNXBDM),INVVNM(JPNXBDM),ICDOTP(JPNOTP)
      INTEGER   ICDSB(0:128)
      REAL      ZOUAVE(JPNVS-1),ZLOGP(JPNVS)
C

C 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS-1))
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
C 24 "bator_sigmao.f"
C
      INVTPM = 1
      INVVNM = 0
      ICDOTP = 0
      ICDSB  = 1
C
      INVTPM(NSRSCD) = 1
      INVTPM(NATSCD) = 1
      INVTPM(NSHSCD) = 2
      INVTPM(NABSCD) = 2
      INVTPM(NSHRED) = 2
      INVTPM(NATSHS) = 2
      INVTPM(NSYNOR) = 1
      INVTPM(NSTBCD) = 0
C
      ICDOTP(NSATOB) = 1
C
      ICDSB(60) = 2
      ICDSB(62) = 1
      ICDSB(63) = 4
      ICDSB(68) = 3
      ICDSB(69) = 5
C
      INVVNM(NVNUMB( 3)) = 1
      INVVNM(NVNUMB( 8)) = 2
      INVVNM(NVNUMB(10)) = 2
      INVVNM(NVNUMB( 1)) = 3
      INVVNM(NVNUMB( 2)) = 3
      INVVNM(NVNUMB(56)) = 3
      INVVNM(NVNUMB(57)) = 3
      INVVNM(NVNUMB( 5)) = 4
      INVVNM(NVNUMB( 7)) = 4
      INVVNM(NVNUMB(34)) = 4
      INVVNM(NVNUMB(46)) = 4
      INVVNM(NVNUMB(58)) = 4
      INVVNM(NVNUMB( 4)) = 5
      INVVNM(NVNUMB(12)) = 5
      INVVNM(NVNUMB(61)) = 6
      INVVNM(NVNUMB(62)) = 6
C
      DO J=1,JPNVS
        ZLOGP(J) = LOG( REF_STAT(J,1) )
      ENDDO
C
      DO J=1,JPNVS-1
        ZOUAVE(J) =  1. / ( ZLOGP(J) - ZLOGP(J+1) )
      ENDDO
C
C-------------------------------------------------------------------
C
C  - 1 -  Boucle sur les observations
C         ---------------------------
C
      DO JO=1,KNBOBS
        IADO   = KADRO(JO)
        IOTP   = INT(POBS(IADO+NCMOTP))
        IOCH   = INT(POBS(IADO+NCMOCH))
        ITPM   = KBITLU(IOCH,1,10)
        INOSB  = KBITLU(IOCH,11,7)
        INLV   = INT(POBS(IADO+NCMNLV))
        ICMHLN = INT(POBS(IADO+NCMHLN))
        ICMBLN = INT(POBS(IADO+NCMBLN))
        IF ( ITPM.EQ.NSTOVS .OR. ITPM.EQ.NGTHR2 ) CYCLE
C
        ISTP = ICDOTP(IOTP)*ICDSB(INOSB) + INVTPM(ITPM)
C
C-------------------------------------------------------------------
C
C  - 2 -  Boucle sur les wagons
C         ---------------------
C
        DO JW=1,INLV
          INIVO  = 0
          ZPRESS = 1.
          IADW   = IADO + ICMHLN + (JW-1)*ICMBLN
          IVNM   = INT(POBS(IADW+NCMVNM))
          IPAR   = INVVNM(IVNM)
C
C  saisie des ecarts-type d'erreur de representativite
C  et de persistance
C
          POBS(IADW+NCMRER) = 0.
          POBS(IADW+NCMPER) = 0.
C
C  saisie de l'ecart-type d'erreur d'obs. final par defaut
C
          POBS(IADW+NCMFOE) = POBS(IADW+NCMOER)
          IF ( IPAR.EQ.0 ) CYCLE
C
C  saisie de l'ecart-type d'erreur d'obs. final
C  pour les donnees diffusiometriques
C
          IF ( IPAR.EQ.6 ) THEN
             POBS(IADW+NCMOER) = 2.
             POBS(IADW+NCMFOE) = POBS(IADW+NCMOER)
             CYCLE
          ENDIF
C
C  recherche des indices niveaux pression idoines
C
          IF ( IOTP.EQ.NAIREP .OR. IOTP.EQ.NSATOB .OR.
     &         IOTP.EQ.NTEMP  .OR. IOTP.EQ.NPILOT      ) THEN
            ZPRESS = POBS(IADW+NCMPPP)
            INIVO  = 0
C
            DO JNIV=JPNVS-1,1,-1
              IF ( ZPRESS.GT.REF_STAT(JNIV+1,1) ) INIVO = JNIV
            ENDDO
          ENDIF
C
C  saisie de l'ecart-type d'erreur d'observation
C
          IF ( IOTP.EQ.NSATEM ) THEN
            IF ( IVNM.NE.NVNUMB(4) ) CYCLE
            PRESB  = POBS(IADW+NCMPRL)
            PRESH  = POBS(IADW+NCMPPP)
            INDCOU = 0
            ZEPS   = 1.E-5
C
            POBS(IADW+NCMOER) = 9999.99
            DO JB=1,JPNVS-1
              DO JH=JB+1,JPNVS
                INDCOU = INDCOU + 1
                ZECT   = REF_STAT(JB,1) - REF_STAT(JB+1,1) - ZEPS
                IF ( ABS(PRESB-REF_STAT(JB,1)).LT.ZECT .AND.
     &               ABS(PRESH-REF_STAT(JH,1)).LT.ZEPS       )
     &            POBS(IADW+NCMOER) = ETEOST(INDCOU)
              ENDDO
            ENDDO
C
            IF ( ABS(PRESH-70000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(7)
            ELSEIF ( ABS(PRESH-50000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(6)
            ELSEIF ( ABS(PRESH-30000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(5)
            ELSEIF ( ABS(PRESH-10000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(4)
            ELSEIF ( ABS(PRESH-5000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(3)
            ELSEIF ( ABS(PRESH-3000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(2)
            ELSEIF ( ABS(PRESH-1000.).LT.ZEPS ) THEN
              POBS(IADW+NCMOER) = ETEOST(1)
            ELSE
              WRITE (NULOUT,*) ' SATEM bizarre  P bas ',
     &                         PRESB,' P haut ', PRESH
            ENDIF
C
          ELSEIF ( IOTP.EQ.NAIREP .OR. IOTP.EQ.NSATOB .OR.
     &             IOTP.EQ.NTEMP  .OR. IOTP.EQ.NPILOT      ) THEN
            IF ( INIVO .EQ. 0 ) THEN
              POBS(IADW+NCMOER) = ECTERO(IOTP,ISTP,IPAR,JPNVS)
            ELSE
              POBS(IADW+NCMOER) = ZOUAVE(INIVO) *
     &  ( (ZLOGP(INIVO)-LOG(ZPRESS))*ECTERO(IOTP,ISTP,IPAR,INIVO+1) +
     &    (LOG(ZPRESS)-ZLOGP(INIVO+1))*ECTERO(IOTP,ISTP,IPAR,INIVO)   )
            ENDIF
          ELSE
            POBS(IADW+NCMOER) = ECTERO(IOTP,ISTP,IPAR,1)
          ENDIF
C
C  saisie de l'ecart-type d'erreur d'obs. finale
C
          POBS(IADW+NCMFOE) = POBS(IADW+NCMOER)
        ENDDO
      ENDDO
C
C-------------------------------------------------------------------
C
      RETURN
      END
C 1 "bator_ticoli.f"
      SUBROUTINE BATOR_TICOLI
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

C 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV  = 68    , JPNOTP  = 10    , JPPDDR  = 1024  )
      PARAMETER ( JPTDDR  = 3072  , JPNXBDM = 250   , JPXOLN  = 10000 )
      PARAMETER ( JPNVAS  = 9     , JPNBDB  = 10000 , JPONCZ  = 14    )
      PARAMETER ( JPNNCZ  = 7     , JPONCH  = 3     , JPNNCH  = 3     )
      PARAMETER ( JPXSAT  = 6     , JPXCAN  = 27    , JPXANG  = 18    )
      PARAMETER ( JPXNBV  = 2000  , JPXNBMV = 500                     )
      PARAMETER ( JPEOTO  = 5     , JPEOPO  = 5     , JPNVS   = 19    )
      PARAMETER ( JPXDIMI = 7500000         , JPXDIMO = 20000000      )
C-----------------------------------------------------------------------------------------
C 11 "bator_ticoli.f"

C 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NSSM,NCD1AL,
     S                    NCD1TVA,NCD1CON,NCD1NST,NCD1NC,NCD1BLB,
     S                    NCD11DL,NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,
     S                    NCD1MLV,NCD1MUV,NCD1NBS,NCD11BSD,NCD11BST,
     S                    NCD12BSD,NCD12BST,NCD13BSD,NCD13BST,NCD14BSD,
     S                    NCD14BST,NCD15BSD,NCD15BST,NCD11DLS,NCD11DVS,
     S                    NCD11DSS
C
      COMMON / YOMDDR1S / NCD1TSL_WORDS,
     S                    NCD1TSL_INIT_DATE,NCD1TSL_INIT_TIME,
     S                    NCD1TSL_BACKWARD_TIME,NCD1TSL_FORWARD_TIME,
     S                    NCD1TSL_TIME_DELTA,NCD1TSL_NUMSLOTS,
     S                    NCD1TSL_TIMESLOT_NO,NCD1TSL_END_DATE,
     S                    NCD1TSL_END_TIME,NCD1TSL_DATALEN,
     S                    NCD1TSL_NOBS,NCD1TSL_WEIGHT,NCD1TSL_NWLAT,
     S                    NCD1TSL_NWLON,NCD1TSL_SELAT,NCD1TSL_SELON,
     S                    NCD1TSL_OBSTYPE1,NCD1TSL_OBSTYPE2,
     S                    NCD1TSL_OBSTYPE3,NCD1TSL_OBSTYPE4,
     S                    NCD1TSL_OBSTYPE5,NCD1TSL_OBSTYPE6,
     S                    NCD1TSL_OBSTYPE7,NCD1TSL_OBSTYPE8,
     S                    NCD1TSL_OBSTYPE9,NCD1TSL_OBSTYPE10
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
C 12 "bator_ticoli.f"

C 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
C 13 "bator_ticoli.f"

C 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
C 14 "bator_ticoli.f"

C 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
C 15 "bator_ticoli.f"

C 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans BATOR
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   MCQP(0:3),MCQF(0:3)
C
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RDAY,REA,REPSM,RSIYEA,RSIDAY
     S   ROMEGA,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,RMO3,RD,RV,RCPD,RCPV,
     S   RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,RLSTT,RLVZER,RLSZER,
     S   RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS,RGAMD,
     S   RBETD,RALPD,RDERAD,RADDEG,RLOG10,RCOEF,REPSILON,MCQP,MCQF
C-----------------------------------------------------------------------------------------

C 40

C 16 "bator_ticoli.f"

C 1 "yomatms.h"
C-----------------------------------------------------------------------------------------
C  CD YOMATMS  : comdeck des tableaux et constantes relatifs a la definition
C  ----------    de l'athmosphere standard
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      REAL   RATMSZ(JPNVAS),RATMST(JPNVAS),RATMSP(JPNVAS),RDTDZ(JPNVAS)
C
      COMMON / YOMATMS / RATMSZ,RATMST,RATMSP,RDTDZ
C-----------------------------------------------------------------------------------------
C 17 "bator_ticoli.f"

C 1 "yomctpm.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCTPM  : comdeck des types de messages dans la BDM
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      CHARACTER CLNMS(JPNXBDM)*10
C
      COMMON / YOMCTPM / CLNMS
C-----------------------------------------------------------------------------------------
C 18 "bator_ticoli.f"

C 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme BATOR
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMDIRS / LMODAI,LINCRE,NRESUPD,NODEPT
C-----------------------------------------------------------------------
C 19 "bator_ticoli.f"

C 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : comdeck contenant la date et le reseau du fichier traite
C  ----------
C  Auteur        : Ph. Caille                                  01/97
C-----------------------------------------------------------------------
      COMMON / YOMDATE / NDATE,NRESO
C-----------------------------------------------------------------------
C 20 "bator_ticoli.f"
C
      CHARACTER CLSID(50000)*8,CLNSID(50000)*8,CLNOEC(34)*5
      CHARACTER CLADAT*8,CLHEUR*10
      INTEGER   IOBIN(JPXDIMI),ICQ(5),INFO(4)
      INTEGER   INBOTP(JPNOTP),IPROTP(JPNOTP),INPROTP(JPNOTP)
      INTEGER   INADTOV(50000),IOADTOV(50000)
      INTEGER   IOADRO(50000),IADRO(50000),INADRO(50000)
      INTEGER   IVNM(500),IFLG(500)
      INTEGER   IPWNT(50000),ICODFL(0:3)
      INTEGER   INBSAT(JPXSAT),ITYPSAT(JPXSAT)
      INTEGER   INBMAID(4,5),INBMAIF(4,5),INBMAIS(4,5)
      REAL      ZOBIN(JPXDIMI),ZPPP(500),ZPRL(500),ZVAR(500)
      REAL      ZSTDORD(0:4,27)
      REAL      ZDDR1(NLENCD1),ZDDR2(NLENCD2),ZDDRS(NLENCD1+NLENCD2)
      INTEGER   , DIMENSION(:) ,  ALLOCATABLE ::  IADWNT
      REAL      , DIMENSION(:) ,  ALLOCATABLE ::  ZOBS
C
C  declaration specifiques aux messages d'aeronefs
C  -----------------------------------------------
C
      CHARACTER , DIMENSION(:) ,  ALLOCATABLE ::  CLSIDM
      INTEGER   , DIMENSION(:) ,  ALLOCATABLE ::  INADM
      INTEGER   , DIMENSION(:) ,  ALLOCATABLE ::  IOBMOD
      REAL      , DIMENSION(:) ,  ALLOCATABLE ::  ZOBMOD
C
C  declaration specifiques aux satellites
C  --------------------------------------
C
      CHARACTER CLNOSAT(JPXSAT,3)*3
      INTEGER   INTCV(JPXSAT,3,0:3)
C
C  declaration des variables propre a la liste noire
C  -------------------------------------------------
C
      LOGICAL   LLLINO,LLOBLN,LLVNMLN(200)
      CHARACTER CLONE(JPNOTP,1000)*8
      CHARACTER CLTPMS(JPNOTP,1000)*10,CLBDM*10
      INTEGER   INSTLN(JPNOTP),ICODLN(JPNOTP,1000)
C
      INTEGER   ISUITE(1,50000),IWORK(65536),INDEX(50000)
C
C  declaration des "function"
C  --------------------------
C

C 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS-1))
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
C 65 "bator_ticoli.f"
C
C  initialisations par defaut
C  --------------------------
C
      ZDDR1(1:NLEND1I)                                 = FLOAT(NABSO)
      ZDDR2(1:NLEND1I)                                 = FLOAT(NABSO)
      ZDDR1(NLEND1I+1:NLEND1I+NLEND1R)                 = RABSO
      ZDDR2(NLEND1I+1:NLEND1I+NLEND1R)                 = RABSO
      ZDDR1(NLEND1I+NLEND1R+1:NLEND1I+NLEND1R+NLEND1C) = FLOAT(NABSO)
      ZDDR2(NLEND1I+NLEND1R+1:NLEND1I+NLEND1R+NLEND1C) = FLOAT(NABSO)
C
      IOADRO  = 0
      IADRO   = 0
      INADTOV = 0
      IOADTOV = 0
      IPWNT   = 0
      ITYPSAT = -1
      INBSAT  = 0
      ZSTDORD = 9999.99
C
      ICODFL(0)     =    0
      ICODFL(1)     =    2
      ICODFL(2)     =    3
      ICODFL(3)     =    1
C
      ZSTDORD(1, 1) = 1.17
      ZSTDORD(1, 2) =  .37
      ZSTDORD(1, 3) =  .39
      ZSTDORD(1, 4) =  .25
      ZSTDORD(1, 5) =  .30
      ZSTDORD(1, 6) =  .40
      ZSTDORD(1, 7) =  .61
      ZSTDORD(1,10) =  .81
      ZSTDORD(1,11) = 1.30
      ZSTDORD(1,12) = 1.50
      ZSTDORD(1,13) =  .53
      ZSTDORD(1,14) =  .37
      ZSTDORD(1,15) =  .29
      ZSTDORD(1,22) =  .33
      ZSTDORD(1,23) =  .22
      ZSTDORD(1,24) =  .28
      ZSTDORD(2, 1) = 1.17
      ZSTDORD(2, 2) =  .37
      ZSTDORD(2, 3) =  .39
      ZSTDORD(2, 4) =  .25
      ZSTDORD(2, 5) =  .30
      ZSTDORD(2, 6) =  .50
      ZSTDORD(2, 7) =  .90
      ZSTDORD(2,10) = 1.30
      ZSTDORD(2,11) = 1.30
      ZSTDORD(2,12) = 1.50
      ZSTDORD(2,13) =  .90
      ZSTDORD(2,14) =  .60
      ZSTDORD(2,15) =  .40
      ZSTDORD(2,22) =  .33
      ZSTDORD(2,23) =  .22
      ZSTDORD(2,24) =  .28
      ZSTDORD(3, 1) = 1.17
      ZSTDORD(3, 2) =  .37
      ZSTDORD(3, 3) =  .39
      ZSTDORD(3,22) =  .33
      ZSTDORD(3,23) =  .22
      ZSTDORD(3,24) =  .28
C
      INBOCOP       = 0
      INBSYNOP      = 0
      INBSHIP       = 0
      INBSYNOR      = 0
      INBAIREP      = 0
      INBAMDAR      = 0
      INBACAR       = 0
      INBSATOB      = 0
      INBSATGEO     = 0
      INBBUOY       = 0
      INBBATHY      = 0
      INBTESAC      = 0
      INBTEMP       = 0
      INBTEMPSHIP   = 0
      INBTEMPDROP   = 0
      INBTEMPMOBIL  = 0
      INBTEMPSIMUL  = 0
      INBPILOT      = 0
      INBPILOTSHIP  = 0
      INBPILOTMOBIL = 0
      INBPROFILEUR  = 0
      INBSATEM      = 0
      INBTOVS120    = 0
      INBERS1UWI    = 0
C
      CLNOEC        = '     '
C
C  Lecture de la liste des observations a ne pas utiliser
C  ------------------------------------------------------
C
      LLLINO = .FALSE.
C
      OPEN (UNIT=NULFLN,FILE='PATOUCH',STATUS='OLD',FORM='FORMATTED',
     S      IOSTAT=IVG)
C
      IF ( IVG.NE.0 ) THEN
        WRITE (NULOUT,001) IVG
 001    FORMAT(//,' Ouverture fichier contenant la liste des '
     S         'observations a ne pas utiliser impossible   '
     S         'Code reponse : ',I13,//)
        GOTO 100
      ENDIF
C
      INSTLN = 1
C
 002  READ (NULFLN,003,ERR=004,END=005) ITYPST,
     S                                  CLTPMS(ITYPST,INSTLN(ITYPST)),
     S                                  ICODLN(ITYPST,INSTLN(ITYPST)),
     S                                  CLONE(ITYPST,INSTLN(ITYPST))
 003  FORMAT(I2,1X,A10,1X,I3,1X,A8)
      INSTLN(ITYPST) = INSTLN(ITYPST) + 1
 004  GOTO 002
C
 005  CLOSE (NULFLN)
C
      DO J=1,JPNOTP
        INSTLN(J) = INSTLN(J) - 1
        IF ( INSTLN(J).NE.0 ) LLLINO = .TRUE.
      ENDDO
C
      INTCV   = 0
      CLNOSAT = '   '
C
      CLSID  = '        '
      CLNSID = '        '
C
C-------------------------------------------------------------------
C
C   - 1 -  Chargement des observations
C          ---------------------------
C
 100  CONTINUE
C
C  Ouverture du fichier issu de l'extraction
C  -----------------------------------------
C
      OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='UNKNOWN')
C
      READ (NULOBI,*) NDATE,NRESO
      WRITE (NULOUT,101) NDATE,NRESO,LMODAI,LINCRE,NRESUPD,NODEPT
 101  FORMAT(/,' Date du fichier           : ',I10,/,
     S         ' Reseau traite             : ',I10,///,
     S         ' contenu de NADIRS : ',/,1X,17('-'),//,
     S         '   LMODAI      .',L1,'.',/,
     S         '   LINCRE      .',L1,'.',/,
     S         '   NRESUPD     ',I3,/,
     S         '   NODEPT      ',I3,///)
C
      IHEURE = NRESO * 10000
C
      IFIN   = 0
      INBOBS = 0
C
      DO JOBS=1,50000
        IOADRO(JOBS) = IFIN
        READ (NULOBI,*,END=102)
     S     IOBIN(IFIN+NCIRLN),IOBIN(IFIN+NCIOTP),IOBIN(IFIN+NCIOCH),
     S     ZOBIN(IFIN+NCILAT),ZOBIN(IFIN+NCILON),CLNSID(JOBS),
     S     IOBIN(IFIN+NCIDAT),IOBIN(IFIN+NCIETM),ZOBIN(IFIN+NCIALT),
     S     IOBIN(IFIN+NCINLV),IOBIN(IFIN+NCIRFL),IOBIN(IFIN+NCISTD),
     S     (IVNM(J),ZPPP(J),ZPRL(J),ZVAR(J),IFLG(J),
     S     J=1,IOBIN(IFIN+NCINLV))
C
        DO JW=1,IOBIN(IFIN+NCINLV)
          ID = IFIN + NCILET + (JW-1)*NCILBO
          IOBIN(ID+NCIVNM) = IVNM(JW)
          ZOBIN(ID+NCIPPP) = ZPPP(JW)
          ZOBIN(ID+NCIPRL) = ZPRL(JW)
          ZOBIN(ID+NCIVAR) = ZVAR(JW)
          IOBIN(ID+NCIFLG) = IFLG(JW)
        ENDDO
C
        IFIN   = IFIN + IOBIN(IFIN+1)
        INBOBS = INBOBS + 1
      ENDDO
C
 102  CLOSE(NULOBI)
C
      IFININ = IFIN
C
C-------------------------------------------------------------------
C
C   - 2 -  Tri par type d'observation
C          --------------------------
C
 200  CONTINUE
C
      DO JO=1,INBOBS
        IADO = IOADRO(JO)
        IOTP = IOBIN(IADO+NCIOTP)
        ISUITE(1,JO) = JO + IOTP*100000
      ENDDO
C
      IMODE   = 0
C
      CALL BATOR_TRI(IMODE,IWORK,ISUITE,INDEX,INBOBS)
C
      DO JO=1,INBOBS
        IADRO(JO) = IOADRO( MOD( ISUITE(1,INDEX(JO)) , 100000 ) )
        CLSID(JO) = CLNSID( MOD( ISUITE(1,INDEX(JO)) , 100000 ) )
      ENDDO
C
C  pour chaque categorie d'obs. positionnement premiere obs.
C  ---------------------------------------------------------
C
      INBOTP = 0
      ITYPO  = 0
C
      DO JO=1,INBOBS
        IADO         = IADRO(JO)
        IOTP         = IOBIN(IADO+NCIOTP)
        INBOTP(IOTP) = INBOTP(IOTP) + 1
C
        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          IPROTP(ITYPO) = JO - 1
        ENDIF
      ENDDO
C
C-------------------------------------------------------------------
C
C   - 3 -  Traitements specifiques
C          -----------------------
C
 300  CONTINUE
C
C--------------------------------------------------------------------

C   - 3.1 -  Recherche dans les categories NDRIBU, NPILOT, NSYNOP et
C            et NTEMP  des messages  ayant meme origine et heures de
C            production  differentes;  parmi ceux  trouves,  seul le
C            message  dont l'heure  est la  plus proche  de celle du
C            reseau est retenu
C            -------------------------------------------------------
C
      CALL BATOR_SELECT(ZOBIN(1),IOBIN(1),IFIN,IADRO(1),INBOBS,CLSID)
C
C--------------------------------------------------------------------
C
C   - 3.2 -  Traitement des messages d'aeronefs
C            ----------------------------------
C
        INBMAID = 0
        INBMAIF = 0
        INBMAIS = 0
C
        DO JO=1,INBOTP(NAIREP)
          IADO = IADRO(IPROTP(NAIREP)+JO)
          IOTP = IOBIN(IADO+NCIOTP)
          ITPM = MOD( IOBIN(IADO+NCIOCH) , 1000 )
          IPHV = MOD( IOBIN(IADO+NCIOCH)/10000 , 10 )
          IF ( ITPM.EQ.141 ) THEN
            IMES = 1
          ELSE IF ( ITPM.EQ.144 ) THEN
            IMES   = 2
          ELSE IF ( ITPM.EQ.145 ) THEN
            IMES = 3
          ELSE
            IMES = 4
          ENDIF
          IF ( IPHV.EQ.3 .OR. IPHV.EQ.4 ) THEN
            IFV = 1
          ELSE IF ( IPHV.EQ.5 ) THEN
            IFV = 2
          ELSE IF ( IPHV.EQ.6 ) THEN
            IFV = 3
          ELSE
            IFV = 4
          ENDIF
          INBMAID(IMES,IFV) = INBMAID(IMES,IFV) + 1
          INBMAID(IMES,  5) = INBMAID(IMES,  5) + 1
        ENDDO
C
        CALL BATOR_AERO(IOBIN,ZOBIN,IFIN,INBOBS,IADRO,CLSID,
     S                  INBOTP(NAIREP),IPROTP(NAIREP))
C
        DO JO=1,INBOTP(NAIREP)
          IADO = IADRO(IPROTP(NAIREP)+JO)
          IOTP = IOBIN(IADO+NCIOTP)
          ITPM = MOD( IOBIN(IADO+NCIOCH) , 1000 )
          IPHV = MOD( IOBIN(IADO+NCIOCH)/10000 , 10 )
          ISUPAC = MOD( IOBIN(IADO+NCISTD)/1000000 , 10 )
          IF ( ITPM.EQ.141 ) THEN
            IMES = 1
          ELSE IF ( ITPM.EQ.144 ) THEN
            IMES   = 2
          ELSE IF ( ITPM.EQ.145 ) THEN
            IMES = 3
          ELSE
            IMES = 4
          ENDIF
          IF ( IPHV.EQ.3 .OR. IPHV.EQ.4 ) THEN
            IFV = 1
          ELSE IF ( IPHV.EQ.5 ) THEN
            IFV = 2
          ELSE IF ( IPHV.EQ.6 ) THEN
            IFV = 3
          ELSE
            IFV = 4
          ENDIF
          IF ( ISUPAC.EQ.1 ) THEN
            INBMAIS(IMES,IFV) = INBMAIS(IMES,IFV) + 1
            INBMAIS(IMES,  5) = INBMAIS(IMES,  5) + 1
          ELSE
            INBMAIF(IMES,IFV) = INBMAIF(IMES,IFV) + 1
            INBMAIF(IMES,  5) = INBMAIF(IMES,  5) + 1
          ENDIF
        ENDDO
        WRITE (NULOUT,301) (INBMAID(1,J),J=1,5)
        WRITE (NULOUT,302) (INBMAID(2,J),J=1,5)
        WRITE (NULOUT,303) (INBMAID(3,J),J=1,5)
        WRITE (NULOUT,304) (INBMAID(4,J),J=1,5)
        WRITE (NULOUT,305) (INBMAIS(1,J),J=1,5)
        WRITE (NULOUT,302) (INBMAIS(2,J),J=1,5)
        WRITE (NULOUT,303) (INBMAIS(3,J),J=1,5)
        WRITE (NULOUT,304) (INBMAIS(4,J),J=1,5)
        WRITE (NULOUT,306) (INBMAIF(1,J),J=1,5)
        WRITE (NULOUT,302) (INBMAIF(2,J),J=1,5)
        WRITE (NULOUT,303) (INBMAIF(3,J),J=1,5)
        WRITE (NULOUT,304) (INBMAIF(4,J),J=1,5)
 301    FORMAT(//,10X,'dans le fichier OBSOUL, issu de la BDM ',//,
     S         ,12X,49('-'),/,11X,'|   vol      montee  descente  ',
     S         '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |',
     S         5(I7,'  |'),/,2X,59('-'))
 302    FORMAT(' |  AMDAR  |',5(I7,'  |'),/,2X,59('-'))
 303    FORMAT(' |   ACAR  |',5(I7,'  |'),/,2X,59('-'))
 304    FORMAT(' |  autre  |',5(I7,'  |'),/,2X,59('-'),/)
 305    FORMAT(10X,'Observations supprimees ',//,
     S         ,12X,49('-'),/,11X,'|   vol      montee  descente  ',
     S         '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |',
     S         5(I7,'  |'),/,2X,59('-'))
 306    FORMAT(10X,'Observations retenues ',//,
     S         12X,49('-'),/,11X,'|   vol      montee  descente  ',
     S         '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |',
     S         5(I7,'  |'),/,2X,59('-'))
C
C--------------------------------------------------------------------
C
C  - 4 -  Transformation des SATEM 14+3 couches en SATEM 7+3 couches
C         ----------------------------------------------------------
C
 400  CONTINUE
C
      CALL BATOR_SATEM_7C(ZOBIN,IOBIN,IFIN,IADRO,INBOBS,
     S                    INBOTP(NSATEM),IPROTP(NSATEM))
C
C--------------------------------------------------------------------
C
C  - 5 -  Reformatage des observations
C         ----------------------------
C
 500  CONTINUE
C
C--------------------------------------------------------------------
C
C  - 5.1 -  Suppression des SYNOP, DRIBU, TEMP et PILOT dupliques
C           saisie des messages d'aeronefs modifies
C           -----------------------------------------------------
C
 510  CONTINUE
C
      INEWNB = 0
C
      DO JO=1,INBOBS
        ILPREND = 0
        IOAD    = IADRO(JO)
        IOTP    = IOBIN(IOAD+NCIOTP)
        IF ( ( IOTP.EQ.NDRIBU .OR. IOTP.EQ.NPILOT .OR.
     S         IOTP.EQ.NSYNOP .OR. IOTP.EQ.NTEMP  .OR.
     S         IOTP.EQ.NAIREP ) .AND.
     S         IOBIN(IOAD+NCISTD)/1000000.EQ.1         ) THEN
          ILPREND = 0
        ELSE
          ILPREND = 1
        ENDIF
        IF ( ILPREND.EQ.1 ) THEN
          INEWNB         = INEWNB + 1
          IOADRO(INEWNB) = IADRO(JO)
          CLNSID(INEWNB) = CLSID(JO)
        ENDIF
      ENDDO
C
      INBOBS = INEWNB
C
C--------------------------------------------------------------------
C
C  - 5.2 -  Tri par categories de messages
C           ------------------------------
C
 520  CONTINUE
C
      DO JO=1,INBOBS
        IADO = IOADRO(JO)
        IOTP = IOBIN(IADO+NCIOTP)
        ISUITE(1,JO) = JO + IOTP*100000
      ENDDO
C
      IMODE   = 0
C
      CALL BATOR_TRI(IMODE,IWORK,ISUITE,INDEX,INBOBS)
C
      DO JO=1,INBOBS
        IADRO(JO) = IOADRO( MOD( ISUITE(1,INDEX(JO)) , 100000 ) )
        CLSID(JO) = CLNSID( MOD( ISUITE(1,INDEX(JO)) , 100000 ) )
      ENDDO
C
C  Pour chaque categorie d'obs. positionnement premiere obs.
C  ---------------------------------------------------------
C
      INBOTP = 0
      IPROTP = -1
      ITYPO  = 0
C
      DO JO=1,INBOBS
        IADO         = IADRO(JO)
        IOTP         = IOBIN(IADO+NCIOTP)
        INBOTP(IOTP) = INBOTP(IOTP) + 1
C
        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          IPROTP(ITYPO) = JO - 1
        ENDIF
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 5.3 -  Positionnement des obs. dans ZOBS
C           ---------------------------------
C
 530  CONTINUE
C
C  allocation de IADWNT
C
      INLVT = 0
      DO JO=1,INBOBS
        IADO       = IADRO(JO)
        INLV       = IOBIN(IADO+NCINLV)
        ITPM       = MOD( IOBIN(IADO+NCIOCH) , 1000 )
        INWS       = 0
        IF ( ITPM.NE.NGTHR2 ) THEN
          DO JW=1,INLV
            IADW  = IADO + NCILET + (JW-1)*NCILBO
            IOVNM = IOBIN(IADW+NCIVNM)
            IF ( IOVNM.EQ.NVNUMB( 1) .OR. IOVNM.EQ.NVNUMB(56) .OR.
     &           IOVNM.EQ.NVNUMB(62)      ) INWS = INWS + 1
          ENDDO
        ELSE
          INLV = INLV - 3
        ENDIF
        INLVT = INLVT + INLV + INWS
      ENDDO
C
      ALLOCATE ( IADWNT(INLVT) )
      IADWNT = 0
      WRITE (NULOUT,531)
      WRITE (NULOUT,532) ' IADWNT   ',SIZE(IADWNT),SHAPE(IADWNT)
 531  FORMAT(/'   Allocation de tableaux ',/,3X,22('-'),/)
 532  FORMAT(' tableau ',A10,' alloue ',2I11)
C
      IFIN   = 0
      IPW    = 0
      INBTOV = 0
C
      DO JO=1,INBOBS
        IADO       = IADRO(JO)
        INLV       = IOBIN(IADO+NCINLV)
        ITPM       = MOD( IOBIN(IADO+NCIOCH) , 1000 )
        INWS       = 0
        IPWNT(JO)  = IPW
        IPWP       = 0
        INADRO(JO) = IFIN
C
        IF ( ITPM.NE.NGTHR2 ) THEN
          DO JW=1,INLV
            IADW  = IADO + NCILET + (JW-1)*NCILBO
            IPW   = IPW + 1
            IPWP  = IPWP + 1
            IADWNT(IPWNT(JO)+JW) = IPWP
            IOVNM = IOBIN(IADW+NCIVNM)
            IF ( IOVNM.EQ.NVNUMB( 1) .OR. IOVNM.EQ.NVNUMB(56) .OR.
     &           IOVNM.EQ.NVNUMB(62)      ) THEN
              IPW  = IPW + 1
              IPWP = IPWP + 1
              INWS = INWS + 1
            ENDIF
          ENDDO
          ICMLET = NCMLET
        ELSE
          DO JW=4,INLV
            IPW   = IPW + 1
            IPWP  = IPWP + 1
            IADWNT(IPWNT(JO)+JW-3) = IPWP
          ENDDO
          INLV   = INLV - 3
          ICMLET = NCMLET + NLNOHTOV
          INBTOV = INBTOV + 1
          IOADTOV(INBTOV) = IADRO(JO)
          INADTOV(INBTOV) = INADRO(JO)
        ENDIF
        IFIN = IFIN + ICMLET + (INLV+INWS)*NCMLBO
      ENDDO
C
      ALLOCATE ( ZOBS(IFIN) )
      WRITE (NULOUT,532) ' ZOBS     ',SIZE(ZOBS),SHAPE(ZOBS)
C
      ZOBS = RABSO
C
C--------------------------------------------------------------------
C
C  - 5.4 -  Saisie des valeurs constantes dans la locomotive
C           ------------------------------------------------
C
 540  CONTINUE
C
      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        ZOBS(IADO+NCMIRLN)  = FLOAT(NABSO)
        ZOBS(IADO+NCMHLN)   = FLOAT(NCMFHL)
        ZOBS(IADO+NCMIHLN)  = FLOAT(NLNFHI+NLNOHI)
        ZOBS(IADO+NCMHFLN)  = FLOAT(NCMFHL)
        ZOBS(IADO+NCMFHILN) = FLOAT(NLNFHI)
        ZOBS(IADO+NCMFHCLN) = FLOAT(NLNFHC)
        ZOBS(IADO+NCMOHILN) = FLOAT(NLNOHI)
        ZOBS(IADO+NCMBLN)   = FLOAT(NCMLBO)
        ZOBS(IADO+NCMBILN)  = FLOAT(NLNFBI+NLNRBI+NLNOBI)
        ZOBS(IADO+NCMBFL)   = FLOAT(NCMFBL)
        ZOBS(IADO+NCMBFIL)  = FLOAT(NLNFBI)
        ZOBS(IADO+NCMBRL)   = FLOAT(NCMRBL)
        ZOBS(IADO+NCMBRIL)  = FLOAT(NLNRBI)
        ZOBS(IADO+NCMBTL)   = FLOAT(NCMOBL)
        ZOBS(IADO+NCMBTIL)  = FLOAT(NLNOBI)
        ZOBS(IADO+NCMONM)   = FLOAT(NABSO)
        ZOBS(IADO+NCMOTP)   = FLOAT(IOBIN(IOAD+NCIOTP))
        ZOBS(IADO+NCMDAT)   = FLOAT(IOBIN(IOAD+NCIDAT))
        ZOBS(IADO+NCMETM)   = FLOAT(IOBIN(IOAD+NCIETM))
        ZOBS(IADO+NCMNLV)   = FLOAT(IOBIN(IOAD+NCINLV))
        ZOBS(IADO+NCMRST)   = FLOAT(0)
        ZOBS(IADO+NCMREV1)  = FLOAT(0)
        ZOBS(IADO+NCMRBLE)  = FLOAT(0)
        ZOBS(IADO+NCMBOX)   = FLOAT(NABSO)
C
        ZOBS(IADO+NCMSID )  = ICHAR(CLSID(JO)(1:1))
        ZOBS(IADO+NCMSID2)  = ICHAR(CLSID(JO)(2:2))
        ZOBS(IADO+NCMSID3)  = ICHAR(CLSID(JO)(3:3))
        ZOBS(IADO+NCMSID4)  = ICHAR(CLSID(JO)(4:4))
        ZOBS(IADO+NCMSID5)  = ICHAR(CLSID(JO)(5:5))
        ZOBS(IADO+NCMSID6)  = ICHAR(CLSID(JO)(6:6))
        ZOBS(IADO+NCMSID7)  = ICHAR(CLSID(JO)(7:7))
        ZOBS(IADO+NCMSID8)  = ICHAR(CLSID(JO)(8:8))
C
        ZOBS(IADO+NCMLAT)   = ZOBIN(IOAD+NCILAT) * RDERAD
        ZOBS(IADO+NCMLON)   = ZOBIN(IOAD+NCILON) * RDERAD
        ZOBS(IADO+NCMALT)   = ZOBIN(IOAD+NCIALT)
      ENDDO
C
C  donnees manquantes
C
      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        IF ( ZOBIN(IOAD+NCIALT).EQ.RABSI ) ZOBS(IADO+NCMALT) = RABSO
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 5.5 -  Saisie des valeurs complexes de la locomotive
C           ---------------------------------------------
C
 550  CONTINUE
C
C  caracteristiques de l'observation (NCMOCH)
C  ------------------------------------------
C
      DO JO=1,INBOBS
        IADO    = INADRO(JO)
        IOAD    = IADRO(JO)
        IOTP    = IOBIN(IOAD+NCIOTP)
        IOCH    = 0
        ICODMES = MOD( IOBIN(IOAD+NCIOCH) , 1000 )
        ITYPINS = MOD( IOBIN(IOAD+NCIOCH)/1000 , 100 )
        ITECINV = MOD( IOBIN(IOAD+NCIOCH)/100000 , 100 )
        IZONGEO = MOD( IOBIN(IOAD+NCIOCH)/10000000 , 10 )
        ITERMER = MOD( IOBIN(IOAD+NCIOCH)/100000000 , 10 )
C
        IBITPOS = 1
        IOCH    = KBITEC(IOCH,ICODMES,IBITPOS)
C
        IBITPOS = 11
C
        IF ( IOTP.EQ.NSYNOP .OR. IOTP.EQ.NSATOB .OR.
     S       IOTP.EQ.NDRIBU .OR. IOTP.EQ.NTEMP  .OR.
     S       IOTP.EQ.NPILOT .OR. IOTP.EQ.NSATEM      ) THEN
          IOCH    = KBITEC(IOCH,ITYPINS,IBITPOS)
        ELSE IF ( IOTP.EQ.NAIREP ) THEN
          ISYSNAV = MOD( ITYPINS , 10 )
          IPHVOL  = ITYPINS / 10
          IOCH    = KBITEC(IOCH,ISYSNAV,IBITPOS)
          IBITPOS = 16
          IOCH    = KBITEC(IOCH,IPHVOL,IBITPOS)
        ENDIF
C
        IBITPOS = 21
C
        IF ( IOTP.EQ.NSATOB ) THEN
          IOCH     = KBITEC(IOCH,ITECINV,IBITPOS)
        ELSE IF ( IOTP.EQ.NSATEM ) THEN
          INUACOUV = MOD( ITECINV , 10 )
          IOCH     = KBITEC(IOCH,INUACOUV,IBITPOS)
        ENDIF
C
        IBITPOS = 27
C
        IF ( IOTP.EQ.NSATEM ) THEN
          IOCH = KBITEC(IOCH,ITERMER,IBITPOS)
        ELSE
          IOCH = KBITEC(IOCH,IZONGEO,IBITPOS)
        ENDIF
C
        ZOBS(IADO+NCMOCH) = FLOAT(IOCH)
      ENDDO
C
C  codes qualite (NCMRFL)
C  ----------------------
C
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        IRFL   = 0
        ICQ(1) = MOD( IOBIN(IOAD+NCIRFL) , 10 )
        ICQ(2) = MOD( IOBIN(IOAD+NCIRFL)/10 , 10 )
        ICQ(3) = MOD( IOBIN(IOAD+NCIRFL)/100 , 10 )
        ICQ(4) = MOD( IOBIN(IOAD+NCIRFL)/1000 , 10 )
        ICQ(5) = MOD( IOBIN(IOAD+NCIRFL)/10000 , 10 )
C
        DO JCQ=1,5
          ID    = (JCQ-1)*6
          IZERO = 0
          IRFL  = KBITEC(IRFL,IZERO,ID+1)
          IRFL  = KBITEC(IRFL,IZERO,ID+2)
          IRFL  = KBITEC(IRFL,IZERO,ID+3)
          IRFL  = KBITEC(IRFL,ICQ(JCQ),ID+4)
          IRFL  = KBITEC(IRFL,IZERO,ID+6)
        ENDDO
C
        ZOBS(IADO+NCMRFL) = FLOAT(IRFL)
      ENDDO
C
C  code propre au site de production (NCMSTD)
C  ------------------------------------------
C
      DO JO=1,INBOBS
        IADO    = INADRO(JO)
        IOAD    = IADRO(JO)
        ISTD    = 0
        IAMEND  = MOD( IOBIN(IOAD+NCISTD) , 1000 )
        ITYPCOL = MOD( IOBIN(IOAD+NCISTD)/1000 , 1000 )
        ISTD    = KBITEC(ISTD,IAMEND,1)
        ISTD    = KBITEC(ISTD,ITYPCOL,5)
C
        ZOBS(IADO+NCMSTD) = FLOAT(ISTD)
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 5.6 -  Saisie de la partie optionnelle de la loco pour les TOVS
C           --------------------------------------------------------
C
 560  CONTINUE
C
      IF ( NLNOHTOV.GT.0 ) THEN
        DO JO=1,INBTOV
          IADO  = INADTOV(JO)
          IOAD  = IOADTOV(JO)
          IONLV = IOBIN(IOAD+NCINLV)
C
C  initialisation  partie optionnelle de la loco.
C
          ZOBS(IADO+NCMHLN)   = FLOAT(NCMFHL+NLNOHTOV)
          ZOBS(IADO+NCMIHLN)  = FLOAT(NLNFHI+NLNOHITOV)
          ZOBS(IADO+NCMOHILN) = FLOAT(NLNOHITOV)
          IFHLN = INT( ZOBS(IADO+NCMHFLN) )
          IADW  = IADO + IFHLN
          DO JW=1,NLNOHITOV
            ZOBS(IADW+JW) = FLOAT(NABSO)
          ENDDO
          DO JW=NLNOHITOV+1,NLNOHTOV
            ZOBS(IADW+JW) = RABSO
          ENDDO
          IOADW = IOAD + NCILET
          ZOBS(IADW+NCMSOE) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMCHU) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMDPT) = ZOBIN(IOADW+NCIVAR)
          ZOBS(IADW+NCMSLC) = FLOAT(IOBIN(IOADW+NCIFLG))
          IOADW = IOAD + NCILET + NCILBO
          ZOBS(IADW+NCMOZO) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMPP1) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMCLC) = ZOBIN(IOADW+NCIVAR)
          ZOBS(IADW+NCMLSQ) = FLOAT(IOBIN(IOADW+NCIFLG))
          IOADW = IOAD + NCILET + 2*NCILBO
          ZOBS(IADW+NCMHLS) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMSKT) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMPP2) = ZOBIN(IOADW+NCIVAR)
C
C  suppression des 3 premiers wagons d'information auxiliaire
C
          DO JW=4,IONLV
            IOADWB = IOAD + NCILET + (JW-4)*NCILBO
            IOADW  = IOADWB + 3*NCILBO
            IOBIN(IOADWB+NCIVNM) = IOBIN(IOADW+NCIVNM)
            ZOBIN(IOADWB+NCIPPP) = ZOBIN(IOADW+NCIPPP)
            ZOBIN(IOADWB+NCIPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBIN(IOADWB+NCIVAR) = ZOBIN(IOADW+NCIVAR)
            IOBIN(IOADWB+NCIFLG) = IOBIN(IOADW+NCIFLG)
          ENDDO
          IOBIN(IOAD+NCINLV) = IONLV - 3
        ENDDO
      ENDIF
C
C--------------------------------------------------------------------
C
C  - 5.7 -  Saisie des parametres "simples" des wagons
C           ------------------------------------------
C
 570  CONTINUE
C
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)
        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          INADWRDR = INADWRDI + NLNRBI
          ZOBS(INADW+NCMVNM)      = FLOAT(IOBIN(IOADW+NCIVNM))
          ZOBS(INADW+NCMVCO)      = FLOAT(NPRESVC)
          ZOBS(INADW+NCMDEV1)     = FLOAT(0)
          ZOBS(INADW+NCMDBLE)     = FLOAT(0)
          ZOBS(INADW+NCMESQN)     = FLOAT(NABSO)
          ZOBS(INADW+NCMRER)      = 0.
          ZOBS(INADW+NCMPER)      = 0.
          ZOBS(INADW+NCMPRL)      = ABS( ZOBIN(IOADW+NCIPPP) )
          ZOBS(INADW+NCMPPP)      = ZOBS(INADW+NCMPRL)
          ZOBS(INADWRDI+NCMRBVC)  = FLOAT(NPRESVC)
          ZOBS(INADWRDR+NCMRBPIO) = ZOBS(INADW+NCMPPP)
        ENDDO
      ENDDO
C
C  donnees manquantes
C
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)
        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          INADWRDR = INADWRDI + NLNRBI
          IF ( ZOBIN(IOADW+NCIPPP).EQ.RABSI ) THEN
            ZOBS(INADW+NCMPRL)      = RABSO
            ZOBS(INADW+NCMPPP)      = RABSO
            ZOBS(INADWRDI+NCMRBVC)  = FLOAT(NABSO)
            ZOBS(INADWRDR+NCMRBPIO) = RABSO
          ENDIF
        ENDDO
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 5.8 -  Saisie des parametres "complexes" des wagons
C           --------------------------------------------
C
 580  CONTINUE
C
C  ecart-type d'erreur d'obs. pour les TOVS
C  ----------------------------------------
C
      DO JO=1,INBOTP(NSATEM)
        IADO     = INADRO(IPROTP(NSATEM)+JO)
        IOAD     = IADRO(IPROTP(NSATEM)+JO)
        ICMLET   = INT(ZOBS(IADO+NCMHLN))
        ICMLBO   = INT(ZOBS(IADO+NCMBLN))
        ICODM    = MOD( IOBIN(IOAD+NCIOCH) , 1000 )
        INUACOUV = MOD( IOBIN(IOAD+NCIOCH)/100000 , 10 )
C
        IF ( ICODM.EQ.NSTOVS .OR. ICODM.EQ.NGTHR2 ) THEN
          IONLV = IOBIN(IOAD+NCINLV)
          DO JW=1,IONLV
            IOADW = IOAD + NCILET + (JW-1)*NCILBO
            INADW = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
            IF ( IOBIN(IOADW+NCIVNM).EQ.NVNUMB(50) ) THEN
              INOCAN = INT( ZOBIN(IOADW+NCIPPP) )
              ZOBS(INADW+NCMOER) = ZSTDORD(INUACOUV,INOCAN)
              ZOBS(INADW+NCMFOE) = ZOBS(INADW+NCMOER)
            ENDIF
          ENDDO
        ENDIF
C
      ENDDO
C
C  coordonnee verticale pour les TOVS
C  ----------------------------------
C
      DO JO=1,INBTOV
        IADO   = INADTOV(JO)
        IOAD   = IOADTOV(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)
        DO JW=1,IONLV
          IOADW = IOAD + NCILET + (JW-1)*NCILBO
          INADW = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          IF ( IOBIN(IOADW+NCIVNM).EQ.NVNUMB(50) )
     S       ZOBS(INADW+NCMVCO) = FLOAT(NTOVCVC)
        ENDDO
      ENDDO
C
C  coordonnee verticale pour les SCATT.
C  ------------------------------------
C
      DO JO=1,INBOTP(NSCATT)
        IADO   = INADRO(IPROTP(NSCATT)+JO)
        IOAD   = IADRO(IPROTP(NSCATT)+JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IOTP   = IOBIN(IOAD+NCIOTP)
        IONLV  = IOBIN(IOAD+NCINLV)
C
        DO JW=1,IONLV
          IOADW = IOAD + NCILET + (JW-1)*NCILBO
          INADW = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          ZOBS(INADW+NCMVCO) = FLOAT(NSCACVC)
        ENDDO
C
      ENDDO
C
C  codes qualite base de donnees (NCMRDFL)
C  ---------------------------------------
C
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)
C
        DO JW=1,IONLV
          IOADW  = IOAD + NCILET + (JW-1)*NCILBO
          INADW  = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          IRDFL  = 0
          IPCV   = 4
          IPPA   = 19
          IVCV   = 0
          IVPA   = 0
C
          IF ( IOBIN(IOADW+NCIFLG).NE.NABSI ) THEN
            IFLGCV = MOD( IOBIN(IOADW+NCIFLG) , 10 )
            IFLGPA = MOD( MOD( IOBIN(IOADW+NCIFLG)/10 , 10 ) , 5 )
            IVCV   = ICODFL(IFLGCV)
            IVPA   = ICODFL(IFLGPA)
          ENDIF
C
          IRDFL = KBITEC(IRDFL,IVCV,IPCV)
          IRDFL = KBITEC(IRDFL,IVPA,IPPA)
C
          ZOBS(INADW+NCMRDFL) = FLOAT(IRDFL)
        ENDDO
C
      ENDDO
C
C  codes liste noire (NCMFLG et NCMDSTA)
C  -------------------------------------
C
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IOTP   = IOBIN(IOAD+NCIOTP)
        IONLV  = IOBIN(IOAD+NCINLV)
        ICODM  = MOD( IOBIN(IOAD+NCIOCH) , 1000 )
        IPHV   = MOD( IOBIN(IOAD+NCIOCH)/10000 , 10 )
        CLBDM  = CLNMS(ICODM)
        LLOBLN = .FALSE.
        ISIDOR = 0
C
        DO J=1,200
          LLVNMLN(J) = .FALSE.
        ENDDO
C
C bornage geographique des SATOB et suppression de INDSAT
C
C                            positions   identifiants
C  satellites    Meteosat 7      0
C                Meteosat 5     63
C                Himawari      140
C                GOES 10       -135
C                GOES 7        -75
C
        IF ( IOTP.EQ.NSATOB ) THEN
          ITYPSB = MOD( IOBIN(IOAD+NCIOCH)/1000 , 100 )
          ZLAT   = ZOBIN(IOAD+NCILAT)
          ZLON   = ZOBIN(IOAD+NCILON)
C
          IF ( ITYPSB.EQ.63 .OR. ITYPSB.EQ.64 .OR.
     S         ITYPSB.EQ.69                        ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ELSE IF ( ZLAT.GT.50. .OR. ZLAT.LT.-50.
     S              .OR. ( CLSID(JO)(6:8).EQ.'052' .AND.
     S                     ( ZLON.LT.13. .OR. ZLON.GT.113.   ) )
     S              .OR. ( CLSID(JO)(6:8).EQ.'054' .AND.
     S                     ( ZLON.LT.-50. .OR. ZLON.GT.50.   ) )
     S              .OR. ( ITYPSB.EQ.60 .AND.
     S                     ( ZLON.LT.-180.                  .OR.
     S                       (ZLON.GT.-25..AND.ZLON.LT.175.).OR.
     S                       ZLON.GT.180.                    ) )
     S              .OR. ( ITYPSB.EQ.68 .AND.
     S                     ( ZLON.LT.-180.                  .OR.
     S                       (ZLON.GT.-170..AND.ZLON.LT.90.).OR.
     S                       ZLON.GT.180.                    ) )
     S            ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ENDIF
C
C suppression des SATEM issu du CMS Lannion
C
        ELSE IF ( IOTP.EQ.NSATEM ) THEN
C
          IF ( CLSID(JO)(6:6).EQ.'0' ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ENDIF
C
C suppression des humidites des AIREP
C
        ELSE IF ( CLBDM.EQ.'AIREP     ' ) THEN
          ISIDOR  = 1
          LLVNMLN( NVNUMB(5) ) = .TRUE.
C
C suppression des humidites des AMDAR et des ACAR ainsi que des
C temperatures et vents lors des phases ascendantes et descendantes
C
        ELSE IF ( CLBDM.EQ.'AMDAR     ' .OR.
     S            CLBDM.EQ.'ACAR      '      ) THEN
          ISIDOR  = 1
          LLVNMLN( NVNUMB(5) ) = .TRUE.
C
          IF ( IPHV.EQ.5 .OR. IPHV.EQ.6 .OR. IPHV.EQ.7 ) THEN
            LLVNMLN( NVNUMB(1) ) = .TRUE.
            LLVNMLN( NVNUMB(2) ) = .TRUE.
            LLVNMLN( NVNUMB(8) ) = .TRUE.
          ENDIF
C
          IF ( ICODM.EQ.NAMDAR                 .AND.
     S         IOBIN(IOAD+NCISTD)/1000000.EQ.2       ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ENDIF
C
C suppression des geopotentiels des TEMP DROP
C
        ELSE IF ( CLBDM.EQ.'TEMPDROP  ' ) THEN
          ISIDOR = 1
          LLVNMLN( NVNUMB(3) ) = .TRUE.
C
C autres messages si presence de liste noire
C
        ELSE IF ( LLLINO ) THEN
C
          IF ( INSTLN(IOTP).GT.0 ) THEN
            DO JST=1,INSTLN(IOTP)
              IF ( CLSID(JO).EQ.CLONE(IOTP,JST) .AND.
     S             CLBDM.EQ.CLTPMS(IOTP,JST)          ) THEN
                ISIDOR = 1
                LLVNMLN( ICODLN(IOTP,JST) ) = .TRUE.
                IF ( IOTP.EQ.NSYNOP ) THEN
                  IF ( ICODLN(IOTP,JST).EQ.NVNUMB(10) ) THEN
                    LLVNMLN( NVNUMB( 7) ) = .TRUE.
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ELSE IF ( ICODLN(IOTP,JST).EQ.NVNUMB(7) ) THEN
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ENDIF
                ELSE IF ( IOTP.EQ.NTEMP ) THEN
                  IF ( ICODLN(IOTP,JST).EQ.NVNUMB(3) ) THEN
                    LLVNMLN( NVNUMB( 5) ) = .TRUE.
                    LLVNMLN( NVNUMB( 8) ) = .TRUE.
                    LLVNMLN( NVNUMB( 9) ) = .TRUE.
                    LLVNMLN( NVNUMB(58) ) = .TRUE.
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ELSE IF ( ICODLN(IOTP,JST).EQ.NVNUMB(8) ) THEN
                    LLVNMLN( NVNUMB( 5) ) = .TRUE.
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ELSE IF ( ICODLN(IOTP,JST).EQ.NVNUMB(5) ) THEN
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ENDIF
                ENDIF
              ENDIF
            ENDDO
          ENDIF
C
        ENDIF
C
        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          INADWRDR = INADWRDI + NLNRBI
          IOVNM    = IOBIN(IOADW+NCIVNM)
          IFLGLN   = IOBIN(IOADW+NCIFLG) / 1000
          IOFLG    = 0
          IODSTA   = 0
C
          IF ( LLVNMLN(IOVNM) .OR. LLOBLN .OR. IFLGLN.EQ.1 ) THEN
            IOFLG  = KBITEC(IOFLG,1,20)
            IODSTA = KBITEC(IODSTA,1,4)
          ELSE
            IOFLG = KBITEC(IOFLG,1,17)
          ENDIF
C
          ZOBS(INADW+NCMFLG)  = FLOAT(IOFLG)
          ZOBS(INADW+NCMDSTA) = FLOAT(IODSTA)
C
C  conversion altitude en pression si necessaire
C  ---------------------------------------------
C
          IFLGP = 0
          IF ( IOBIN(IOADW+NCIFLG).NE.NABSI )
     S       IFLGP = MOD( IOBIN(IOADW+NCIFLG)/10 , 10 ) / 5
C
          IF ( IFLGP.GE.1 ) THEN
            ZOBS(INADWRDI+NCMRBVC) = FLOAT(NHEIGVC)
            ZALT = ZOBS(INADW+NCMPRL)
            IF ( IOTP.EQ.NPILOT ) ZALT = ZALT / RG
C
            IF ( ZALT.LE.RATMSZ(2) ) THEN
              INIV = 1
            ELSE IF ( ZALT.LE.RATMSZ(3) ) THEN
              INIV = 2
            ELSE IF ( ZALT.LE.RATMSZ(4) ) THEN
              INIV = 3
            ELSE IF ( ZALT.LE.RATMSZ(5) ) THEN
              INIV = 4
            ELSE IF ( ZALT.LE.RATMSZ(6) ) THEN
              INIV = 5
            ELSE IF ( ZALT.LE.RATMSZ(7) ) THEN
              INIV = 6
            ELSE IF ( ZALT.LE.RATMSZ(8) ) THEN
              INIV = 7
            ELSE IF ( ZALT.LE.RATMSZ(9) ) THEN
              INIV = 8
            ELSE
              INIV = 9
            ENDIF
C
            ZZDT = RDTDZ(INIV)
            ZZDZ = ZALT - RATMSZ(INIV)
C
            IF ( ZZDT.NE.0. ) THEN
              ZPRES = RATMSP(INIV) *
     S                (1.+ZZDT*ZZDZ/RATMST(INIV))**(-RG/RD/ZZDT)
            ELSE
              ZPRES = RATMSP(INIV)
     S                * EXP(-RG/RD/RATMST(INIV)*ZZDZ)
            ENDIF
C
            ZOBS(INADW+NCMPPP)      = ZPRES
            ZOBS(INADWRDR+NCMRBPIO) = ZOBS(INADW+NCMPPP)
          ENDIF
        ENDDO
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 5.9 -  Saisie des valeurs obervees ou mesurees
C           ---------------------------------------
C
 590  CONTINUE
C
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)
        INWS   = 0
C
        DO JW=1,IONLV
          IOADW = IOAD + NCILET + (JW-1)*NCILBO
          INADW = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          IOVNM = IOBIN(IOADW+NCIVNM)
C
C  Saisie d'un vent (conversion de DD et FF en u et v)
C
          IF ( IOVNM.EQ.NVNUMB( 1) .OR. IOVNM.EQ.NVNUMB(56) .OR.
     S         IOVNM.EQ.NVNUMB(62)      ) THEN
            ZOBS(INADW+NCMVAR) = - ZOBIN(IOADW+NCIPRL) *
     S                           SIN(ZOBIN(IOADW+NCIVAR)*RDERAD)
C
            INADWB   = INADW
            INADW    = INADW + ICMLBO
            INADWRDI = INADW + NCMFBL
            INADWRDR = INADWRDI + NLNRBI
            INWS     = INWS + 1
            IF ( IOVNM.EQ.NVNUMB(62) ) THEN
              ZOBS(INADW+NCMVNM)    = FLOAT(NVNUMB(61))
            ELSE
              ZOBS(INADW+NCMVNM)    = FLOAT(IOBIN(IOADW+NCIVNM)+1)
            ENDIF
            ZOBS(INADW+NCMVCO)    = ZOBS(INADWB+NCMVCO)
            ZOBS(INADW+NCMRDFL)   = ZOBS(INADWB+NCMRDFL)
            ZOBS(INADW+NCMFLG)    = ZOBS(INADWB+NCMFLG)
            ZOBS(INADW+NCMDSTA)   = ZOBS(INADWB+NCMDSTA)
            ZOBS(INADW+NCMDEV1)   = ZOBS(INADWB+NCMDEV1)
            ZOBS(INADW+NCMDBLE)   = ZOBS(INADWB+NCMDBLE)
            ZOBS(INADW+NCMESQN)   = ZOBS(INADWB+NCMESQN)
            ZOBS(INADW+NCMDBLE)   = ZOBS(INADWB+NCMDBLE)
            ZOBS(INADW+NCMPPP)    = ZOBS(INADWB+NCMPPP)
            ZOBS(INADW+NCMPRL)    = ZOBS(INADWB+NCMPRL)
            ZOBS(INADW+NCMVAR)    = - ZOBIN(IOADW+NCIPRL) *
     S                              COS(ZOBIN(IOADW+NCIVAR)*RDERAD)
            IFLGP = 0
            IF ( IOBIN(IOADW+NCIFLG).NE.NABSI )
     S         IFLGP = MOD( IOBIN(IOADW+NCIFLG)/10 , 10 ) / 5
            IF ( IFLGP.GE.1 ) THEN
               ZOBS(INADWRDI+NCMRBVC) = FLOAT(NHEIGVC)
            ELSE
               ZOBS(INADWRDI+NCMRBVC) = FLOAT(NPRESVC)
            ENDIF
            ZOBS(INADWRDR+NCMRBPIO) = ZOBS(INADW+NCMPPP)
C
C  Saisie d'un geopotentiel
C
          ELSE IF ( IOVNM.EQ.NVNUMB( 3) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
C
C  Saisie d'une humidite (passage de pourcents a l'intervalle 0,1)
C
          ELSE IF ( IOVNM.EQ.NVNUMB( 5) .OR. IOVNM.EQ.NVNUMB( 7) .OR.
     S              IOVNM.EQ.NVNUMB(58)      ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR) * 0.01
C
C  Saisie d'une humidite specifique
C
          ELSE IF ( IOVNM.EQ.NVNUMB(63) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
            ZOBS(INADW+NCMOER) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMFOE) = ZOBS(INADW+NCMOER)
C
C  Saisie de temperature
C
          ELSE IF ( IOVNM.EQ.NVNUMB( 8) .OR. IOVNM.EQ.NVNUMB( 9) .OR.
     S              IOVNM.EQ.NVNUMB(10) .OR. IOVNM.EQ.NVNUMB(11) .OR.
     S              IOVNM.EQ.NVNUMB(12) .OR. IOVNM.EQ.NVNUMB(50)) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
C
C  Saisie d'epaisseur de couche (pour les SATEM)
C
          ELSE IF ( IOVNM.EQ.NVNUMB(4) ) THEN
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
C
C  Saisie de temperature virtuelle (conversion en epaisseur)
C
          ELSE IF ( IOVNM.EQ.NVNUMB(67) ) THEN
            ZOBS(INADW+NCMVNM) = FLOAT(NVNUMB(4))
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = RCOEF * ZOBIN(IOADW+NCIVAR) *
     S         ALOG10(ZOBS(INADW+NCMPRL)/ZOBS(INADW+NCMPPP)) * RG
C
C  Saisie des precipitations (passage de mm en kg/m2/s)
C  (duree stockee dans NCMPRL)
C
          ELSE IF ( IOVNM.EQ.NVNUMB(34) ) THEN
            ZPLUIE = ZOBIN(IOADW+NCIVAR)
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZPLUIE / ZOBS(INADW+NCMPRL)
C
C  Saisie de la neige (passage de cm en m)
C
          ELSE IF ( IOVNM.EQ.NVNUMB(46) ) THEN
            IF ( ZOBIN(IOADW+NCIPRL).NE.RABSI )
     S         ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR) * 0.01
C
C  Saisie des contenus en eau precipitable
C
          ELSE IF ( IOVNM.EQ.NVNUMB(6) ) THEN
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
C
C  Saisie des nebulosites
C
          ELSE IF ( IOVNM.EQ.NVNUMB(45) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
C
C  Saisie de l'ozone
C
          ELSE IF ( IOVNM.EQ.NVNUMB(68) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
C
C  Autre parametre
C
          ELSE
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
            WRITE (NULOUT,591) IOBIN(IOAD+NCIOTP),JO,IOVNM
 591        FORMAT(' Type d''obs. : ',I2,'   obs. numero ',I5,
     S             '   code parametre : ',I3)
          ENDIF
C
        ENDDO
C
C  correction, si necessaire, du nombre de wagons
C
        INNLV = IONLV + INWS
        ZOBS(IADO+NCMNLV) = FLOAT(INNLV)
C
C  saisie de la longueur du train
C
        ZOBS(IADO+NCMRLN) = ICMLET + INNLV*ICMLBO
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 5.10 -  Ecart-type d'erreur d'obs.
C            --------------------------
C
      CALL BATOR_SIGMAO(ZOBS,IFIN,INBOBS,INADRO)
C
C--------------------------------------------------------------------
C
C  - 5.11 -  Initialisation de NCMONM et NCMESQN
C            -----------------------------------
C
      IPTO = 0
      IPTW = 0
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        INLV   = INT(ZOBS(IADO+NCMNLV))
        IPTO   = IPTO + 1
        ZOBS(IADO+NCMONM) = FLOAT(IPTO)
        DO JW=1,INLV
          IADW = IADO + ICMLET + (JW-1)*ICMLBO
          IPTW = IPTW + 1
          ZOBS(IADW+NCMESQN) = FLOAT(IPTW)
        ENDDO
      ENDDO
C
C--------------------------------------------------------------------
C
C  - 6 -  calcul de variables descriptives et impressions
C         -----------------------------------------------
C
 600  CONTINUE
C
      INCD1DR   = 0
      INCD1MR   = 0
      INCD1RM   = 0
      INCD1TO   = 0
      INCD1NSY  = 0
      INCD1NAI  = 0
      INCD1NSA  = 0
      INCD1NDB  = 0
      INCD1NTE  = 0
      INCD1NPI  = 0
      INCD1NSM  = 0
      INCD1NT   = 0
      INCD1NPA  = 0
      INCD1NSC  = 0
      INCD1NRR  = 0
      INCD1NSSM = 0
      INCD1AL   = 0
C
      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        IRLN = INT(ZOBS(IADO+NCMRLN))
        IOTP = INT(ZOBS(IADO+NCMOTP))
        ICDM = KBITLU(INT(ZOBS(IADO+NCMOCH)),1,10)
C
        INCD1DR = INCD1DR + 1
        INCD1AL = INCD1AL + IRLN
        INCD1RM = MAX0( IRLN , INCD1RM )
        INCD1TO = INCD1TO + 1
C
        IF ( IOTP.EQ.NSYNOP ) THEN
          INCD1NSY = INCD1NSY + 1
          IF ( ICDM.EQ.NSRSCD .OR. ICDM.EQ.NATSCD ) THEN
            INBSYNOP = INBSYNOP + 1
          ELSE IF ( ICDM.EQ.NSHSCD .OR. ICDM.EQ.NABSCD .OR.
     S              ICDM.EQ.NSHRED .OR. ICDM.EQ.NATSHS      ) THEN
            INBSHIP = INBSHIP + 1
          ELSE IF ( ICDM.EQ.NSYNOR ) THEN
            INBSYNOR = INBSYNOR + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NAIREP ) THEN
          INCD1NAI = INCD1NAI + 1
          IF ( ICDM.EQ.NAIRCD ) THEN
            INBAIREP = INBAIREP + 1
          ELSE IF ( ICDM.EQ.NAMDAR ) THEN
            INBAMDAR = INBAMDAR + 1
          ELSE IF ( ICDM.EQ.NACARS ) THEN
            INBACAR = INBACAR + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NSATOB ) THEn
          INCD1NSA = INCD1NSA + 1
          INBSATOB = INBSATOB + 1
        ELSE IF ( IOTP.EQ.NDRIBU ) THEN
          INCD1NDB = INCD1NDB + 1
          IF ( ICDM.EQ.NDRBCD ) THEN
            INBBUOY = INBBUOY + 1
          ELSE IF ( ICDM.EQ.NBATHY ) THEN
            INBBATHY = INBBATHY + 1
          ELSE IF ( ICDM.EQ.NTESAC ) THEN
            INBTESAC = INBTESAC + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NTEMP ) THEN
          INCD1NTE = INCD1NTE + 1
          IF ( ICDM.EQ.NLDTCD ) THEN
            INBTEMP = INBTEMP + 1
          ELSE IF ( ICDM.EQ.NSHTCD ) THEN
            INBTEMPSHIP = INBTEMPSHIP + 1
          ELSE IF ( ICDM.EQ.NMBTMP ) THEN
            INBTEMPMOBIL = INBTEMPMOBIL + 1
          ELSE IF ( ICDM.EQ.NTDROP ) THEN
            INBTEMPDROP = INBTEMPDROP + 1
          ELSE IF ( ICDM.EQ.NSIMTE ) THEN
            INBTEMPSIMUL = INBTEMPSIMUL + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NPILOT ) THEN
          INCD1NPI = INCD1NPI + 1
          IF ( ICDM.EQ.NLDPCD ) THEN
            INBPILOT = INBPILOT + 1
          ELSE IF ( ICDM.EQ.NSHPCD ) THEN
            INBPILOTSHIP = INBPILOTSHIP + 1
          ELSE IF ( ICDM.EQ.NWPPCD ) THEN
            INBPROFILEUR = INBPROFILEUR + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NSATEM ) THEN
          IF ( ICDM.EQ.NSTMCD ) THEN
            INCD1NSM = INCD1NSM + 1
            INBSATEM = INBSATEM + 1
          ELSE IF ( ICDM.EQ.NSTOVS .OR. ICDM.EQ.NGTHR2 ) THEN
            INCD1NT    = INCD1NT + 1
            INBTOVS120 = INBTOVS120 + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NPAOB ) THEN
          INCD1NPA = INCD1NPA + 1
        ELSE IF ( IOTP.EQ.NSCATT ) THEN
          INCD1NSC   = INCD1NSC + 1
          INBERS1UWI = INBERS1UWI + 1
        ELSE IF ( IOTP.EQ.NRAWRA ) THEN
          INCD1NRR = INCD1NRR + 1
        ENDIF
C
      ENDDO
C
C  impressions
C  -----------
C
      INOSAT = 0
      ILYAST = 0
      ILYATO = 0
      ILYAAU = 0
C
      DO JO=1,INBOTP(NSATEM)
        I1     = (ICHAR(CLSID(IPROTP(NSATEM)+JO)(6:6))-48)*100
        I2     = (ICHAR(CLSID(IPROTP(NSATEM)+JO)(7:7))-48)*10
        I3     = ICHAR(CLSID(IPROTP(NSATEM)+JO)(8:8))-48
        IINDIC = I1 + I2 + I3
        IADO   = IADRO(IPROTP(NSATEM)+JO)
        ICODM  = MOD( IOBIN(IADO+NCIOCH) , 1000 )
        ITRMR  = MOD( IOBIN(IADO+NCIOCH)/100000000 , 10 )
        IF ( ICODM.EQ.NSTMCD ) THEN
          IMT    = 1
          ILYAST = 1
        ELSE IF ( ICODM.EQ.NGTHR2 ) THEN
          IMT    = 2
          ILYATO = 1
        ELSE
          IMT    = 3
          ILYAAU = 1
        ENDIF
        ISIDOR = 0
C
        DO JST=1,JPXSAT
          IF ( IINDIC.EQ.ITYPSAT(JST) ) ISIDOR = JST
        ENDDO
C
        IF ( ISIDOR.NE.0 ) THEN
          INBSAT(ISIDOR)          = INBSAT(ISIDOR) + 1
          INTCV(ISIDOR,IMT,ITRMR) = INTCV(ISIDOR,IMT,ITRMR) + 1
        ELSE
          INOSAT = INOSAT + 1
          IF ( INOSAT.LE.JPXSAT ) THEN
            ITYPSAT(INOSAT)          = IINDIC
            INBSAT(INOSAT)           = INBSAT(INOSAT) + 1
            CLNOSAT(INOSAT,IMT)(1:1) = CLSID(IPROTP(NSATEM)+JO)(6:6)
            CLNOSAT(INOSAT,IMT)(2:2) = CLSID(IPROTP(NSATEM)+JO)(7:7)
            CLNOSAT(INOSAT,IMT)(3:3) = CLSID(IPROTP(NSATEM)+JO)(8:8)
            INTCV(INOSAT,IMT,ITRMR)  = INTCV(INOSAT,IMT,ITRMR) + 1
          ENDIF
        ENDIF
      ENDDO
C
      IF ( ILYAST.EQ.1 ) THEN
        WRITE (NULOUT,603)
        IMT  = 1
        INB0 = 0
        INB1 = 0
        INB2 = 0
        INB3 = 0
        DO JST=1,JPXSAT
          ITOT = INTCV(JST,IMT,0) + INTCV(JST,IMT,1) +
     S           INTCV(JST,IMT,2) + INTCV(JST,IMT,3)
          IF ( ITOT.GT.0 ) WRITE (NULOUT,606) CLNOSAT(JST,IMT),
     S       INTCV(JST,IMT,0),INTCV(JST,IMT,1),INTCV(JST,IMT,2),
     S       INTCV(JST,IMT,3),ITOT
          INB0 = INB0 + INTCV(JST,IMT,0)
          INB1 = INB1 + INTCV(JST,IMT,1)
          INB2 = INB2 + INTCV(JST,IMT,2)
          INB3 = INB3 + INTCV(JST,IMT,3)
        ENDDO
        WRITE (NULOUT,607) INB0,INB1,INB2,INB3,INB0+INB1+INB2+INB3
      ENDIF
      IF ( ILYATO.EQ.1 ) THEN
        WRITE (NULOUT,604)
        IMT  = 2
        INB0 = 0
        INB1 = 0
        INB2 = 0
        INB3 = 0
        DO JST=1,JPXSAT
          ITOT = INTCV(JST,IMT,0) + INTCV(JST,IMT,1) +
     S           INTCV(JST,IMT,2) + INTCV(JST,IMT,3)
          IF ( ITOT.GT.0 ) WRITE (NULOUT,606) CLNOSAT(JST,IMT),
     S       INTCV(JST,IMT,0),INTCV(JST,IMT,1),INTCV(JST,IMT,2),
     S       INTCV(JST,IMT,3),ITOT
          INB0 = INB0 + INTCV(JST,IMT,0)
          INB1 = INB1 + INTCV(JST,IMT,1)
          INB2 = INB2 + INTCV(JST,IMT,2)
          INB3 = INB3 + INTCV(JST,IMT,3)
        ENDDO
        WRITE (NULOUT,607) INB0,INB1,INB2,INB3,INB0+INB1+INB2+INB3
      ENDIF
      IF ( ILYAAU.EQ.1 ) THEN
        WRITE (NULOUT,605)
        IMT  = 3
        INB0 = 0
        INB1 = 0
        INB2 = 0
        INB3 = 0
        DO JST=1,JPXSAT
          ITOT = INTCV(JST,IMT,0) + INTCV(JST,IMT,1) +
     S           INTCV(JST,IMT,2) + INTCV(JST,IMT,3)
          IF ( ITOT.GT.0 ) WRITE (NULOUT,606) CLNOSAT(JST,IMT),
     S       INTCV(JST,IMT,0),INTCV(JST,IMT,1),INTCV(JST,IMT,2),
     S       INTCV(JST,IMT,3),ITOT
          INB0 = INB0 + INTCV(JST,IMT,0)
          INB1 = INB1 + INTCV(JST,IMT,1)
          INB2 = INB2 + INTCV(JST,IMT,2)
          INB3 = INB3 + INTCV(JST,IMT,3)
        ENDDO
        WRITE (NULOUT,607) INB0,INB1,INB2,INB3,INB0+INB1+INB2+INB3
      ENDIF
C
      INBOCOP = INBSYNOP      + INBSHIP       + INBSYNOR      +
     S          INBAIREP      + INBAMDAR      + INBACAR       +
     S          INBSATOB      + INBBUOY       + INBBATHY      +
     S          INBTESAC      + INBTEMP       + INBTEMPSHIP   +
     S          INBTEMPMOBIL  + INBPILOT      + INBPILOTSHIP  +
     S          INBPROFILEUR  + INBSATEM      + INBTOVS120    +
     S          INBERS1UWI
C
      IF ( INBSYNOP.GT.0      ) WRITE (CLNOEC( 1),'(I5)') INBSYNOP
      IF ( INBSHIP.GT.0       ) WRITE (CLNOEC( 2),'(I5)') INBSHIP
      IF ( INBSYNOR.GT.0      ) WRITE (CLNOEC( 3),'(I5)') INBSYNOR
      IF ( INBSYNOP+INBSHIP+INBSYNOR.GT.0 )
     S   WRITE (CLNOEC( 4),'(I5)') INBSYNOP + INBSHIP + INBSYNOR
      IF ( INBAIREP.GT.0      ) WRITE (CLNOEC( 5),'(I5)') INBAIREP
      IF ( INBAMDAR.GT.0      ) WRITE (CLNOEC( 6),'(I5)') INBAMDAR
      IF ( INBACAR.GT.0       ) WRITE (CLNOEC( 7),'(I5)') INBACAR
      IF ( INBAIREP+INBAMDAR+INBACAR.GT.0 )
     S   WRITE (CLNOEC( 8),'(I5)') INBAIREP + INBAMDAR + INBACAR
      IF ( INBSATOB.GT.0      ) WRITE (CLNOEC( 9),'(I5)') INBSATOB
      IF ( INBSATGEO.GT.0     ) WRITE (CLNOEC(10),'(I5)') INBSATGEO
      IF ( INBSATOB+INBSATGEO.GT.0 )
     S   WRITE (CLNOEC(11),'(I5)') INBSATOB + INBSATGEO
      IF ( INBBUOY.GT.0       ) WRITE (CLNOEC(12),'(I5)') INBBUOY
      IF ( INBBATHY.GT.0      ) WRITE (CLNOEC(13),'(I5)') INBBATHY
      IF ( INBTESAC.GT.0      ) WRITE (CLNOEC(14),'(I5)') INBTESAC
      IF ( INBBUOY+INBBATHY+INBTESAC.GT.0 )
     S   WRITE (CLNOEC(15),'(I5)') INBBUOY + INBBATHY + INBTESAC
      IF ( INBTEMP.GT.0       ) WRITE (CLNOEC(16),'(I5)') INBTEMP
      IF ( INBTEMPSHIP.GT.0   ) WRITE (CLNOEC(17),'(I5)') INBTEMPSHIP
      IF ( INBTEMPDROP.GT.0   ) WRITE (CLNOEC(18),'(I5)') INBTEMPDROP
      IF ( INBTEMPMOBIL.GT.0  ) WRITE (CLNOEC(19),'(I5)') INBTEMPMOBIL
      IF ( INBTEMP+INBTEMPSHIP+INBTEMPDROP+INBTEMPMOBIL.GT.0 )
     S   WRITE (CLNOEC(20),'(I5)') INBTEMP + INBTEMPSHIP +
     S                             INBTEMPSIMUL + INBTEMPDROP
      IF ( INBPILOT.GT.0      ) WRITE (CLNOEC(21),'(I5)') INBPILOT
      IF ( INBPILOTSHIP.GT.0  ) WRITE (CLNOEC(22),'(I5)') INBPILOTSHIP
C     IF ( INBPILOTMOBIL.GT.0 ) WRITE (CLNOEC(23),'(I5)') INBPILOTMOBIL
      IF ( INBPILOT+INBPILOTSHIP+INBPILOTMOBIL.GT.0 )
     S   WRITE (CLNOEC(24),'(I5)') INBPILOT+INBPILOTSHIP+INBPILOTMOBIL
      IF ( INBSATEM.GT.0      ) WRITE (CLNOEC(25),'(I5)') INBSATEM
      IF ( INBTOVS120.GT.0    ) WRITE (CLNOEC(26),'(I5)') INBTOVS120
      IF ( INBSATEM+INBTOVS120.GT.0 )
     S   WRITE (CLNOEC(27),'(I5)') INBSATEM + INBTOVS120
      IF ( INBERS1UWI.GT.0    ) WRITE (CLNOEC(28),'(I5)') INBERS1UWI
      IF ( INBERS1UWI.GT.0    ) CLNOEC(29) = CLNOEC(28)
C
      IF ( INBOCOP.GT.0       ) WRITE (CLNOEC(30),'(I5)') INBOCOP
C
      WRITE (NULOUT,601) (CLNOEC(J),J=1,30)
C
 601  FORMAT(/,5X,'Nombres de messages copies',50X,'total cat.',//,
     S       ' SYNOP      : ',A5,'  SHIP',8X,': ',A5,'  SYNOR      : ',
     S       A5,24X,A5,/,' AIREP      : ',A5,'  AMDAR       : ',A5,
     S       '  ACAR       : ',A5,24X,A5,/,' SATOB      : ',A5,'  SAT',
     S       'GEO      : ',A5,44X,A5,/,' BUOY',7X,': ',A5,'  BATHY   ',
     S       '    : ',A5,'  TESAC      : ',A5,24X,A5,/,' TEMP       : ',
     S       A5,'  TEMPSHIP    : ',A5,'  TEMPDROP   : ',A5,'  TEMPMOB',
     S       'IL  : ',A5,4X,A5,/,' PILOT      : ',A5,'  PILOTSHIP   : ',
     S       A5,'  PILOTMOBIL : ',A5,24X,A5,/,' SATEM      : ',A5,'  T',
     S       'OVS120     : ',A5,44X,A5,/,' ERS1UWI    : ',A5,,65X,A5,//,
     S       ' nombre total d''observations copiees  : ',A5,//)
C
 603  FORMAT(/,'  observations SATEM de la categorie NSATEM ',/,1X,
     S       70('-'),//,4X,'indicatif',14X,'indicateur terre/mer',/,4X,
     S       'satellite        terre      mer       cote   non defini',
     S       '    total',/)
 604  FORMAT(/,'  observations TOVS de la categorie NSATEM ',/,1X,
     S       70('-'),//,4X,'indicatif',14X,'indicateur terre/mer',/,4X,
     S       'satellite        terre      mer       cote   non defini',
     S       '    total',/)
 605  FORMAT(/,'  autres observations de la categorie NSATEM ',/,1X,
     S       70('-'),//,4X,'indicatif',14X,'indicateur terre/mer',/,4X,
     S       'satellite        terre      mer       cote   non defini',
     S       '    total',/)
 606  FORMAT(7X,A3,5X,4I10,I12)
 607  FORMAT(/,15X,4I10,I12,//)
C
C--------------------------------------------------------------------
C
C  - 7 -  Ecriture du fichier d'observations final
C         ----------------------------------------
C
 700  CONTINUE
C
C--------------------------------------------------------------------
C
C  - 7.1 -  ouverture du fichier d'obs. sortie
C           ----------------------------------
C
 710  CONTINUE
C
      IUNIT = NULOBO
      CALL CMA_OPEN(IUNIT,'OBSARP','W',INFO,4,IRET)
C
      IF ( IRET.NE.0 ) THEN
        WRITE (NULOUT,711) IRET
 711    FORMAT(//,' Ouverture du nouveau fichier d''obs. impossi',
     S         'ble.    Code reponse : ',I13,//)
        CALL BATOR_ERREUR('CMA_OPEN       ')
      ENDIF
C
C--------------------------------------------------------------------
C
C  - 7.2 -  initialisation des articles d'informations generales
C           ----------------------------------------------------
C
 720  CONTINUE
C
      ILADATE = 0
      ILHEURE = 0
C
      CALL DATE_AND_TIME(CLADAT,CLHEUR)
      READ (CLADAT(1:8),'(I8)') ILADATE
      READ (CLHEUR(1:6),'(I6)') ILHEURE
C
      ZDDR1(NCD1LN)   = FLOAT(NLENCD1)
      ZDDR1(NCD1IS)   = FLOAT(2)
      ZDDR1(NCD1TF)   = FLOAT(NREALSC)
      ZDDR1(NCD1TS)   = FLOAT(NCHARSC)
      ZDDR1(NCD1IL)   = FLOAT(NLEND1I)
      ZDDR1(NCD1LFS)  = FLOAT(NLEND1R)
      ZDDR1(NCD1LSS)  = FLOAT(NLEND1C)
      ZDDR1(NCD1NL)   = FLOAT(NLENCD2)
      ZDDR1(NCD1CT)   = FLOAT(ILHEURE)
      ZDDR1(NCD1CD)   = FLOAT(ILADATE)
      ZDDR1(NCD1OT)   = FLOAT(IHEURE)
      ZDDR1(NCD1OD)   = FLOAT(NDATE)
      ZDDR1(NCD1NS)   = FLOAT(60)
      ZDDR1(NCD1OP)   = FLOAT(359)
      ZDDR1(NCD1NPU)  = FLOAT(NRESUPD)
      ZDDR1(NCD1NUP)  = FLOAT(-1)
      ZDDR1(NCD1AD)   = FLOAT(NODEPT)
      ZDDR1(NCD1ND)   = FLOAT(2)
      ZDDR1(NCD1DR)   = FLOAT(INCD1DR)
      ZDDR1(NCD1LD)   = FLOAT(MAX0( NLENCD1 , NLENCD2 ))
      ZDDR1(NCD1MR)   = FLOAT(INCD1RM)
      ZDDR1(NCD1RM)   = FLOAT(INCD1RM)
      ZDDR1(NCD1NF)   = FLOAT(1)
      ZDDR1(NCD1SQ)   = FLOAT(1)
      ZDDR1(NCD1TM)   = FLOAT(1)
      ZDDR1(NCD1MOT)  = FLOAT(JPNOTP)
      ZDDR1(NCD1TO)   = FLOAT(INCD1TO)
      ZDDR1(NCD1NSY)  = FLOAT(INCD1NSY)
      ZDDR1(NCD1NAI)  = FLOAT(INCD1NAI)
      ZDDR1(NCD1NSA)  = FLOAT(INCD1NSA)
      ZDDR1(NCD1NDB)  = FLOAT(INCD1NDB)
      ZDDR1(NCD1NTE)  = FLOAT(INCD1NTE)
      ZDDR1(NCD1NPI)  = FLOAT(INCD1NPI)
      ZDDR1(NCD1NSM)  = FLOAT(INCD1NSM)
      ZDDR1(NCD1NT)   = FLOAT(INCD1NT)
      ZDDR1(NCD1NPA)  = FLOAT(INCD1NPA)
      ZDDR1(NCD1NSC)  = FLOAT(INCD1NSC)
      ZDDR1(NCD1NRR)  = FLOAT(INCD1NRR)
      ZDDR1(NCD1NSSM) = FLOAT(INCD1NSSM)
      ZDDR1(NCD1AL)   = FLOAT(INCD1AL)
      ZDDR1(NCD1TVA)  = FLOAT(4)
      ZDDR1(NCD1NC)   = FLOAT(NCMLET)
      ZDDR1(NCD1BLB)  = FLOAT(NCMLBO)
      ZDDR1(NCD11DL)  = NO1DVLV
      ZDDR1(NCD11DV)  = NO1DVVA
      ZDDR1(NCD11DS)  = NO1DVSLV
      ZDDR1(NCD1NBS)  = 1
      ZDDR1(NCD11BSD) = ZDDR1(NCD1OD)
      ZDDR1(NCD11BST) = ZDDR1(NCD1OT)
C
      ZDDR1(NLEND1I+NLEND1R+NCD1PV1) = ICHAR('O')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV2) = ICHAR('C')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV3) = ICHAR('A')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV4) = ICHAR('T')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV5) = ICHAR('A')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV6) = ICHAR('R')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV7) = ICHAR('0')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV8) = ICHAR('1')
C
      ZDDR2(NCD2LN)   = FLOAT(NLENCD2)
      ZDDR2(NCD2NI)   = FLOAT(2)
      ZDDR2(NCD2T1)   = FLOAT(NREALSC)
      ZDDR2(NCD2T2)   = FLOAT(NCHARSC)
      ZDDR2(NCD2IL)   = FLOAT(NLEND2I)
      ZDDR2(NCD2LFS)  = FLOAT(NLEND2R)
      ZDDR2(NCD2LSS)  = FLOAT(NLEND2C)
      ZDDR2(NCD2LND)  = FLOAT(0)
      ZDDR2(NCD2TL)   = FLOAT(7)
      ZDDR2(NCD2TY)   = FLOAT(7)
      ZDDR2(NCD2TM)   = FLOAT(7)
C
      IF ( INBSAT(1).NE.0 ) THEN
        ZDDR2(NCD2SAI1) = FLOAT(ITYPSAT(1))
        ZDDR2(NCD2SAT1) = FLOAT(INBSAT(1))
      ELSE
        ZDDR2(NCD2SAT1) = FLOAT(0)
      ENDIF
C
      IF ( INBSAT(2).NE.0 ) THEN
        ZDDR2(NCD2SAI2) = FLOAT(ITYPSAT(2))
        ZDDR2(NCD2SAT2) = FLOAT(INBSAT(2))
      ELSE
        ZDDR2(NCD2SAT2) = FLOAT(0)
      ENDIF
C
      IF ( INBSAT(3).NE.0 ) THEN
        ZDDR2(NCD2SAI3) = FLOAT(ITYPSAT(3))
        ZDDR2(NCD2SAT3) = FLOAT(INBSAT(3))
      ELSE
        ZDDR2(NCD2SAT3) = FLOAT(0)
      ENDIF
C
      IF ( INBSAT(4).NE.0 ) THEN
        ZDDR2(NCD2SAI4) = FLOAT(ITYPSAT(4))
        ZDDR2(NCD2SAT4) = FLOAT(INBSAT(4))
      ELSE
        ZDDR2(NCD2SAT4) = FLOAT(0)
      ENDIF
C
      IF ( INBSAT(5).NE.0 ) THEN
        ZDDR2(NCD2SAI5) = FLOAT(ITYPSAT(5))
        ZDDR2(NCD2SAT5) = FLOAT(INBSAT(5))
      ELSE
        ZDDR2(NCD2SAT5) = FLOAT(0)
      ENDIF
C
      IF ( INBSAT(6).NE.0 ) THEN
        ZDDR2(NCD2SAI6) = FLOAT(ITYPSAT(6))
        ZDDR2(NCD2SAT6) = FLOAT(INBSAT(6))
      ELSE
        ZDDR2(NCD2SAT6) = FLOAT(0)
      ENDIF
C
C--------------------------------------------------------------------
C
C  - 7.3 -  ecriture des articles d'informations generales
C           ----------------------------------------------
C
 730  CONTINUE
C
      DO J=1,NLENCD1
        ZDDRS(J) = ZDDR1(J)
      ENDDO
C
      DO J=1,NLENCD2
        ZDDRS(NLENCD1+J) = ZDDR2(J)
      ENDDO
C
      IWHAT   = 0
      ILNDDRS = NLENCD1 + NLENCD2
      CALL CMA_WRITE(IUNIT,ZDDRS,ILNDDRS,IWHAT,IRET)
C
      IF ( IRET.NE.ILNDDRS ) THEN
        WRITE (NULOUT,731) ILNDDRS,IRET
        CALL BATOR_ERREUR('CMA_WRITE  DDRs')
      ENDIF
C
 731  FORMAT(//,' Probleme lors de l''ecriture du 1er article d''inf',
     S       'ormations generales ',//,'   longueur du DDR = ',I8,/,
     S       '   mots ecrits       = ',I8,//)
C
C--------------------------------------------------------------------
C
C  - 7.4 -  ecriture des articles de donnees
C           --------------------------------
C
 740  CONTINUE
C
      IWHAT  = -1
      ILONAO = INCD1AL
C
      CALL CMA_WRITE(IUNIT,ZOBS,ILONAO,IWHAT,IRET)
C
      IF ( IRET.LT.0 ) THEN
        WRITE (NULOUT,741)
 741    FORMAT(//,' Probleme lors de l''ecriture des articles d''ob',
     S         'servations ',//)
        CALL BATOR_ERREUR('CMA_WRITE  obs.')
      ENDIF
C
C--------------------------------------------------------------------
C
C  - 7.5 -  fermeture du fichier d'obs. cree
C           --------------------------------
C
 750  CONTINUE
C
      CALL CMA_CLOSE(IUNIT,IRET)
C
      IF ( IRET.NE.0 ) THEN
        WRITE (NULOUT,751) IRET
 751    FORMAT(//,' Fermeture du nouveau fichier d''obs. impossi',
     S          'ble.    Code reponse : ',I13,//)
        CALL BATOR_ERREUR('CMA_CLOSE      ')
      ENDIF
C
C--------------------------------------------------------------------
C
      RETURN
      END
C 1 "bator_tri.f"
      SUBROUTINE BATOR_TRI(KMODE,KSTACK,KTAB,KINDEX,KNBELT)
C
      INTEGER KMODE,KNBELT,KSTACK(KNBELT),KTAB(KNBELT),KINDEX(KNBELT)
      INTEGER I,INDEXT,IR,ITEMP,IJ,IK,IL,ISTACK,IA
C
      PARAMETER ( JPMX = 100 )
C
      DO J=1,KNBELT
        KINDEX(J) = J
      ENDDO
      ISTACK = 0
      IL     = 1
      IR     = KNBELT
      I      = 0
C
 1    IF ( IR-IL.LT.JPMX ) THEN
        DO J=IL+1,IR
          INDEXT = KINDEX(J)
          IA     = KTAB(INDEXT)
          DO JJ=J-1,1,-1
            IF ( KTAB(KINDEX(JJ)).LE.IA ) GOTO 2
            KINDEX(JJ+1) = KINDEX(JJ)
          ENDDO
          JJ = 0
 2        KINDEX(JJ+1) = INDEXT
        ENDDO
        IF ( ISTACK.EQ.0 ) RETURN
        IR     = KSTACK(ISTACK)
        IL     = KSTACK(ISTACK-1)
        ISTACK = ISTACK - 2
      ELSE
        IK           = (IL+IR) / 2
        ITEMP        = KINDEX(IK)
        KINDEX(IK)   = KINDEX(IL+1)
        KINDEX(IL+1) = ITEMP
        IF ( KTAB(KINDEX(IL+1)).GT.KTAB(KINDEX(IR)) ) THEN
          ITEMP        = KINDEX(IL+1)
          KINDEX(IL+1) = KINDEX(IR)
          KINDEX(IR)   = ITEMP
        ENDIF
        IF ( KTAB(KINDEX(IL)).GT.KTAB(KINDEX(IR)) ) THEN
          ITEMP        = KINDEX(IL)
          KINDEX(IL)   = KINDEX(IR)
          KINDEX(IR)   = ITEMP
        ENDIF
        IF ( KTAB(KINDEX(IL+1)).GT.KTAB(KINDEX(IL)) ) THEN
          ITEMP        = KINDEX(IL+1)
          KINDEX(IL+1) = KINDEX(IL)
          KINDEX(IL)   = ITEMP
        ENDIF
        I      = IL+1
        IJ     = IR
        INDEXT = KINDEX(IL)
        IA     = KTAB(INDEXT)
 3      CONTINUE
        I = I + 1
        IF ( KTAB(KINDEX(I)).LT.IA) GOTO 3
 4      CONTINUE
        IJ = IJ - 1
        IF ( KTAB(KINDEX(IJ)).GT.IA ) GOTO 4
        IF ( IJ.LT.I ) GOTO 5
        ITEMP      = KINDEX(I)
        KINDEX(I)  = KINDEX(IJ)
        KINDEX(IJ) = ITEMP
        GOTO 3
 5      KINDEX(IL) = KINDEX(IJ)
        KINDEX(IJ) = INDEXT
        ISTACK     = ISTACK + 2
        IF ( IR-I+1.GE.IJ-IL ) THEN
          KSTACK(ISTACK)   = IR
          KSTACK(ISTACK-1) = I
          IR = IJ - 1
        ELSE
          KSTACK(ISTACK)   = IJ - 1
          KSTACK(ISTACK-1) = IL
          IL = I
        ENDIF
      ENDIF
      GOTO 1
C
      END




C 1 "jmp_dks.f"
	! --------------------------------------------------------------
	!
	! Conseils a l'utilisateur:
	!
	! 1. VOUS COMPILEZ LES ENTIERS EN 32 BITS:
	! Utilisez alors les routines
	!	- ecartds: Ecart en secondes entre deux dates
	!	- ecartdj: Ecart en jours entre deux dates
	!	- dapluss: Date dans n secondes
	!	- daplusj: Date dans n jours
	!	- qqmmaa: Conversion d'un entier type AAAAQQMM vers une date en clair
	!	- ijoursem: Jour de la semaine de la date d'entree.
	! Ces routines sont compatibles avec des entiers 32 bits.
	! En effet elles appelent les routines citees ci-dessous, mais avec
	! les parametres subsequents assurant que seuls des entiers
	! representables en 32 bits y soient utilises.
	!
	! 2. VOUS COMPILEZ LES ENTIERS EN 64 BITS:
	! Vous pouvez alors utiliser toutes les routines ci-dessus
	! plus les suivantes, qui traitent des formats de dates
	! en entree/sortie en JOURS, HEURES, MINUTES ou SECONDES:
	!	- ecartd: Ecart entre deux dates
	!	- gregod: Conversion Date > Ecart par rapport a une date fixe
	!	- gregoi: Conversion Ecart par rapport a une date fixe > Date
	!	- daplus: Quelle sera la date dans n jours (ou heures, etc...)?
	!
	! --------------------------------------------------------------
	subroutine ecartds(cd1,cd2,kec)
	! --------------------------------------------------------------
	! **** *ecartds* Ecart en secondes entre deux dates.
	! --------------------------------------------------------------
	! Sujet:
	! Arguments explicites:
	! Arguments implicites:
	! Methode:
	! Externes:
	! Auteur:   97-11, J.M. Piriou.
	! Modifications:
	! --------------------------------------------------------------
	! En entree:
	! cd1 date de depart au format 'AAAAMMQQHHNNSS'.
	! cd2 date d'arrivee au format 'AAAAMMQQHHNNSS'.
	! En sortie:
	! kec: nombre de secondes entre les deux dates.
	! --------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! Cette routine est utilisable avec des entiers 32 bits,
	! si l'ecart entre les deux dates est inferieur a 2**31 secondes,
	! soit 68 ans!...
	!
	! Au-dela de cette duree, les entiers doivent etre 64 bits.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	character*(*) cd1,cd2
	!
	!-------------------------------------------------
	! On lit les dates sur des entiers.
	!-------------------------------------------------
	!
	read(cd1,fmt='(i8,3i2)') iamq1,ih1,im1,is1
	read(cd2,fmt='(i8,3i2)') iamq2,ih2,im2,is2
	!
	!-------------------------------------------------
	! Ecart entre les deux dates au jour pres.
	!-------------------------------------------------
	!
	call ecartd(iamq1,iamq2,1,kecq)
	!
	!-------------------------------------------------
	! Ecart en secondes.
	!-------------------------------------------------
	!
	kec=kecq*86400+(ih2-ih1)*3600+(im2-im1)*60+is2-is1
	end
	subroutine ecartdj(k1,k2,kec)
	! --------------------------------------------------------------
	! **** *ecartdj* Ecart en jours entre deux dates.
	! --------------------------------------------------------------
	! Sujet:
	! Arguments explicites:
	! Arguments implicites:
	! Methode:
	! Externes:
	! Auteur:   97-11, J.M. Piriou.
	! Modifications:
	! --------------------------------------------------------------
	! En entree:
	! k1 date de depart au format AAAAMMQQ.
	! k2 date d'arrivee au format AAAAMMQQ.
	! En sortie:
	! kec: nombre de jours entre les deux dates.
	! --------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! Cette routine est utilisable avec des entiers 32 bits,
	! si l'ecart entre les deux dates est inferieur a 2**31 jours,
	! soit 5879489 ans!...
	!
	! Au-dela de cette duree, les entiers doivent etre 64 bits.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	!
	!-------------------------------------------------
	! Ecart entre les deux dates au jour pres.
	!-------------------------------------------------
	!
	call ecartd(k1,k2,1,kec)
	end
	subroutine dapluss(cd1,kec,cd2)
	! --------------------------------------------------------------
	! **** *dapluss* Date dans n secondes.
	! --------------------------------------------------------------
	! Sujet:
	! Arguments explicites:
	! Arguments implicites:
	! Methode:
	! Externes:
	! Auteur:   97-11, J.M. Piriou.
	! Modifications:
	! --------------------------------------------------------------
	! En entree:
	! cd1 date de depart au format 'AAAAMMQQHHNNSS'.
	! kec nombre de secondes ecoulees.
	! En sortie:
	! cd2 date d'arrivee au format 'AAAAMMQQHHNNSS'.
	! --------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! Cette routine est utilisable avec des entiers 32 bits,
	! si l'ecart entre les deux dates est inferieur a 2**31 secondes,
	! soit 68 ans!...
	!
	! Au-dela de cette duree, les entiers doivent etre 64 bits.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	character*(*) cd1,cd2
	!
	!-------------------------------------------------
	! On lit les dates sur des entiers.
	!-------------------------------------------------
	!
	read(cd1,fmt='(i8,3i2)') iamq1,ih1,im1,is1
	!
	!-------------------------------------------------
	! Calculs d'ecarts et de leur partition
	! en multiples de 86400 et sous-multiples.
	!-------------------------------------------------
	!
	isec=ih1*3600+im1*60+is1 ! nombre de secondes ecoulees depuis cd1 0h.
	idelta=kec+isec ! nombre de secondes entre cd1 0h et cd2.
	ireste=ivmod(idelta,86400) ! nombre de secondes entre cd2 0h et cd2.
	iecjours=(idelta-ireste)/86400 ! nombre de jours entre cd1 0h et cd2 0h.
	!
	!-------------------------------------------------
	! Date d'arrivee au jour pres.
	!-------------------------------------------------
	!
	call daplus(iamq1,1,iecjours,iamq2)
	!
	!-------------------------------------------------
	! Date finale a la seconde pres.
	!-------------------------------------------------
	!
	ih2=ireste/3600
	ireste=ireste-3600*ih2
	im2=ireste/60
	ireste=ireste-60*im2
	is2=ireste
	write(cd2,fmt='(i8,3i2.2)') iamq2,ih2,im2,is2
	end
	subroutine daplusj(k1,kec,k2)
	! --------------------------------------------------------------
	! **** *daplusj* Date dans n jours.
	! --------------------------------------------------------------
	! Sujet:
	! Arguments explicites:
	! Arguments implicites:
	! Methode:
	! Externes:
	! Auteur:   97-11, J.M. Piriou.
	! Modifications:
	! --------------------------------------------------------------
	! En entree:
	! k1 date de depart au format AAAAMMQQ.
	! kec nombre de secondes ecoulees.
	! En sortie:
	! k2 date d'arrivee au format AAAAMMQQ.
	! --------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! PRECISION:
	! Cette routine est utilisable avec des entiers 32 bits ou 64 bits.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	!
	!-------------------------------------------------
	! Date d'arrivee au jour pres.
	!-------------------------------------------------
	!
	call daplus(k1,1,kec,k2)
	end
	subroutine qqmmaa(kdatd,cdresd)
	! --------------------------------------------------------------------------
	! **** *QQMMAA *  - Conversion d'un entier type AAAAQQMM vers une date en clair.
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 92-05-27, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	character*(*) cdresd
	character*03 cljour
	iqq=mod(kdatd,100)
	iloc=kdatd/100
	imm=mod(iloc,100)
	ian=iloc/100
	call gregod(kdatd,1,igre)
	igre=mod(igre,7)
	if(igre.eq.0) then
		cljour='Lun'
	elseif(igre.eq.1) then
		cljour='Mar'
	elseif(igre.eq.2) then
		cljour='Mer'
	elseif(igre.eq.3) then
		cljour='Jeu'
	elseif(igre.eq.4) then
		cljour='Ven'
	elseif(igre.eq.5) then
		cljour='Sam'
	elseif(igre.eq.6) then
		cljour='Dim'
	endif
	write(cdresd,fmt='(a3,a1,i2,a1,i2.2,a1,i4.4)')
     *cljour,' ',iqq,'.',imm,'.',ian
	end
	subroutine ecartd(kdat1,kdat2,kopt,kgre)
	! --------------------------------------------------------------------------
	! **** *ECART* Ecart entre deux dates.
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 97-01-09, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	! En entree: kopt option de precision sur les dates:
	! 1 : au jour pres
	! 2 : a l'heure pres
	! 3 : a la minute pres
	! 4 : a la seconde pres
	! - si kopt=1 : kdat au format AAAAMMQQ
	! - si kopt=2 : kdat au format AAAAMMQQHH
	! - si kopt=3 : kdat au format AAAAMMQQHHMM
	! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
	! kdat1 et kdat2 dates au format ci-dessus.
	! En sortie:
	! - si kopt=1 : kgre nombre de jours    entre kdat1 et kdat2
	! - si kopt=2 : kgre nombre d'heures    entre kdat1 et kdat2
	! - si kopt=3 : kgre nombre de minutes  entre kdat1 et kdat2
	! - si kopt=4 : kgre nombre de secondes entre kdat1 et kdat2
	! --------------------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! 1. Vous compilez les entiers sur 32 bits:
	!    Vous devez alors vous limiter a kopt <= 2.
	!    L'ecart entre les deux dates doit etre inferieur a
	!       - 2**31 heures si kopt=2
	!       - 2**31 jours si kopt=1
	! 2. Vous compilez les entiers sur 64 bits:
	!    Vous pouvez utiliser toutes les valeurs de kopt.
	!    L'ecart entre les deux dates doit etre inferieur a
	!       - 2**63 secondes si kopt=4
	!       - 2**63 minutes si kopt=3
	!       - 2**63 heures si kopt=2
	!       - 2**63 jours si kopt=1
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	call gregod(kdat1,kopt,igre1)
	call gregod(kdat2,kopt,igre2)
	kgre=igre2-igre1
	end
	subroutine gregod(kdat,kopt,kgre)
	! --------------------------------------------------------------------------
	! **** *GREGOD *  - Conversion Date > Ecart par rapport a une date fixe.
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 92-05-27, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	! En entree: kopt option de precision sur les dates:
	! 1 : au jour pres
	! 2 : a l'heure pres
	! 3 : a la minute pres
	! 4 : a la seconde pres
	! - si kopt=1 : kdat au format AAAAMMQQ
	! - si kopt=2 : kdat au format AAAAMMQQHH
	! - si kopt=3 : kdat au format AAAAMMQQHHMM
	! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
	! En sortie:
	! - si kopt=1 : kgre nombre de jours    entre 19000101       et kdat
	! - si kopt=2 : kgre nombre d'heures    entre 1900010100     et kdat
	! - si kopt=3 : kgre nombre de minutes  entre 190001010000   et kdat
	! - si kopt=4 : kgre nombre de secondes entre 19000101000000 et kdat
	! --------------------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! 1. Vous compilez les entiers sur 32 bits:
	!    Vous devez alors vous limiter a kopt <= 2.
	! 2. Vous compilez les entiers sur 64 bits:
	!    Vous pouvez utiliser toutes les valeurs de kopt.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	integer idebm(12)
	data idebm/0,31,59,90,120,151,181,212,243,273,304,334/
	!
	! --------------------------------------------------------------------------
	! **      1. Calcul du nb de jours separant ki2 du 1er janv 1900
	!
	! *       1.1 Extraction des quantieme, mois et annee
	if(kopt.eq.1) then
		! Date de type AAAAMMQQ
		iconv=1
		ifrjour=0
		ii=kdat
	elseif(kopt.eq.2) then
		! Date de type AAAAMMQQHH
		iconv=24
		ifrjour=mod(kdat,100)
		ii=kdat/100
	elseif(kopt.eq.3) then
		! Date de type AAAAMMQQHHMM
		iconv=1440
		ifrjour=mod(kdat,100)
		ii=kdat/100
		ifrjour=ifrjour+mod(ii,100)*60
		ii=ii/100
	elseif(kopt.eq.4) then
		! Date de type AAAAMMQQHHMMSS
		iconv=86400
		ifrjour=mod(kdat,100)
		ii=kdat/100
		ifrjour=ifrjour+mod(ii,100)*60
		ii=ii/100
		ifrjour=ifrjour+mod(ii,100)*3600
		ii=ii/100
	else
		! Cas d'entree erronee de l'utilisateur.
		print*,'GREGODR/ERREUR: argument kopt errone!...'
		print*,' '
		stop
	endif
	iqq=ii-(ii/100)*100
	in=(ii-iqq)/100
	imm=in-(in/100)*100
	iaaaa=(in-imm)/100
	! *       1.2 L'annee est-elle bissextile?
	! Une annee est bissextile ssi elle est
	! (mult de 4 et non mult de 100) ou (mult de 400)
	iaaaa=iaaaa
	ia400=400*(iaaaa/400)
	ia100=100*(iaaaa/100)
	ia4=4*(iaaaa/4)
	if((iaaaa.eq.ia400).or.((iaaaa.eq.ia4).and.(iaaaa.ne.ia100)))
     *then
		ibissext=1
	else
		ibissext=0
	endif
	if ((ibissext.eq.1).and.(imm.gt.2)) then
		ijourp=1
	else
		ijourp=0
	endif
	! *       1.3 Nombre de jours ecoules depuis le 1er janv
	if(imm.gt.12) then
		print*,'GREGODR/ERREUR: mois errone.'
		stop
	endif
	in2=idebm(imm)+ijourp+iqq-1
	! *       1.4 Calcul du nb de jours separant les 1er janvier de ii et 1900
	i0=1900
	in2=in2+365*(iaaaa-i0)+int((iaaaa-1)/4)-int((i0-1)/4)
     *-int((iaaaa-1)/100)+int((i0-1)/100)
     *+int((iaaaa-1)/400)-int((i0-1)/400)
	! --------------------------------------------------------------------------
	! **      2. Calcul du nb de jours separant ii1 du 1er janv 1900
	!
	! *       2.1 Extraction des quantieme, mois et annee
	ii1=19000101
	ii=ii1
	iqq=ii-(ii/100)*100
	in=(ii-iqq)/100
	imm=in-(in/100)*100
	iaaaa=(in-imm)/100
	! *       2.2 L'annee est-elle bissextile?
	! Une annee est bissextile ssi elle est
	! (mult de 4 et non mult de 100) ou (mult de 400)
	iaaaa=iaaaa
	ia400=400*(iaaaa/400)
	ia100=100*(iaaaa/100)
	ia4=4*(iaaaa/4)
	if((iaaaa.eq.ia400).or.((iaaaa.eq.ia4).and.(iaaaa.ne.ia100)))
     *then
		ibissext=1
	else
		ibissext=0
	endif
	if ((ibissext.eq.1).and.(imm.gt.2)) then
		ijourp=1
	else
		ijourp=0
	endif
	! *       2.3 Nombre de jours ecoules depuis le 1er janv
	in1=idebm(imm)+ijourp+iqq-1
	! *       2.4 Calcul du nb de jours separant les 1er janvier de ii et 1900
	i0=1900
	in1=in1+365*(iaaaa-i0)+int((iaaaa-1)/4)-int((i0-1)/4)
     *-int((iaaaa-1)/100)+int((i0-1)/100)
     *+int((iaaaa-1)/400)-int((i0-1)/400)
	! --------------------------------------------------------------------------
	! **      3. Difference in2-in1
	kgre=(in2-in1)*iconv+ifrjour
	end
	subroutine gregoi(kgre,kopt,kdat)
	! --------------------------------------------------------------------------
	! **** *GREGOI *  - Conversion Ecart par rapport a une date fixe > Date.
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 92-05-27, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	! En entree: kopt option de precision sur les dates:
	! 1 : au jour pres
	! 2 : a l'heure pres
	! 3 : a la minute pres
	! 4 : a la seconde pres
	! - si kopt=1 : kgre nombre de jours    entre 19000101       et kdat
	! - si kopt=2 : kgre nombre d'heures    entre 1900010100     et kdat
	! - si kopt=3 : kgre nombre de minutes  entre 190001010000   et kdat
	! - si kopt=4 : kgre nombre de secondes entre 19000101000000 et kdat
	! En sortie:
	! - si kopt=1 : kdat au format AAAAMMQQ
	! - si kopt=2 : kdat au format AAAAMMQQHH
	! - si kopt=3 : kdat au format AAAAMMQQHHMM
	! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
	! --------------------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! 1. Vous compilez les entiers sur 32 bits:
	!    Vous devez alors vous limiter a kopt <= 2.
	! 2. Vous compilez les entiers sur 64 bits:
	!    Vous pouvez utiliser toutes les valeurs de kopt.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	integer ijours(12)
	data ijours/31,28,31,30,31,30,31,31,30,31,30,31/
	! --------------------------------------------------------------------------
	! **   On determine la date approximative d'arrivee en annees decimales
	!
	if(kopt.eq.1) then
		! Date de type AAAAMMQQ
		iconv=1
	elseif(kopt.eq.2) then
		! Date de type AAAAMMQQHH
		iconv=24
	elseif(kopt.eq.3) then
		! Date de type AAAAMMQQHHMM
		iconv=1440
	elseif(kopt.eq.4) then
		! Date de type AAAAMMQQHHMMSS
		iconv=86400
	else
		! Cas d'entree erronee de l'utilisateur.
		print*,'GREGOI/ERREUR: argument kopt errone!...'
		print*,' '
		stop
	endif
	zarrdec=1900.+(float(kgre)/iconv-5.)/365.2425
	! --------------------------------------------------------------------------
	! **   On determine la date en clair ii2p associee a la date decimale
	!
	iaaaa=nint(zarrdec-.5)
	zarrdec=12.*(zarrdec-iaaaa)
	imm=nint(zarrdec-.5)+1
	zarrdec=28.*(zarrdec-imm+1)
	iqq=nint(zarrdec-.5)+1
	ii2p=iqq+imm*100+iaaaa*10000
	! --------------------------------------------------------------------------
	! **   On calcule le nombre de jours separant 19000101 de ii2p
	!
	call gregod(ii2p,1,igii2p)
	imod=mod(kgre,iconv)
	if(imod.lt.0) imod=imod+iconv
	iec=(kgre-imod)/iconv-igii2p
	! --------------------------------------------------------------------------
	! **   On avance de iec jours par rapport a ii2p
	!
	! *       L'annee est-elle bissextile?
	! Une annee est bissextile ssi elle est
	! (mult de 4 et non mult de 100) ou (mult de 400)
	iaaaa=iaaaa
	ia400=400*(iaaaa/400)
	ia100=100*(iaaaa/100)
	ia4=4*(iaaaa/4)
	if((iaaaa.eq.ia400).or.((iaaaa.eq.ia4).and.(iaaaa.ne.ia100)))
     *then
		ibissext=1
	else
		ibissext=0
	endif
	! Si oui, 29 jours en fevrier
	if(ibissext.eq.1) ijours(2)=29
	! *       Boucle sur les jours
	do ieci=1,iec
		iqq=iqq+1
		if(iqq.gt.ijours(imm)) then
			iqq=1
			imm=imm+1
		endif
		if(imm.gt.12) then
			imm=1
			iaaaa=iaaaa+1
		endif
	enddo
	! --------------------------------------------------------------------------
	! **   On met en forme la date finale
	!
	idat=iqq+imm*100+iaaaa*10000
	if(kopt.eq.2) then
		imod=mod(kgre,iconv)
		if(imod.lt.0) imod=imod+iconv
		idat=idat*100+imod
	elseif(kopt.eq.3) then
		imod=mod(kgre,iconv)
		if(imod.lt.0) imod=imod+iconv
		idat=idat*100+imod/60
		imod=mod(imod,60)
		idat=idat*100+imod
	elseif(kopt.eq.4) then
		imod=mod(kgre,iconv)
		if(imod.lt.0) imod=imod+iconv
		idat=idat*100+imod/3600
		imod=mod(imod,3600)
		idat=idat*100+imod/60
		imod=mod(imod,60)
		idat=idat*100+imod
	endif
	kdat=idat
	end
	subroutine daplus(kdat1,kopt,kdelt,kdat2)
	! --------------------------------------------------------------------------
	! **** *DAPLUS* Quelle sera la date dans n jours (ou heures, etc...)?
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 94-10-31, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	! En entree:
	! kdat1
	! kopt option de precision sur les dates:
	! 1 : au jour pres
	! 2 : a l'heure pres
	! 3 : a la minute pres
	! 4 : a la seconde pres
	! - si kopt=1 : kdat au format AAAAMMQQ
	! - si kopt=2 : kdat au format AAAAMMQQHH
	! - si kopt=3 : kdat au format AAAAMMQQHHMM
	! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
	! (cf. GREGOD).
	! kdelt duree a ajouter a kdat1, unite: celle imposee par kopt.
	! En sortie:
	! kdat2 date finale.
	!
	! --------------------------------------------------------------------------
	! Exemple: call DAPLUS(19940503,1,456,ires) fournira
	! dans ires la date au format AAAAMMQQ situee 456 jours apres
	! le 3 mai 1994.
	! --------------------------------------------------------------------------
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	! ATTENTION A LA PRECISION:
	! 1. Vous compilez les entiers sur 32 bits:
	!    Vous devez alors vous limiter a kopt <= 2.
	! 2. Vous compilez les entiers sur 64 bits:
	!    Vous pouvez utiliser toutes les valeurs de kopt.
	!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	call gregod(kdat1,kopt,igre)
	igre=igre+kdelt
	call gregoi(igre,kopt,kdat2)
	end
	function ijoursem(kdat)
	! --------------------------------------------------------------------------
	! **** *IJOURSEM* Jour de la semaine de la date d'entree.
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 94-10-31, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	! En entree:
	! kdat1 au format AAAAMMQQ
	! En sortie:
	! ijour=0 si dimanche, 1 lundi, ..., 6 samedi.
	! --------------------------------------------------------------------------
	call gregod(kdat,1,igre)
	idatdim=19941030 ! cette date etait un dimanche.
	call gregod(idatdim,1,igredim)
	iecart=igre-igredim
	ijoursem=ivmod(iecart,7)
	end
	function ivmod(k1,k2)
	! --------------------------------------------------------------------------
	! **** *IVMOD* vraie fonction modulo (periodique sur les entiers relatifs).
	! --------------------------------------------------------------------------
	! Auteur:
	! -------
	! 94-10-31, J.M. Piriou.
	!
	! Modifications:
	! --------------
	!
	! --------------------------------------------------------------------------
	! En entree:
	! k1 entier quelconque, k2 entier positif.
	! En sortie:
	! k2 modulo k1, avec une sortie positive et periodique sur les entiers
	! relatifs. La fonction mod du fortran ne verifie en effet
	! aucune de ces deux proprietes.
	! --------------------------------------------------------------------------
	itmp=mod(k1,k2)
	if(itmp.lt.0) itmp=itmp+k2
	ivmod=itmp
	end
