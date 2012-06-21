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

#include "pardimo_bator.h"
#include "yomlwp_bator.h"
#include "yompin_bator.h"
#include "yomtomv_bator.h"
#include "yomcsts_bator.h"
#include "yomatms_bator.h"
#include "yomctpm_bator.h"
#include "yomdirs_bator.h"
#include "yomdate_bator.h"

C
C----------------------------------------------------------------------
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
