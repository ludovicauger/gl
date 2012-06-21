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

#include "pardimo_bator.h"
#include "yomddrp_bator.h"
#include "yomlwp_bator.h"
#include "yompin_bator.h"
#include "yomtomv_bator.h"
#include "yomcsts_bator.h"
#include "yomctpm_bator.h"
#include "yomdate_bator.h"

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
