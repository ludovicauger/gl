      SUBROUTINE CONVERG(KREPORT,PREPORT ,
     &                   KCOIN  ,KCOFAIL ,
     &                   KCVLIN ,KCVLFAIL,
     &                   KCCIN  ,KCCFAIL  )

!**** *CONVERG* - EXTRACT STATISTICS AND PREFORM CONVERGENCE TEST

!     Purpose.
!     -------

!           EXTRACT NECESSARY PARAMETERS AND CALCULATE CONVERGENCE.

!**   Interface.
!     ---------


!     Author: D. VASILJEVIC
!     Date  : 93-01-24

!--------------------------------------------------------------------

      USE YOMCMA   , ONLY : NMXUPD   ,NMXOTP   ,NMXTOCH  ,NMXCRL   ,
     &            NUSDUPD
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCMLAT   ,NCMLON   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMVCO   ,NCMPPP   ,
     &            NCMPRL   ,NCMVAR   ,NCMOMN   ,NCMOER   ,NCMIFC1  ,
     &            NCMIFC2  ,NCMIOMN
      USE YOMNUMC  , ONLY : RDEGREE  ,RG       ,RMDI     ,RALPHA   ,
     &            RBETA    ,RGAMA
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NSSMI    ,NPAOB    ,NSCATT
      USE YOMVNMB  , ONLY : NOVARIB  ,NVNUMB
      USE YOMLVLY  , ONLY : NMXSTLV  ,STPRELV
      USE COMDIA   , ONLY : LFBDVOUT ,LUV2W    ,LANYPR   ,RDINLAT  ,
     &            RDISLAT  ,RDIWLON  ,RDIELON  ,NOCTRQ
      USE YOMLIM   , ONLY : RCONLIM
      USE YOMNMCOD , ONLY : NHEIGVC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*5
     & CCOBTYP

!--------------------------------------------------------------------

      CHARACTER*3
     & CCVAR

!--------------------------------------------------------------------
      REAL
     & PREPORT (NMXCRL  )

!--------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXCRL                  )

     & ,KCOIN   (NMXUPD,NMXOTP                  )
     & ,KCOFAIL (NMXUPD,NMXOTP                  )
     & ,KCVLIN  (NMXUPD,NMXOTP  ,NOVARIB,NMXSTLV)
     & ,KCVLFAIL(NMXUPD,NMXOTP  ,NOVARIB,NMXSTLV)
     & ,KCCIN   (NMXUPD,                 NMXTOCH)
     & ,KCCFAIL (NMXUPD,                 NMXTOCH)
!*
!--------------------------------------------------------------------

!        1.       INITIATE
!                 --------


!*          1.1    OBS. PARAMETERS

      ZLAT    = PREPORT(NCMLAT) * RDEGREE
      ZLON    = PREPORT(NCMLON) * RDEGREE
      IOBTYP  = KREPORT(NCMOTP)
      ICDTYP  = IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )

!*          1.2    CHECK IF OBS. TO BE LOOKED AT


!*          1.2.1  OBS./CODE TYPE

      IF(NOCTRQ.EQ.   999)                          GO TO 122
      IF(IOBTYP.EQ.NOCTRQ)                          GO TO 122
      IF(ICDTYP.EQ.NOCTRQ)                          GO TO 122
      GO TO 3

!*          1.2.2  POSITION

 122  CONTINUE
      IF(ZLAT.LT.RDISLAT)                           GO TO 3
      IF(ZLAT.GT.RDINLAT)                           GO TO 3
      IF(RDIWLON.LT.RDIELON)         THEN
        IF(ZLON.LT.RDIWLON. OR.ZLON.GT.RDIELON)    GO TO 3
      ELSE
        IF(ZLON.LT.RDIWLON.AND.ZLON.GT.RDIELON)    GO TO 3
      ENDIF

!*          1.3    MAP OBS./CODE TYPE


!*          1.3.1  OBS./CODE TYPE INTO SQ. NUMBERS

      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)

!*          1.3.2  OBS./CODE TYPE INTO NAMES

      CCOBTYP='     '
      IF(IOBTYP.EQ.NSYNOP) CCOBTYP = 'SYNOP'
      IF(IOBTYP.EQ.NAIREP) CCOBTYP = 'AIREP'
      IF(IOBTYP.EQ.NSATOB) CCOBTYP = 'SATOB'
      IF(IOBTYP.EQ.NDRIBU) CCOBTYP = 'DRIBU'
      IF(IOBTYP.EQ.NTEMP ) CCOBTYP = 'TEMP'
      IF(IOBTYP.EQ.NPILOT) CCOBTYP = 'PILOT'
      IF(IOBTYP.EQ.NPAOB ) CCOBTYP = 'PAOB'
      IF(IOBTYP.EQ.NSATEM) THEN
        IF(ICDTYP.EQ.NSTMCD.OR.
     &   ICDTYP.EQ.NSTOVS    ) THEN
          CCOBTYP = 'SATEM'
        ELSEIF(ICDTYP.EQ.NSSMI) THEN
          CCOBTYP = 'SSMI'
        ELSE
          CCOBTYP = 'TOVS'
        ENDIF
      ENDIF
      IF(IOBTYP.EQ.NSCATT) CCOBTYP = 'SCAT'

!*          1.4    ADD OBS. TO A LIST

!     KCOIN  (IOTSQNO) = KCOIN  (IOTSQNO) + 1
!*
!-----------------------------------------------------------------------

!        2.       h,l (a,b) CALCULATION
!                 ---------------------


!*          2.0    LOOP OVER UPDATES

      DO JU = 1,NUSDUPD

!*          2.0.1  ADD OBS. TO A LIST

        KCOIN  (JU,IOTSQNO) = KCOIN  (JU,IOTSQNO) + 1

!*          2.1    LOOP OVER BODIES OF REPORT

        LLACOUN = .FALSE.
        ISTART = KREPORT(NCMHLN)
        IEND   = KREPORT(NCMRLN) - 1
        ISKIP  = MAX(1,KREPORT(NCMBLN))
        DO J = ISTART,IEND,ISKIP


!*          2.1.1  VARIABLE NO.

          IVARNO  = KREPORT(J+NCMVNM)
          IAVARNO = 0
          CCVAR   = '  '
          DO JV = 1 , NOVARIB 
            IF(IVARNO.EQ.NVNUMB(JV))         THEN
              IF(IVARNO.EQ.        1)          THEN   
                CCVAR = 'Z'
              ELSEIF(IVARNO.EQ.   2)          THEN   
                CCVAR = 'T'
              ELSEIF(IVARNO.EQ.   3)          THEN   
                CCVAR = 'U'
              ELSEIF(IVARNO.EQ.   4)          THEN   
                CCVAR = 'V'
              ELSEIF(IVARNO.EQ.   7)          THEN   
                CCVAR = 'Q'
              ELSEIF(IVARNO.EQ.   9)          THEN   
                CCVAR = 'PWC'
              ELSEIF(IVARNO.EQ.  29)          THEN   
                CCVAR = 'RH'
              ELSEIF(IVARNO.EQ.  39)          THEN   
                CCVAR = '2mT'
              ELSEIF(IVARNO.EQ.  41)          THEN   
                CCVAR = '10U'
              ELSEIF(IVARNO.EQ.  42)          THEN   
                CCVAR = '10V'
              ELSEIF(IVARNO.EQ.  57)          THEN   
                CCVAR = 'DZ'
              ELSEIF(IVARNO.EQ.  58)          THEN   
                CCVAR = '2mR'
              ELSEIF(IVARNO.EQ. 110)          THEN   
                CCVAR = 'Ps'
              ELSEIF(IVARNO.EQ. 119)          THEN   
                CCVAR = 'RAD'
              ELSEIF(IVARNO.EQ. 122)          THEN   
                CCVAR = 'S0'
              ELSEIF(IVARNO.EQ. 124)          THEN   
                CCVAR = 'AV'
              ELSEIF(IVARNO.EQ. 125)          THEN   
                CCVAR = 'AU'
              ELSE
                WRITE(NOUT,'('' *** VARIABLE NOT USED:'',I10)')  IVARNO 
                WRITE(NOUT,'(''     OBS. TYPE        :'',I10)')  IOBTYP 
                WRITE(NOUT,'(''     LATITUDE         :'',F10.2)') ZLAT
                WRITE(NOUT,'(''     LONGITUDE        :'',F10.2)') ZLON
                GO TO 270
              ENDIF

              IAVARNO = JV
              GO TO 2112
            ENDIF
          ENDDO
          WRITE(NOUT,'('' *** VARIABLE NO. NOT KNOWN:'',I10)')  IVARNO 
          WRITE(NOUT,'(''     OBSERVATION TYPE      :'',I10)')  IOBTYP 
          WRITE(NOUT,'(''     LATITUDE              :'',F10.2)') ZLAT
          WRITE(NOUT,'(''     LONGITUDE             :'',F10.2)') ZLON
          CALL ENDRUN
 2112     CONTINUE  

!*          2.1.2  OBS. LEVEL

          ZPRES1 = PREPORT(J+NCMPPP)
          ZPRES2 = PREPORT(J+NCMPRL)
          IVERCO = KREPORT(J+NCMVCO)  
          IF(ZPRES1.EQ.RMDI)                   THEN
            WRITE(NOUT,'('' *** VERTICAL COORDINATE MISSING'')')
            WRITE(NOUT,'(''     OBSERVATION TYPE :'',I10)')   IOBTYP 
            WRITE(NOUT,'(''     VERTICAL COORDIN.:'',I10)')   IVERCO 
            WRITE(NOUT,'(''     VARIABLE NO.     :'',I10)')   IVARNO 
            WRITE(NOUT,'(''     LATITUDE         :'',F10.2)') ZLAT
            WRITE(NOUT,'(''     LONGITUDE        :'',F10.2)') ZLON
            GO TO 270
          ENDIF
          IF(IVERCO.EQ.NHEIGVC)                THEN
            ZAPRES1 = ZPRES1 / RG
            CALL Z2PICAO(ZAPRES1,ZPRESAU)
            ZPRES1  = ZPRESAU * 100.
          ENDIF

!*          2.1.3  MAP ZPRES INTO LIST

          ILEVEL = 0
          IF(IOBTYP.EQ.NSYNOP.OR.
     &     IOBTYP.EQ.NAIREP.OR.
     &     IOBTYP.EQ.NSATOB.OR.
     &     IOBTYP.EQ.NDRIBU.OR.
     &     IOBTYP.EQ.NTEMP .OR.
     &     IOBTYP.EQ.NPILOT.OR.
     &     IOBTYP.EQ.NPAOB .OR.
     &     (IOBTYP.EQ.NSATEM.AND.(IVARNO.EQ.NVNUMB( 4).OR.
     &     IVARNO.EQ.NVNUMB( 6)    ))) THEN
            DO JL = 1 , NMXSTLV
              IF(ZPRES1.GE.STPRELV(JL))     THEN
                ILEVEL = JL
                GO TO 2132
              ENDIF
            ENDDO
            ILEVEL = NMXSTLV
          ELSEIF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
            ILEVEL = INT(ZPRES1)
          ELSEIF(IOBTYP.EQ.NSCATT)                            THEN
            ILEVEL = 1
          ENDIF
 2132     CONTINUE  

!*          2.2    EXTRACT NECESSARY INIFO. FOR h,l (a,b) CALCULATION

          ZVAR      = PREPORT(J+NCMVAR)
          ZOBERR    = PREPORT(J+NCMOER)

!*          2.2.1  DIFFERENCE AT HIGH RESOLUTION

          ZPDMIDHR  = RMDI

!*          2.2.1.1INITIAL DEPARTURE AT HIGHER RESOLUTION

          Zdx     = RMDI
          IF(PREPORT(J+NCMFBL+NCMIFC1( JU)).NE.RMDI)     THEN
            Zdx     = PREPORT(J+NCMFBL+NCMIFC1(  1))
          ELSE
            GO TO 270
          ENDIF

!*          2.2.1.2PERTURBED DEPARTURE AT HIGHER RESOLUTION

          Zdxpdx  = RMDI
          INDEX   = 0  
          IF(JU.EQ.NUSDUPD)       THEN
            INDEX   = NCMOMN
          ELSE
            INDEX   = NCMFBL+NCMIFC1(JU+1)
          ENDIF
          IF(PREPORT(J+INDEX).NE.RMDI)            THEN
            Zdxpdx  = PREPORT(J+INDEX)
          ELSE
            GO TO 270
          ENDIF

!*          2.2.1.3DIFFERENCE BETWEEN PERTUTBED AND INITIAL DEPARTURES
!                  AT HIGH RESOLUTION

          ZPDMIDHR  = Zdxpdx-zdx

!*          2.2.2  LOWER RESOLUTION

          ZPDMIDLR = RMDI

!*          2.2.2.1INITIAL DEPARTURE AT LOWER RESOLUTION (NOT
!                  NEEDED AS SUCH)

          Zdsx    = RMDI
          IF(PREPORT(J+NCMFBL+NCMIFC2( JU)).NE.RMDI)     THEN
            Zdsx    = PREPORT(J+NCMFBL+NCMIFC2( JU))
          ENDIF
!     ELSE
!        GO TO 270
!     ENDIF

!*          2.2.2.2PERTURBED DEPARTURE AT LOWER RESOLUTION (NOT
!                  NEEDED AS SUCH)

          Zdsxpdx = RMDI
          IF(PREPORT(J+NCMFBL+NCMIOMN( JU)).NE.RMDI)     THEN
            Zdsxpdx = PREPORT(J+NCMFBL+NCMIOMN( JU))
          ENDIF
!     IF(PREPORT(J+NCMFBL+NCMIOMN( JU)).NE.RMDI)     THEN
!        IF(PREPORT(J+NCMFBL+NCMIFC2( JU)).NE.RMDI)     THEN
!           Zdsxpdx = -PREPORT(J+NCMFBL+NCMIFC1( JU)) +
!    1                 PREPORT(J+NCMFBL+NCMIFC2( JU)) +
!    2                 PREPORT(J+NCMFBL+NCMIOMN( JU))
!        ENDIF
!     ELSE
!        GO TO 270
!     ENDIF

!*          2.2.2.3DIFFERENCE BETWEEN PERTUTBED AND INITIAL DEPARTURES
!                  AT LOWER RESOLUTION

          IF(PREPORT(J+NCMFBL+NCMIOMN( JU)).NE.RMDI)     THEN
            ZPDMIDLR = -PREPORT(J+NCMFBL+NCMIFC1( JU)) +
     &       PREPORT(J+NCMFBL+NCMIOMN( JU))
          ELSE
            GO TO 270
          ENDIF

!*          2.2.3  STORE VARIABLE/LEVEL IN THE LISTS

          IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
            KCCIN  (JU,                ILEVEL ) =
     &       KCCIN  (JU,                ILEVEL ) + 1
          ELSE
            KCVLIN (JU,IOTSQNO,IAVARNO,ILEVEL ) = 
     &       KCVLIN (JU,IOTSQNO,IAVARNO,ILEVEL ) + 1
          ENDIF

!*          2.3   CALCULATE h,l (a,b) AND RELEVANT PARAMETERS

!     Za      = (Zdxpdx-zdx) - (Zdsxpdx-zdsx)
!     Zb      = Zdsxpdx - zdsx
!     Za      = ZPDMIDHR - ZPDMIDLR
!     Zb      = ZPDMIDLR
!     ZaOZb   = ABS(Za/Zb)

          Zh      = ZPDMIDHR
          Zl      = ZPDMIDLR

          ZALPSIG = RALPHA*ZOBERR
          ZhOl    = Zh / Zl
          ZAhOl   = ABS(ZhOl  )
          ZAhOlM1 = ABS(ZhOl-1)


!*          2.4   F.B/D.V OUTPUT STYLE

          IF(LFBDVOUT)     THEN
            IF(LUV2W)        THEN
              IF(CCVAR.EQ.      'U'   .OR.
     &         CCVAR.EQ.      '10U' .OR.
     &         CCVAR.EQ.      'AU'      ) THEN
                ZU      = ZVAR
                ZhU     = Zh
                ZlU     = Zl
                GO TO 270
              ELSEIF(CCVAR.EQ. 'V' .OR.
     &         CCVAR.EQ. '10V'.OR.
     &         CCVAR.EQ. 'AV'    )   THEN
                ZV      = ZVAR
                ZhV     = Zh
                ZlV     = Zl
                ZD      = SQRT((ZhU-ZlU)**2+(ZhV-ZlV)**2) /
     &           SQRT(ZlU**2+ZlV**2)
                ZDP1    = ZD + 1
                ZSP= ZhU*ZlU+ZhV*ZlV
                IF(ZSP.LT.0.)    THEN
                  ZDP1 = -ZDP1
                ENDIF
                IF(CCVAR.EQ. 'AV'    )        THEN
                  CCVAR   = 'AW'
                ELSE
                  CCVAR   = 'W'
                ENDIF
                ZVAR    = SQRT(ZU**2+ZV**2)
                Zh      = ZDP1
                Zl      = 1.
              ENDIF
            ENDIF
            IF(.NOT.LLACOUN)        THEN
              WRITE(NOUT,'('' REPORT: '',A,1X,2(F10.2,1X))')
     &         CCOBTYP,ZLAT,ZLON
              KCOFAIL(JU,IOTSQNO) = KCOFAIL(JU,IOTSQNO) + 1
              LLACOUN = .TRUE.
            ENDIF
            WRITE(NOUT,'('' DATUM: '',
     &       A,1X,F10.2,1X,F12.5,1X,3(F10.5,1X))')
     &       CCVAR,ZPRES1,ZVAR,ZOBERR,Zh,Zl
            IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
              KCCFAIL(JU,                 ILEVEL ) =
     &         KCCFAIL(JU,                 ILEVEL ) + 1
            ELSE
              KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) = 
     &         KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) + 1
            ENDIF

!*          2.6   STANDARD OUTPUT

          ELSE

!*          2.6.1 PRINT ANYWAY

            IF(LANYPR)           THEN
              IF(.NOT.LLACOUN)        THEN
                WRITE(NOUT,'('' *** POSSIBLE CONVERGENCE PROBLEM'')')
                WRITE(NOUT,'(''     OBS.,CODE TYPE,LAT,LON: '',
     &           A,1X,2(I3,1X),2(F10.2,1X))')
     &           CCOBTYP,IOBTYP,ICDTYP,ZLAT,ZLON
                KCOFAIL(JU,IOTSQNO) = KCOFAIL(JU,IOTSQNO) + 1
                LLACOUN = .TRUE.
              ENDIF
              WRITE(NOUT,'(''          VAR='',A,
     &         '' LE1/LE2='',F10.2,''/'',F10.2,
     &         '' VAL='',F12.5,
     &         '' OBER='',F10.5)')
     &         CCVAR                    ,
     &         ZPRES1    ,ZPRES2,
     &         ZVAR,
     &         ZOBERR
              WRITE(NOUT,'(''           HIGH AND LOW RES.'',
     &         '' DEP. DIFFERENCES:'',
     &         2(F10.5,1X))')
     &         ZPDMIDHR,ZPDMIDLR
              WRITE(NOUT,'(''           h,l='',
     &         2(F10.5,1x))')
     &         Zh,Zl
              WRITE(NOUT,'(''           h/l,|h/l|,|h/l-1|='',
     &         3(F10.5,1x))')
     &         ZhOl,ZAhOl,ZAhOlM1
              WRITE(NOUT,'(''           IDHR,FDHR,IDLR,FDLR='',
     &         4(F10.5,1x)       )')
     &         Zdx,
     &         Zdxpdx,
     &         Zdsx,
     &         Zdsxpdx

              IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
                KCCFAIL(JU,                 ILEVEL ) =
     &           KCCFAIL(JU,                 ILEVEL ) + 1
              ELSE
                KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) = 
     &           KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) + 1
              ENDIF

!*          2.6.2 l.LE.alpha*sigma

            ELSE
              IF(Zl.LE.ZALPSIG)    THEN
                IF(.NOT.LLACOUN)        THEN
                  IF(Zh.GT.2.*ZALPSIG)    THEN
                    WRITE(NOUT,'('' *** POSSIBLE CONVERGENCE'',
     &               '' PROBLEM'')')
                    WRITE(NOUT,'(''     OBS.,CODE TYPE,LAT,LON: '',
     &               A,1X,2(I3,1X),2(F10.2,1X))')
     &               CCOBTYP,IOBTYP,ICDTYP,ZLAT,ZLON
                    KCOFAIL(JU,IOTSQNO) = KCOFAIL(JU,IOTSQNO) + 1
                    LLACOUN = .TRUE.
                  ENDIF
                ENDIF
                IF(Zh.GT.2.*ZALPSIG) THEN
                  WRITE(NOUT,'(''        l.LE.alpha*sigma'')')
                  WRITE(NOUT,'(''         EXCESSIVE REACTION FOR:'')')
                  WRITE(NOUT,'(''          VAR='',A,
     &                               '' LE1/LE2='',F10.2,''/'',F10.2,
     &                                  '' VAL='',F12.5,
     &                                  '' OBER='',F10.5)')
     &                                     CCVAR                    ,
     &                                     ZPRES1    ,ZPRES2,
     &                                     ZVAR,
     &                                     ZOBERR
                  WRITE(NOUT,'(''           HIGH AND LOW RES.'',
     &                                   '' DEP. DIFFERENCES:'',
     &                                      2(F10.5,1X))')
     &                                      ZPDMIDHR,ZPDMIDLR
                  WRITE(NOUT,'(''           h,l='',
     &                                      2(F10.5,1x))')
     &                                      Zh,Zl
                  WRITE(NOUT,'(''           h/l,|h/l|,|h/l-1|='',
     &                                      3(F10.5,1x))')
     &                                      ZhOl,ZAhOl,ZAhOlM1
                  WRITE(NOUT,'(''           IDHR,FDHR,IDLR,FDLR='',
     &                                      4(F10.5,1x)       )')
     &                                      Zdx,
     &                                      Zdxpdx,
     &                                      Zdsx,
     &                                      Zdsxpdx

                  IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
                    KCCFAIL(JU,                 ILEVEL ) =
     &               KCCFAIL(JU,                 ILEVEL ) + 1
                  ELSE
                    KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) = 
     &               KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) + 1
                  ENDIF
                ENDIF

!*          2.6.3 l.GT.alpha*sigma

              ELSE  
                LL1      = ZhOl     .GE. 2.
                LL2      = ZhOl     .GT. 1+RBETA
                LL3      = ZAhOlM1  .LT. RBETA
                LL4      = ZhOl     .LT. 1.-RBETA
                LL5      = ZhOl     .GT. RGAMA
                LL6      = ZAhOl    .LT. RGAMA
                LL7      = ZhOl     .LT. -RGAMA

                LL8      = .NOT.LL1.AND.LL2
                LL9      = LL4.AND.LL5
                IF(LL1.OR.
     &           LL8.OR.
!    2            LL3.OR.
     &           LL9.OR.
     &           LL6.OR.
     &           LL7    )         THEN
                  IF(.NOT.LLACOUN)        THEN
                    WRITE(NOUT,'('' *** POSSIBLE CONVERGENCE'',
     &               '' PROBLEM'')')
                    WRITE(NOUT,'(''     OBS.,CODE TYPE,LAT,LON: '',
     &               A,1X,2(I3,1X),2(F10.2,1X))')
     &               CCOBTYP,IOBTYP,ICDTYP,ZLAT,ZLON
                    KCOFAIL(JU,IOTSQNO) = KCOFAIL(JU,IOTSQNO) + 1
                    LLACOUN = .TRUE.
                  ENDIF
                  WRITE(NOUT,'(''        l.GT.alpha*sigma'')')

                  IF(LL1                                ) THEN
                    WRITE(NOUT,'(''         EXCESSIVE REACTION'',
     &               '' FOR:'')')
                  ENDIF
                  IF(LL8                                ) THEN
                    WRITE(NOUT,'(''         OVERREACTION FOR:     '')')
                  ENDIF
!                 IF(LL3                                ) THEN
!                    WRITE(NOUT,'(''         OK FOR:               '')')
!                 ENDIF
                  IF(LL9                                ) THEN
                    WRITE(NOUT,'(''         UNDERREACTION FOR:    '')')
                  ENDIF
                  IF(LL6                                ) THEN
                    WRITE(NOUT,'(''         NO REACTION FOR:      '')')
                  ENDIF
                  IF(LL7                                ) THEN
                    WRITE(NOUT,'(''         NEGATIVE REACTION FOR:'')')
                  ENDIF
                  WRITE(NOUT,'(''          VAR='',A,
     &                                  '' LE1/LE2='',F10.2,''/'',F10.2,
     &                                  '' VAL='',F12.5,
     &                                  '' OBER='',F10.5)')
     &                                     CCVAR                    ,
     &                                     ZPRES1    ,ZPRES2,
     &                                     ZVAR,
     &                                     ZOBERR
                  WRITE(NOUT,'(''           HIGH AND LOW RES.'',
     &                                   '' DEP. DIFFERENCES:'',
     &                                      2(F10.5,1X))')
     &                                      ZPDMIDHR,ZPDMIDLR
                  WRITE(NOUT,'(''           h,l='',
     &                                      2(F10.5,1x))')
     &                                      Zh,Zl
                  WRITE(NOUT,'(''           h/l,|h/l|,|h/l-1|='',
     &                                      3(F10.5,1x))')
     &                                      ZhOl,ZAhOl,ZAhOlM1
                  WRITE(NOUT,'(''           IDHR,FDHR,IDLR,FDLR='',
     &                                      4(F10.5,1x)       )')
     &                                      Zdx,
     &                                      Zdxpdx,
     &                                      Zdsx,
     &                                      Zdsxpdx

                  IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
                    KCCFAIL(JU,                 ILEVEL ) =
     &               KCCFAIL(JU,                 ILEVEL ) + 1
                  ELSE
                    KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) = 
     &               KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) + 1
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
!     IF(ZaOZb.GE.RCONLIM)    THEN
!        IF(.NOT.LLACOUN)        THEN
!           KCOFAIL(JU,IOTSQNO) = KCOFAIL(JU,IOTSQNO) + 1
!           LLACOUN = .TRUE.
!        ENDIF
!           IF(LCONTEP)          THEN
!              WRITE(NOUT,'('' '')')
!              WRITE(NOUT,'('' CONVERGENCE TEST FAILED'')')
!              WRITE(NOUT,'(''    OBS.,CODE TYPE,LAT,LON,UPDATE NO.='',
!    1                            2(I3,1X),2(F10.2,1X),I2)')
!    2                            IOBTYP,ICDTYP,ZLAT,ZLON,JU
!           ENDIF
!        ENDIF
!        IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
!           KCCFAIL(JU,                 ILEVEL ) =
!    1                 KCCFAIL(JU,                 ILEVEL ) + 1
!        ELSE
!           KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) = 
!    1                 KCVLFAIL(JU,IOTSQNO,IAVARNO,ILEVEL ) + 1
!        ENDIF
!        IF(LCONTEP)          THEN
!           WRITE(NOUT,'(''       VAR NO='',I5,'' LEV='',F10.2)')
!    1                            IVARNO      ,   ZLEVEL
!           WRITE(NOUT,'(''        |a/b|,a,b='',3(F10.5,1x))')
!    1                             ABS(ZaOZb),Za,Zb
!           WRITE(NOUT,'(''        IDHR,PDHR,IDLR,PDLR='',
!    1                             4(F10.5,1x)       )')
!    2                 PREPORT(J+NCMFBL+NCMIFC1( JU)),
!    3                 PREPORT(J+INDEX),
!    4                 PREPORT(J+NCMFBL+NCMIFC2( JU)),
!    5                 PREPORT(J+NCMFBL+NCMIOMN( JU))
!        ENDIF
!     ENDIF

!*          2.7   CLOSE THE BODY LOOP

  270     continue
        ENDDO
      ENDDO

!*          2.8   CLOSE THE UPDATE LOOP

!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

 3    CONTINUE
      RETURN
      END SUBROUTINE CONVERG
