      SUBROUTINE CAFLGO
!-----------------------------------------------------------------------
!    CAFLGO : Creation des fichiers utilises pour la
!    ------   reecriture des codes qualite et des increments dans la BDM
!  auteur        : Ph. Caille   09/92
!  modifications : Ph. Caille   09/96  passage du CMAFOC au CMAFOC
!-----------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCMDDR , ONLY : NCD1OT   ,NCD1OD
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,
     &            NCMSTD   ,NCMSID   ,NCMSID2  ,NCMSID3  ,NCMSID4  ,
     &            NCMSID5  ,NCMSID6  ,NCMSID7  ,NCMSID8  ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMDSTA  ,NCMPPP   ,
     &            NCMPRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBPNT   ,MNBOTP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : LECFIO
      USE QAKEKI   , ONLY : NCQFCO   ,NCQECO   ,NCQKCO   ,NCQVCO

#ifdef DOC
! But : ut supra
! ---
! Sequence d'appel     : CALL CAFLGO
! ----------------
! Sous-programme amont : CANARI
! --------------------
!-----------------------------------------------------------------------
#endif
      IMPLICIT  LOGICAL(L)

      PARAMETER ( JPNMCQ  = 30 , JPDIMCQ = 30 , JPNNCZ  = 7 )

      CHARACTER CLADAT*8,CLHEUR*10
      CHARACTER CLMES(JPNMCQ)*20,CLTM(200)*20,CLMESB*23,CLINDIC*13
      CHARACTER CLDATE*18,CLFLAG*8,CLETM*17
      CHARACTER CLBOUT*7,CLLAT*12,CLLON*12
      INTEGER   IPROBS(JPNMCQ)
      INTEGER   INBMT(JPNMCQ),INBMTB(JPNMCQ),ISTC(100)
      INTEGER   INBECR(JPNMCQ),ICECR(JPNMCQ)
      INTEGER   ICQ(JPDIMCQ),ILELA(JPDIMCQ)
      INTEGER   IPOS1(JPNOTP,200),IPOS2(JPNOTP,200),IWSTM(20)
      INTEGER   INDEX1(NOBTOT)
      INTEGER(KIND=8)  ISUITE(1,NOBTOT),IWORK(257),IVAL
      REAL      ZOBS(500),ZPHDZ(4),ZPBDZ(4)

#include "fcobs.h"
#include "qabitu.h"

      IDATE  = 0
      IHEURE = 0
      INBOBS = 0

      ICMLBO = 4
      ICMVNM = 1
      ICMPRL = 2
      ICMPPP = 3
      ICMFLG = 4

      IVAL = 10000000
      ZOBS = RMDI
      INBMT  = 0
      INBMTB = 0
      INBECR = 0
      ICECR  = 0
      IPROBS = 0
      CLMES  = '                    '
      CLTM = '                    '

      IPOS1 = 20
      IPOS2 = 20

      IPOS1(1,  3) =  1
      IPOS2(1,  3) =  2
      IPOS1(1,  4) =  3
      IPOS2(1,  4) =  4
      IPOS1(1, 41) =  1
      IPOS2(1, 41) =  2
      IPOS1(1, 42) =  3
      IPOS2(1, 42) =  4
      IPOS1(1,  2) =  5
      IPOS2(1,  2) =  6
      IPOS1(1, 39) =  5
      IPOS2(1, 39) =  6
      IPOS1(1, 58) =  7
      IPOS2(1, 58) =  8
      IPOS1(1,  1) =  9
      IPOS2(1,  1) = 10
      IPOS1(1, 11) = 11
      IPOS2(1, 11) = 12
      IPOS1(1, 91) = 13
      IPOS2(1, 91) = 14
      IPOS1(1, 80) = 16
      IPOS2(1, 80) = 17
      IPOS1(1, 92) = 18
      IPOS2(1, 92) = 19
      IPOS1(2,  3) =  1
      IPOS2(2,  3) =  2
      IPOS1(2,  4) =  3
      IPOS2(2,  4) =  4
      IPOS1(2,  2) =  5
      IPOS2(2,  2) =  6
      IPOS1(2, 29) =  7
      IPOS2(2, 29) =  8
      IPOS1(3,  3) =  3
      IPOS2(3,  3) =  4
      IPOS1(3,  4) =  5
      IPOS2(3,  4) =  6
      IPOS1(4,  3) =  1
      IPOS2(4,  3) =  2
      IPOS1(4,  4) =  3
      IPOS2(4,  4) =  4
      IPOS1(4, 41) =  1
      IPOS2(4, 41) =  2
      IPOS1(4, 42) =  3
      IPOS2(4, 42) =  4
      IPOS1(4, 39) =  5
      IPOS2(4, 39) =  6
      IPOS1(4, 58) = 11
      IPOS2(4, 58) = 12
      IPOS1(4,  1) =  7
      IPOS2(4,  1) =  8
      IPOS1(4, 11) =  9
      IPOS2(4, 11) = 10
      IPOS1(5,  1) =  6
      IPOS2(5,  1) =  7
      IPOS1(5,  2) =  8
      IPOS2(5,  2) =  9
      IPOS1(5,  3) =  2
      IPOS2(5,  3) =  3
      IPOS1(5,  4) =  4
      IPOS2(5,  4) =  5
      IPOS1(5, 29) = 10
      IPOS2(5, 29) = 11
      IPOS1(6,  3) =  3
      IPOS2(6,  3) =  4
      IPOS1(6,  4) =  5
      IPOS2(6,  4) =  6
      IPOS1(7,  9) =  6
      IPOS2(7,  9) =  7
      IPOS1(7, 56) =  4
      IPOS2(7, 56) =  5
      IPOS1(7, 57) =  4
      IPOS2(7, 57) =  5

      CLTM( 11) = 'SYNOP          '
      CLTM( 14) = 'SYNOP          '
      CLTM( 15) = 'SYNOR          '
      CLTM( 21) = 'SHIP           '
      CLTM( 24) = 'SHIP           '
      CLTM(141) = 'AIREP          '
      CLTM(144) = 'AMDAR          '
      CLTM(145) = 'ACAR           '
      CLTM( 88) = 'SATOB          '
      CLTM(165) = 'BUOY           '
      CLTM( 63) = 'BATHY          '
      CLTM( 64) = 'TESAC          '
      CLTM( 35) = 'TEMP           '
      CLTM( 36) = 'TEMPSHIP       '
      CLTM(135) = 'TEMPDROP       '
      CLTM( 37) = 'TEMPMOBIL      '
      CLTM( 32) = 'PILOT          '
      CLTM( 33) = 'PILOTSHIP      '
      CLTM( 86) = 'SATEM          '
      CLTM(186) = 'TOVS120        '

      ZLOG2     = LOG( 2. )

      WRITE (NULOUT,501)

      IF ( LECFIO ) THEN
        IDATE  = MOBDD1(NCD1OD,1)
        IHEURE = MOBDD1(NCD1OT,1)
        DO JT = 1 , JPNOTP
          INBOBS = INBOBS + MNBOTP(JT)
        ENDDO
        IF ( IDATE*INBOBS.EQ.0 ) THEN
          WRITE (NULOUT,503) IDATE,IHEURE,INBOBS
          GOTO 600
        ENDIF
      ENDIF

      INUNICQ = 18

!-----------------------------------------------------------------------
!  - 1 -  Tri des observations
!         --------------------

! Le tri est fait par types croissants d'obs. (NCMOTP) et par types
! de messages (NCMITY)

      DO JO = 1 , NOBTOT
        IADO  = MOBPNT(JO)
        IOCH = INTREA(ROBSAR(IADO+NCMOCH))
        ITPM = KBITLU(IOCH,1,10)
        ICOD = INTREA(ROBSAR(IADO+NCMOTP))*1000 + ITPM
        ISUITE(1,JO) = IADO + ICOD*10000000
      ENDDO

      CALL ORDERS(0,IWORK,ISUITE,INDEX1,NOBTOT,1,8,1)

!  Reagencement du tableau des numeros d'ordre
!  -------------------------------------------

      DO JO = 1 , NOBTOT
        MOBPNT(JO) = MOD( ISUITE(1,INDEX1(JO)) , IVAL )
      ENDDO

!  Calcul du nombre de messages par types de message
!  -------------------------------------------------

      ICODMES = 0
      INDMES  = 0

      DO JO = 1 , NOBTOT
        IADO    = MOBPNT(JO)
        ICMHLN  = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN  = INTREA(ROBSAR(IADO+NCMBLN))
        ILNBFL  = INTREA(ROBSAR(IADO+NCMBFL))
        ILNBRIL = INTREA(ROBSAR(IADO+NCMBRIL))
        IOTP    = INTREA(ROBSAR(IADO+NCMOTP))
        IOCH    = INTREA(ROBSAR(IADO+NCMOCH))
        ITPM    = KBITLU(IOCH,1,10)
        INLV    = INTREA(ROBSAR(IADO+NCMNLV))

        IF ( ITPM.NE.ICODMES .AND. ITPM+ICODMES.NE.25 .AND.
     &       ITPM+ICODMES.NE.45                             ) THEN
          ICODMES        = ITPM
          INDMES         = INDMES + 1
          IPROBS(INDMES) = JO - 1
          CLMES(INDMES)  = CLTM(ICODMES)
        ENDIF

        IF ( IOTP.EQ.NTEMP .OR. IOTP.EQ.NPILOT ) THEN
          ZNIVP = RMDI

          DO JN = 1 , INLV
            ID   = IADO + ICMHLN + (JN-1)*ICMBLN
            ZPRL = ROBSAR(ID+NCMPRL)
            IF ( ZPRL.EQ.RMDI ) ZPRL = ROBSAR(ID+NCMPPP)
            IF ( ZPRL.NE.ZNIVP ) THEN
              INBMTB(INDMES) = INBMTB(INDMES) + 1
              ZNIVP          = ZPRL
            ENDIF
          ENDDO

        ELSEIF ( IOTP.EQ.NSATEM .AND. ITPM.EQ.NSTMCD ) THEN
          IADNW = 0
          INNBW = 0

          DO JW = 1 , INLV
            IADOW = IADO + ICMHLN + (JW-1)*ICMBLN

            IF ( INTREA(ROBSAR(IADOW+NCMVNM)).NE.NVNUMB(4) ) THEN
              ZOBS(IADNW+ICMVNM) = ROBSAR(IADOW+NCMVNM)
              ZOBS(IADNW+ICMPRL) = ROBSAR(IADOW+NCMPRL)
              ZOBS(IADNW+ICMPPP) = ROBSAR(IADOW+NCMPPP)
              ZOBS(IADNW+ICMFLG) = ROBSAR(IADOW+NCMFLG)
              INNBW = INNBW + 1
              IADNW = IADNW + ICMLBO
            ELSE
              IPH   = NINT( ROBSAR(IADOW+NCMPPP) )
              IPB   = NINT( ROBSAR(IADOW+NCMPRL) )
              INBCZ = 1

              IF ( IPH.EQ.70000 ) THEN

                IF ( IPB.GT.85000 ) THEN
                  INBCZ    = 2
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 85000.
                  ZPBDZ(2) = 85000.
                  ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                ELSE
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                ENDIF

              ELSEIF ( IPH.EQ.50000 ) THEN
                INBCZ    = 1
                ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)

              ELSEIF ( IPH.EQ.30000 ) THEN

                IF ( IPB.GT.40000 ) THEN
                  INBCZ    = 2
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 40000.
                  ZPBDZ(2) = 40000.
                  ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                ELSE
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                ENDIF

              ELSEIF ( IPH.EQ.10000 ) THEN

                IF ( IPB.GT.25000 ) THEN
                  INBCZ    = 4
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 25000.
                  ZPBDZ(2) = 25000.
                  ZPHDZ(2) = 20000.
                  ZPBDZ(3) = 20000.
                  ZPHDZ(3) = 15000.
                  ZPBDZ(4) = 15000.
                  ZPHDZ(4) = ROBSAR(IADOW+NCMPPP)
                ELSEIF ( IPB.GT.20000 ) THEN
                  INBCZ    = 3
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 20000.
                  ZPBDZ(2) = 20000.
                  ZPHDZ(2) = 15000.
                  ZPBDZ(3) = 15000.
                  ZPHDZ(3) = ROBSAR(IADOW+NCMPPP)
                ELSEIF ( IPB.GT.15000 ) THEN
                  INBCZ    = 2
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 15000.
                  ZPBDZ(2) = 15000.
                  ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                ELSE
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                ENDIF

              ELSEIF ( IPH.EQ.5000 ) THEN

                IF ( IPB.GT.7000 ) THEN
                  INBCZ    = 2
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 7000.
                  ZPBDZ(2) = 7000.
                  ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                ELSE
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                ENDIF

              ELSEIF ( IPH.EQ.3000 ) THEN
                INBCZ    = 1
                ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)

              ELSEIF ( IPH.EQ.1000 ) THEN

                IF ( IPB.GT.2000 ) THEN
                  INBCZ    = 2
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = 2000.
                  ZPBDZ(2) = 2000.
                  ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                ELSE
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                ENDIF

              ENDIF

              DO JC = 1 , INBCZ
                ZOBS(IADNW+ICMVNM) = ROBSAR(IADOW+NCMVNM)
                ZOBS(IADNW+ICMPRL) = ZPBDZ(JC)
                ZOBS(IADNW+ICMPPP) = ZPHDZ(JC)
                ZOBS(IADNW+ICMFLG) = ROBSAR(IADOW+NCMFLG)
                INNBW = INNBW + 1
                IADNW = IADNW + ICMLBO
              ENDDO

            ENDIF

          ENDDO

          INBC = 0
          ISTC = 0

          DO JN = 1 , INNBW
            IF ( ISTC(JN).EQ.1 ) CYCLE
            ID   = (JN-1)*ICMLBO
            IVNM = INTREA(ZOBS(ID+ICMVNM))
            IPH  = NINT(ZOBS(ID+ICMPPP))
            IPB  = NINT(ZOBS(ID+ICMPRL))

            JN1=JN+1
            DO JNB = JN1 , INNBW
              IDB   = (JNB-1)*ICMLBO
              IPHB  = NINT(ZOBS(IDB+ICMPPP))
              IPBB  = NINT(ZOBS(IDB+ICMPRL))
              IF ( IPB.EQ.IPBB .AND. IPH.EQ.IPHB ) ISTC(JNB) = 1
            ENDDO

            ISTC(JN) = 1
            INBC     = INBC + 1
          ENDDO

          INBMTB(INDMES) = INBMTB(INDMES) + INBC
        ENDIF

        INBMT(INDMES) = INBMT(INDMES) + 1
      ENDDO

      INBTM = INDMES

!-----------------------------------------------------------------------
!  - 2 -  Ouverture du fichier de sortie et preparation entetes
!         -----------------------------------------------------

      OPEN (UNIT=INUNICQ,FILE='OBSCQ',STATUS='NEW',FORM='FORMATTED',
     &      IOSTAT=IRENE)

      IF ( IRENE.NE.0 ) THEN
!        WRITE (NULOUT,504) INUNICQ,IRENE
        GOTO 402
      ENDIF

      CLDATE  = ' ''              '' '
      CLFLAG  = ' ''FLAG '''

      IDATE   = MOBDD1(NCD1OD,1)
      IANNEE  = MOBDD1(NCD1OD,1) / 1000000
      IHEURE  = MOBDD1(NCD1OT,1)
      CALL DATE_AND_TIME(CLADAT,CLHEUR)
      WRITE (CLADAT(1:2),'(I2)') IANNEE
      CLDATE(3:16) = CLADAT//CLHEUR(1:6)

!-----------------------------------------------------------------------
!  - 3 -  Copie des codes qualite par type de messages
!         --------------------------------------------

      DO JTM = 1 , INBTM
        IF ( INBMT(JTM).EQ.0 ) CYCLE
        CLMESB       = ' ''                    '''
        CLMESB(3:22) = CLMES(JTM)
        INBART       = INBMT(JTM)
        IF ( INBMTB(JTM).NE.0 ) INBART = INBMTB(JTM)

        DO JO = 1 , INBMT(JTM)
          CLLAT   = ' 9999.99999 '
          CLLON   = ' 9999.99999 '
          CLETM   = ' ''              '''
          CLINDIC = ' ''          '''
          IADEB   = MOBPNT(IPROBS(JTM)+JO)
          ICMHLN  = INTREA(ROBSAR(IADEB+NCMHLN))
          ICMBLN  = INTREA(ROBSAR(IADEB+NCMBLN))
          ILNBFL  = INTREA(ROBSAR(IADEB+NCMBFL))
          ILNBRIL = INTREA(ROBSAR(IADEB+NCMBRIL))
          IOTP    = INTREA(ROBSAR(IADEB+NCMOTP))
          IOCH    = INTREA(ROBSAR(IADEB+NCMOCH))
          IITY    = KBITLU(IOCH,1,10)
          ZLAT    = ROBSAR(IADEB+NCMLAT) * RDEGREES
          ZLON    = ROBSAR(IADEB+NCMLON) * RDEGREES
          WRITE (CLLAT(2:11),'(F10.5)') ZLAT
          WRITE (CLLON(2:11),'(F10.5)') ZLON
          IDAT    = INTREA(ROBSAR(IADEB+NCMDAT))
          IETM    = INTREA(ROBSAR(IADEB+NCMETM))
          ISTD    = INTREA(ROBSAR(IADEB+NCMSTD))
          INBW    = INTREA(ROBSAR(IADEB+NCMNLV))
          IAMEND  = KBITLU(ISTD,1,4)
          IDATETM = IDAT*1000000 + IETM
          WRITE (CLETM( 3:16),'(I14)') IDATETM
          CLINDIC( 3: 3) = CHAR( INT(ROBSAR(IADEB+NCMSID )) )
          CLINDIC( 4: 4) = CHAR( INT(ROBSAR(IADEB+NCMSID2)) )
          CLINDIC( 5: 5) = CHAR( INT(ROBSAR(IADEB+NCMSID3)) )
          CLINDIC( 6: 6) = CHAR( INT(ROBSAR(IADEB+NCMSID4)) )
          CLINDIC( 7: 7) = CHAR( INT(ROBSAR(IADEB+NCMSID5)) )
          CLINDIC( 8: 8) = CHAR( INT(ROBSAR(IADEB+NCMSID6)) )
          CLINDIC( 9: 9) = CHAR( INT(ROBSAR(IADEB+NCMSID7)) )
          CLINDIC(10:10) = CHAR( INT(ROBSAR(IADEB+NCMSID8)) )

          IF ( IOTP.EQ.NSATOB ) THEN
            IOCH = INTREA(ROBSAR(IADEB+NCMOCH))
            IMMV = KBITLU(IOCH,21,6)
            IF ( IMMV.LT.1 .OR. IMMV.GT.4 ) IMMV = 0
            CLINDIC( 3: 3) = CLINDIC( 8: 8)
            CLINDIC( 4: 4) = CLINDIC( 9: 9)
            CLINDIC( 5: 5) = CLINDIC(10:10)
            CLINDIC( 6: 6) = '0'
            WRITE (CLINDIC( 7: 7),'(I1)') IMMV
            CLINDIC( 8: 8) = ' '
            CLINDIC( 9: 9) = ' '
            CLINDIC(10:10) = ' '
          ELSEIF ( IOTP.EQ.NSATEM ) THEN
            IOCH = INTREA(ROBSAR(IADEB+NCMOCH))
            IINV = KBITLU(IOCH,11,10)
            INUA = KBITLU(IOCH,21,6)
            CLINDIC( 3: 3) = CLINDIC( 8: 8)
            CLINDIC( 4: 4) = CLINDIC( 9: 9)
            CLINDIC( 5: 5) = CLINDIC(10:10)
            IF ( CLINDIC( 5: 5).EQ.'9' ) CLINDIC( 5: 5) = '8'
            WRITE (CLINDIC( 6: 6),'(I1)') IINV
            WRITE (CLINDIC( 7: 7),'(I1)') INUA
            CLINDIC( 8: 8) = ' '
            CLINDIC( 9: 9) = ' '
            CLINDIC(10:10) = ' '
          ENDIF

!  - 3.1 -  traitement des categories NSYNOP, NAIREP, NSATOB et NDRIBU

          IF ( IOTP.EQ.NSYNOP .OR. IOTP.EQ.NAIREP .OR.
     &         IOTP.EQ.NSATOB .OR. IOTP.EQ.NDRIBU      ) THEN

            ICQ   = 99
            ILELA = -1

            ZNIVP = RMDI

            DO JW = 1 , INBW
              ID      = IADEB + ICMHLN + (JW-1) * ICMBLN
              IVNM    = INTREA(ROBSAR(ID+NCMVNM))
              IFLG    = INTREA(ROBSAR(ID+NCMFLG))
              IDSTA   = INTREA(ROBSAR(ID+NCMDSTA))
              ICQFIN1 = KBITLU(IFLG,NCQFCO,4)
              ICQFIN2 = KBITLU(IFLG,NCQVCO,4)
              ICQFIN3 = KBITLU(IFLG,NCQKCO,4)
              ICQFIN4 = KBITLU(IFLG,NCQECO,4)
              ICQUTI1 = KBITLU(IDSTA,1,1)
              ICQUTI2 = KBITLU(IDSTA,2,1)
              ICQU2   = KBITLU(IDSTA,4,1)
              IF ( ICQFIN1.EQ.8 ) THEN
                ICQF1 = 1
              ELSEIF ( ICQFIN1.EQ.4 ) THEN
                ICQF1 = 2
              ELSEIF ( ICQFIN1.EQ.1 ) THEN
                ICQF1 = 3
              ELSE
                ICQF1 = 0
              ENDIF
              IF ( ICQFIN2.EQ.8 ) THEN
                ICQF2 = 1
              ELSEIF ( ICQFIN2.EQ.4 ) THEN
                ICQF2 = 2
              ELSEIF ( ICQFIN2.EQ.2 ) THEN
                ICQF2 = 3
              ELSEIF ( ICQFIN2.EQ.1 ) THEN
                ICQF2 = 4
              ELSE
                ICQF2 = 0
              ENDIF
              IF ( ICQFIN3.EQ.8 ) THEN
                ICQF3 = 1
              ELSEIF ( ICQFIN3.EQ.4 ) THEN
                ICQF3 = 2
              ELSEIF ( ICQFIN3.EQ.2 ) THEN
                ICQF3 = 3
              ELSEIF ( ICQFIN3.EQ.1 ) THEN
                ICQF3 = 4
              ELSE
                ICQF3 = 0
              ENDIF
              IF ( ICQFIN4.EQ.8 ) THEN
                ICQF4 = 1
              ELSEIF ( ICQFIN4.EQ.4 ) THEN
                ICQF4 = 2
              ELSEIF ( ICQFIN4.EQ.2 ) THEN
                ICQF4 = 3
              ELSEIF ( ICQFIN4.EQ.1 ) THEN
                ICQF4 = 4
              ELSE
                ICQF4 = 0
              ENDIF
              IF ( ICQUTI1+ICQUTI2.EQ.0 ) THEN
                ICQU1 = 0
              ELSEIF ( ICQUTI1.EQ.1 ) THEN
                ICQU1 = 2
              ELSEIF ( ICQUTI2.EQ.1 ) THEN
                ICQU1 = 1
              ELSE
                ICQU1 = 0
              ENDIF
              ICQ(IPOS1(IOTP,IVNM))   = ICQF1*1000 + ICQF2*100 +
     &                                  ICQF3*10   + ICQF4 
              ILELA(IPOS1(IOTP,IVNM)) = 0
              ICQ(IPOS2(IOTP,IVNM))   = ICQU2*10 + ICQU1
              ILELA(IPOS2(IOTP,IVNM)) = 0

              IF ( IVNM.EQ.NVNUMB(34) .AND. IOTP.EQ.NSYNOP .AND.
     &             ILELA(16).EQ.0 ) THEN
                ICQ(15)   = NINT(ROBSAR(ID+NCMPRL)) / 3600
                ILELA(15) = 0
              ELSEIF ( IOTP.EQ.NSATOB .AND. ZNIVP.EQ.RMDI ) THEN
                ZNIVP     = ROBSAR(ID+NCMPPP)
                ICQ(2)    = NINT(ZNIVP)
                ILELA(2)  = 0
              ENDIF
            ENDDO

            IF ( IOTP.EQ.NSATOB ) THEN
              ICQ(1)    = KBITLU(ISTD,5,4)
              ILELA(1)  = 0
              IDD1      = 3
              IDD2      = 5
              IFF1      = 4
              IFF2      = 6
            ELSE
              IDD1      = 1
              IDD2      = 3
              IFF1      = 2
              IFF2      = 4
            ENDIF

            IF ( ILELA(IDD1)+ILELA(IDD2).EQ.0 ) THEN
              ICQ(IDD1) = MIN( ICQ(IDD1) , ICQ(IDD2) )
              ICQ(IDD2) = ICQ(IDD1)
            ELSE
              ICQ(IDD1)   = 99
              ICQ(IDD2)   = 99
              ILELA(IDD1) = -1
              ILELA(IDD2) = -1
            ENDIF

            IF ( ILELA(IFF1)+ILELA(IFF2).EQ.0 ) THEN
              ICQ(IFF1) = MAX( ICQ(IFF1) , ICQ(IFF2) )
              ICQ(IFF2) = ICQ(IFF2)
            ELSE
              ICQ(IFF1)   = 99
              ICQ(IFF2)   = 99
              ILELA(IFF1) = -1
              ILELA(IFF2) = -1
            ENDIF

            IF ( ICECR(JTM).EQ.0 ) THEN
              ICECR(JTM) = 1
              WRITE (INUNICQ,*) CLFLAG,CLMESB,CLDATE,INBART
            ENDIF

            INBECR(JTM) = INBECR(JTM) + 1
            IF ( INBECR(JTM).LE.INBART )  WRITE (INUNICQ,*)
     &              CLLAT,CLLON,CLETM,CLINDIC,IAMEND,ICQ,ILELA

!  - 3.2 -  traitement de la categorie NTEMP

          ELSEIF ( IOTP.EQ.NTEMP ) THEN

            ILEPLIN = 0
            ZNIVP   = RMDI

            DO JW = 1 , INBW
              ID     = IADEB + ICMHLN + (JW-1) * ICMBLN
              IVNM   = INTREA(ROBSAR(ID+NCMVNM))
              ZPRL   = ROBSAR(ID+NCMPRL)
              IF ( ZPRL.EQ.RMDI ) ZPRL = ROBSAR(ID+NCMPPP)

              IF ( ZPRL.NE.ZNIVP ) THEN
                IF ( ILEPLIN.EQ.1 ) THEN
                  ICQ(1)   = ZNIVP
                  ILELA(1) = 0
                  IF ( ILELA(2)+ILELA(4).EQ.0 )THEN
                    ICQ(2) = MIN( ICQ(2) , ICQ(4) )
                    ICQ(4) = ICQ(2)
                  ELSE
                    ICQ(2)   = 99
                    ICQ(4)   = 99
                    ILELA(2) = -1
                    ILELA(4) = -1
                  ENDIF

                  IF ( ILELA(3)+ILELA(5).EQ.0 ) THEN
                    ICQ(3) = MAX( ICQ(3) , ICQ(5) )
                    ICQ(5) = ICQ(3)
                  ELSE
                    ICQ(3)   = 99
                    ICQ(5)   = 99
                    ILELA(3) = -1
                    ILELA(5) = -1
                  ENDIF

                  IF ( ICECR(JTM).EQ.0 ) THEN
                    ICECR(JTM) = 1
                    WRITE (INUNICQ,*) CLFLAG,CLMESB,CLDATE,INBART
                  ENDIF

                  INBECR(JTM) = INBECR(JTM) + 1
                  IF ( INBECR(JTM).LE.INBART )  WRITE (INUNICQ,*)
     &                    CLLAT,CLLON,CLETM,CLINDIC,IAMEND,ICQ,ILELA
                ENDIF

                ICQ   = 99
                ILELA = -1
                ILEPLIN = 0
                ZNIVP   = ZPRL
              ENDIF

              IVNM    = INTREA(ROBSAR(ID+NCMVNM))
              ILEPLIN = 1
              IFLG    = INTREA(ROBSAR(ID+NCMFLG))
              IDSTA   = INTREA(ROBSAR(ID+NCMDSTA))
              ICQFIN1 = KBITLU(IFLG,NCQFCO,4)
              ICQFIN2 = KBITLU(IFLG,NCQVCO,4)
              ICQFIN3 = KBITLU(IFLG,NCQKCO,4)
              ICQFIN4 = KBITLU(IFLG,NCQECO,4)
              ICQUTI1 = KBITLU(IDSTA,1,1)
              ICQUTI2 = KBITLU(IDSTA,2,1)
              ICQU2   = KBITLU(IDSTA,4,1)
              IF ( ICQFIN1.EQ.8 ) THEN
                ICQF1 = 1
              ELSEIF ( ICQFIN1.EQ.4 ) THEN
                ICQF1 = 2
              ELSEIF ( ICQFIN1.EQ.1 ) THEN
                ICQF1 = 3
              ELSE
                ICQF1 = 0
              ENDIF
              IF ( ICQFIN2.EQ.8 ) THEN
                ICQF2 = 1
              ELSEIF ( ICQFIN2.EQ.4 ) THEN
                ICQF2 = 2
              ELSEIF ( ICQFIN2.EQ.2 ) THEN
                ICQF2 = 3
              ELSEIF ( ICQFIN2.EQ.1 ) THEN
                ICQF2 = 4
              ELSE
                ICQF2 = 0
              ENDIF
              IF ( ICQFIN3.EQ.8 ) THEN
                ICQF3 = 1
              ELSEIF ( ICQFIN3.EQ.4 ) THEN
                ICQF3 = 2
              ELSEIF ( ICQFIN3.EQ.2 ) THEN
                ICQF3 = 3
              ELSEIF ( ICQFIN3.EQ.1 ) THEN
                ICQF3 = 4
              ELSE
                ICQF3 = 0
              ENDIF
              IF ( ICQFIN4.EQ.8 ) THEN
                ICQF4 = 1
              ELSEIF ( ICQFIN4.EQ.4 ) THEN
                ICQF4 = 2
              ELSEIF ( ICQFIN4.EQ.2 ) THEN
                ICQF4 = 3
              ELSEIF ( ICQFIN4.EQ.1 ) THEN
                ICQF4 = 4
              ELSE
                ICQF4 = 0
              ENDIF
              IF ( ICQUTI1+ICQUTI2.EQ.0 ) THEN
                ICQU1 = 0
              ELSEIF ( ICQUTI1.EQ.1 ) THEN
                ICQU1 = 2
              ELSEIF ( ICQUTI2.EQ.1 ) THEN
                ICQU1 = 1
              ELSE
                ICQU1 = 0
              ENDIF
              ICQ(IPOS1(IOTP,IVNM))   = ICQF1*1000 + ICQF2*100 +
     &                                  ICQF3*10   + ICQF4 
              ILELA(IPOS1(IOTP,IVNM)) = 0
              ICQ(IPOS2(IOTP,IVNM))   = ICQU2*10 + ICQU1
              ILELA(IPOS2(IOTP,IVNM)) = 0
            ENDDO

            IF ( ILEPLIN.EQ.1 ) THEN
              ICQ(1)   = ZNIVP
              ILELA(1) = 0

              IF ( ILELA(2)+ILELA(4).EQ.0 ) THEN
                ICQ(2) = MIN( ICQ(2) , ICQ(4) )
                ICQ(4) = ICQ(2)
              ELSE
                ICQ(2)   = 99
                ICQ(4)   = 99
                ILELA(2) = -1
                ILELA(4) = -1
              ENDIF

              IF ( ILELA(3)+ILELA(5).EQ.0 ) THEN
                ICQ(3) = MAX( ICQ(3) , ICQ(5) )
                ICQ(5) = ICQ(3)
              ELSE
                ICQ(3)   = 99
                ICQ(5)   = 99
                ILELA(3) = -1
                ILELA(5) = -1
              ENDIF

              IF ( ICECR(JTM).EQ.0 ) THEN
                ICECR(JTM) = 1
                WRITE (INUNICQ,*) CLFLAG,CLMESB,CLDATE,INBART
              ENDIF

              INBECR(JTM) = INBECR(JTM) + 1
              IF ( INBECR(JTM).LE.INBART ) WRITE (INUNICQ,*)
     &                CLLAT,CLLON,CLETM,CLINDIC,IAMEND,ICQ,ILELA
              ILEPLIN = 0
            ENDIF

!  - 3.3 -  traitement de la categorie NPILOT

          ELSEIF ( IOTP.EQ.NPILOT ) THEN

            ILEPLIN = 0
            ZNIVP   = RMDI
            ICODP   = NMDI

            DO JW = 1 , INBW
              ID   = IADEB + ICMHLN + (JW-1) * ICMBLN
              IVNM = INTREA(ROBSAR(ID+NCMVNM))
              ZPRL = ROBSAR(ID+NCMPRL)
              IFLG = INTREA(ROBSAR(ID+NCMFLG))

              IF ( ZPRL.NE.ZNIVP ) THEN
                IF ( ILEPLIN.EQ.1 ) THEN
                  IF ( ICODP.GE.5 .AND. ICODP.LE.9 ) THEN
                    ICQ(1)   = 0
                    ICQ(2)   = ZNIVP
                  ELSE
                    ICQ(1)   = ZNIVP
                    ICQ(2)   = 0
                  ENDIF

                  ILELA(1) = 0
                  ILELA(2) = 0

                  IF ( ILELA(2)+ILELA(4).EQ.0 ) THEN
                    ICQ(3) = MIN( ICQ(3) , ICQ(5) )
                    ICQ(5) = ICQ(3)
                  ELSE
                    ICQ(3)   = 99
                    ICQ(5)   = 99
                    ILELA(3) = -1
                    ILELA(5) = -1
                  ENDIF

                  IF ( ILELA(4)+ILELA(6).EQ.0 ) THEN
                    ICQ(4) = MAX( ICQ(4) , ICQ(6) )
                    ICQ(6) = ICQ(4)
                  ELSE
                    ICQ(4)   = 99
                    ICQ(6)   = 99
                    ILELA(4) = -1
                    ILELA(6) = -1
                  ENDIF

                  IF ( ICECR(JTM).EQ.0 ) THEN
                    ICECR(JTM) = 1
                    WRITE (INUNICQ,*) CLFLAG,CLMESB,CLDATE,INBART
                  ENDIF

                  INBECR(JTM) = INBECR(JTM) + 1
                  IF ( INBECR(JTM).LE.INBART )  WRITE (INUNICQ,*)
     &                    CLLAT,CLLON,CLETM,CLINDIC,IAMEND,ICQ,ILELA
                ENDIF

                ICQ   = 99
                ILELA = -1
                ILEPLIN = 0
                ZNIVP   = ZPRL
                ICODP   = IFLG
              ENDIF

              IVNM    = INTREA(ROBSAR(ID+NCMVNM))
              ILEPLIN = 1
              IFLG    = INTREA(ROBSAR(ID+NCMFLG))
              IDSTA   = INTREA(ROBSAR(ID+NCMDSTA))
              ICQFIN1 = KBITLU(IFLG,NCQFCO,4)
              ICQFIN2 = KBITLU(IFLG,NCQVCO,4)
              ICQFIN3 = KBITLU(IFLG,NCQKCO,4)
              ICQFIN4 = KBITLU(IFLG,NCQECO,4)
              ICQUTI1 = KBITLU(IDSTA,1,1)
              ICQUTI2 = KBITLU(IDSTA,2,1)
              ICQU2   = KBITLU(IDSTA,4,1)
              IF ( ICQFIN1.EQ.8 ) THEN
                ICQF1 = 1
              ELSEIF ( ICQFIN1.EQ.4 ) THEN
                ICQF1 = 2
              ELSEIF ( ICQFIN1.EQ.1 ) THEN
                ICQF1 = 3
              ELSE
                ICQF1 = 0
              ENDIF
              IF ( ICQFIN2.EQ.8 ) THEN
                ICQF2 = 1
              ELSEIF ( ICQFIN2.EQ.4 ) THEN
                ICQF2 = 2
              ELSEIF ( ICQFIN2.EQ.2 ) THEN
                ICQF2 = 3
              ELSEIF ( ICQFIN2.EQ.1 ) THEN
                ICQF2 = 4
              ELSE
                ICQF2 = 0
              ENDIF
              IF ( ICQFIN3.EQ.8 ) THEN
                ICQF3 = 1
              ELSEIF ( ICQFIN3.EQ.4 ) THEN
                ICQF3 = 2
              ELSEIF ( ICQFIN3.EQ.2 ) THEN
                ICQF3 = 3
              ELSEIF ( ICQFIN3.EQ.1 ) THEN
                ICQF3 = 4
              ELSE
                ICQF3 = 0
              ENDIF
              IF ( ICQFIN4.EQ.8 ) THEN
                ICQF4 = 1
              ELSEIF ( ICQFIN4.EQ.4 ) THEN
                ICQF4 = 2
              ELSEIF ( ICQFIN4.EQ.2 ) THEN
                ICQF4 = 3
              ELSEIF ( ICQFIN4.EQ.1 ) THEN
                ICQF4 = 4
              ELSE
                ICQF4 = 0
              ENDIF
              IF ( ICQUTI1+ICQUTI2.EQ.0 ) THEN
                ICQU1 = 0
              ELSEIF ( ICQUTI1.EQ.1 ) THEN
                ICQU1 = 2
              ELSEIF ( ICQUTI2.EQ.1 ) THEN
                ICQU1 = 1
              ELSE
                ICQU1 = 0
              ENDIF
              ICQ(IPOS1(IOTP,IVNM))   = ICQF1*1000 + ICQF2*100 +
     &                                  ICQF3*10   + ICQF4 
              ILELA(IPOS1(IOTP,IVNM)) = 0
              ICQ(IPOS2(IOTP,IVNM))   = ICQU2*10 + ICQU1
              ILELA(IPOS2(IOTP,IVNM)) = 0
            ENDDO

            IF ( ILEPLIN.EQ.1 ) THEN
              IF ( ICODP.GE.5 .AND. ICODP.LE.9 ) THEN
                ICQ(1)   = 0
                ICQ(2)   = ZNIVP
              ELSE
                ICQ(1)   = ZNIVP
                ICQ(2)   = 0
              ENDIF

              ILELA(1) = 0
              ILELA(2) = 0

              IF ( ILELA(3)+ILELA(5).EQ.0 ) THEN
                ICQ(3) = MIN( ICQ(3) , ICQ(5) )
                ICQ(5) = ICQ(3)
              ELSE
                ICQ(3)   = 99
                ICQ(5)   = 99
                ILELA(3) = -1
                ILELA(5) = -1
              ENDIF

              IF ( ILELA(4)+ILELA(6).EQ.0 ) THEN
                ICQ(4) = MAX( ICQ(4) , ICQ(6) )
                ICQ(6) = ICQ(4)
              ELSE
                ICQ(4)   = 99
                ICQ(6)   = 99
                ILELA(4) = -1
                ILELA(6) = -1
              ENDIF

              IF ( ICECR(JTM).EQ.0 ) THEN
                ICECR(JTM) = 1
                WRITE (INUNICQ,*) CLFLAG,CLMESB,CLDATE,INBART
              ENDIF

              INBECR(JTM) = INBECR(JTM) + 1
              IF ( INBECR(JTM).LE.INBART ) WRITE (INUNICQ,*)
     &                CLLAT,CLLON,CLETM,CLINDIC,IAMEND,ICQ,ILELA
              ILEPLIN = 0
            ENDIF

!  - 3.4 -  traitement de la categorie NSATEM

! SATEM 500 km

          ELSEIF ( IOTP.EQ.NSATEM .AND. IITY.EQ.NSTMCD ) THEN
            IWSTM = NMDI
            INNBW = 0
            INBCZ = 0
            IADNW = 0

            DO JW = 1 , INBW
              IADOW = IADEB + ICMHLN + (JW-1)*ICMBLN

              IF ( INTREA(ROBSAR(IADOW+NCMVNM)).NE.NVNUMB(4) ) THEN
                ZOBS(IADNW+ICMVNM) = ROBSAR(IADOW+NCMVNM)
                ZOBS(IADNW+ICMPRL) = ROBSAR(IADOW+NCMPRL)
                ZOBS(IADNW+ICMPPP) = ROBSAR(IADOW+NCMPPP)
                ZOBS(IADNW+ICMFLG) = ROBSAR(IADOW+NCMFLG)
                INNBW = INNBW + 1
                IADNW = IADNW + ICMLBO
              ELSE
                IPH   = NINT( ROBSAR(IADOW+NCMPPP) )
                IPB   = NINT( ROBSAR(IADOW+NCMPRL) )
                INBCZ = 1

                IF ( IPH.EQ.70000 ) THEN

                  IF ( IPB.GT.85000 ) THEN
                    INBCZ    = 2
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 85000.
                    ZPBDZ(2) = 85000.
                    ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                  ELSE
                    INBCZ    = 1
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                  ENDIF

                ELSEIF ( IPH.EQ.50000 ) THEN
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)

                ELSEIF ( IPH.EQ.30000 ) THEN

                  IF ( IPB.GT.40000 ) THEN
                    INBCZ    = 2
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 40000.
                    ZPBDZ(2) = 40000.
                    ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                  ELSE
                    INBCZ    = 1
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                  ENDIF

                ELSEIF ( IPH.EQ.10000 ) THEN

                  IF ( IPB.GT.25000 ) THEN
                    INBCZ    = 4
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 25000.
                    ZPBDZ(2) = 25000.
                    ZPHDZ(2) = 20000.
                    ZPBDZ(3) = 20000.
                    ZPHDZ(3) = 15000.
                    ZPBDZ(4) = 15000.
                    ZPHDZ(4) = ROBSAR(IADOW+NCMPPP)
                  ELSEIF ( IPB.GT.25000 ) THEN
                    INBCZ    = 3
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 20000.
                    ZPBDZ(2) = 20000.
                    ZPHDZ(2) = 15000.
                    ZPBDZ(3) = 15000.
                    ZPHDZ(3) = ROBSAR(IADOW+NCMPPP)
                  ELSEIF ( IPB.GT.15000 ) THEN
                    INBCZ    = 2
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 15000.
                    ZPBDZ(2) = 15000.
                    ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                  ELSE
                    INBCZ    = 1
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                  ENDIF

                ELSEIF ( IPH.EQ.5000 ) THEN

                  IF ( IPB.GT.7000 ) THEN
                    INBCZ    = 2
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 7000.
                    ZPBDZ(2) = 7000.
                    ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                  ELSE
                    INBCZ    = 1
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                  ENDIF

                ELSEIF ( IPH.EQ.3000 ) THEN
                  INBCZ    = 1
                  ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                  ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)

                ELSEIF ( IPH.EQ.1000 ) THEN

                  IF ( IPB.GT.2000 ) THEN
                    INBCZ    = 2
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = 2000.
                    ZPBDZ(2) = 2000.
                    ZPHDZ(2) = ROBSAR(IADOW+NCMPPP)
                  ELSE
                    INBCZ    = 1
                    ZPBDZ(1) = ROBSAR(IADOW+NCMPRL)
                    ZPHDZ(1) = ROBSAR(IADOW+NCMPPP)
                  ENDIF

                ENDIF

                DO JC = 1 , INBCZ
                  ZOBS(IADNW+ICMVNM) = ROBSAR(IADOW+NCMVNM)
                  ZOBS(IADNW+ICMPRL) = ZPBDZ(JC)
                  ZOBS(IADNW+ICMPPP) = ZPHDZ(JC)
                  ZOBS(IADNW+ICMFLG) = ROBSAR(IADOW+NCMFLG)
                  INNBW = INNBW + 1
                  IADNW = IADNW + ICMLBO
                ENDDO

              ENDIF

            ENDDO

            DO JW = 1 , INNBW
              IF ( IWSTM(JW).EQ.1 ) CYCLE
              ICQ      = 99
              ILELA    = -1
              ID       = (JW-1) * ICMLBO
              IVNM     = INTREA(ZOBS(ID+ICMVNM))
              IFLG     = INTREA(ZOBS(ID+ICMFLG))
              ICQ(1)   = KBITLU(ISTD,5,4)
              ILELA(1) = 0
              ICQ(2)   = NINT( ZOBS(ID+ICMPRL) )
              ILELA(2) = 0
              ICQ(3)   = NINT( ZOBS(ID+ICMPPP) )
              ILELA(3) = 0
              IDSTA    = INTREA(ROBSAR(ID+NCMDSTA))
              ICQFIN1  = KBITLU(IFLG,NCQFCO,4)
              ICQFIN2  = KBITLU(IFLG,NCQVCO,4)
              ICQFIN3  = KBITLU(IFLG,NCQKCO,4)
              ICQFIN4  = KBITLU(IFLG,NCQECO,4)
              ICQUTI1  = KBITLU(IDSTA,1,1)
              ICQUTI2  = KBITLU(IDSTA,2,1)
              ICQU2    = KBITLU(IDSTA,4,1)
              IF ( ICQFIN1.EQ.8 ) THEN
                ICQF1 = 1
              ELSEIF ( ICQFIN1.EQ.4 ) THEN
                ICQF1 = 2
              ELSEIF ( ICQFIN1.EQ.1 ) THEN
                ICQF1 = 3
              ELSE
                ICQF1 = 0
              ENDIF
              IF ( ICQFIN2.EQ.8 ) THEN
                ICQF2 = 1
              ELSEIF ( ICQFIN2.EQ.4 ) THEN
                ICQF2 = 2
              ELSEIF ( ICQFIN2.EQ.2 ) THEN
                ICQF2 = 3
              ELSEIF ( ICQFIN2.EQ.1 ) THEN
                ICQF2 = 4
              ELSE
                ICQF2 = 0
              ENDIF
              IF ( ICQFIN3.EQ.8 ) THEN
                ICQF3 = 1
              ELSEIF ( ICQFIN3.EQ.4 ) THEN
                ICQF3 = 2
              ELSEIF ( ICQFIN3.EQ.2 ) THEN
                ICQF3 = 3
              ELSEIF ( ICQFIN3.EQ.1 ) THEN
                ICQF3 = 4
              ELSE
                ICQF3 = 0
              ENDIF
              IF ( ICQFIN4.EQ.8 ) THEN
                ICQF4 = 1
              ELSEIF ( ICQFIN4.EQ.4 ) THEN
                ICQF4 = 2
              ELSEIF ( ICQFIN4.EQ.2 ) THEN
                ICQF4 = 3
              ELSEIF ( ICQFIN4.EQ.1 ) THEN
                ICQF4 = 4
              ELSE
                ICQF4 = 0
              ENDIF
              IF ( ICQUTI1+ICQUTI2.EQ.0 ) THEN
                ICQU1 = 0
              ELSEIF ( ICQUTI1.EQ.1 ) THEN
                ICQU1 = 2
              ELSEIF ( ICQUTI2.EQ.1 ) THEN
                ICQU1 = 1
              ELSE
                ICQU1 = 0
              ENDIF
              ICQ(IPOS1(IOTP,IVNM))   = ICQF1*1000 + ICQF2*100 +
     &                                  ICQF3*10   + ICQF4 
              ILELA(IPOS1(IOTP,IVNM)) = 0
              ICQ(IPOS2(IOTP,IVNM))   = ICQU2*10 + ICQU1
              ILELA(IPOS2(IOTP,IVNM)) = 0

              IPBI = ICQ(2)
              IPHI = ICQ(3)

              JW1 = JW+1
              DO JWG = JW1 , INNBW
                IF ( IWSTM(JWG).EQ.1 ) CYCLE
                IDD     = (JWG-1) * ICMLBO
                IPB     = NINT( ZOBS(IDD+ICMPRL) )
                IPH     = NINT( ZOBS(IDD+ICMPPP) )
                IF ( IPB.EQ.IPBI .AND. IPH.EQ.IPHI ) THEN
                  IDVNM   = INTREA(ZOBS(IDD+ICMVNM))
                  IDFLG   = INTREA(ZOBS(IDD+ICMFLG))
                  IDDSTA  = INTREA(ZOBS(IDD+NCMDSTA))
                  IFIN1   = KBITLU(IDFLG,NCQFCO,4)
                  IFIN2   = KBITLU(IDFLG,NCQVCO,4)
                  IFIN3   = KBITLU(IDFLG,NCQKCO,4)
                  IFIN4   = KBITLU(IDFLG,NCQECO,4)
                  ICQUTI1 = KBITLU(IDDSTA,1,1)
                  ICQUTI2 = KBITLU(IDDSTA,2,1)
                  ICQU2   = KBITLU(IDDSTA,4,1)
                  IF ( IFIN1.EQ.8 ) THEN
                    ICQF1 = 1
                  ELSEIF ( IFIN1.EQ.4 ) THEN
                    ICQF1 = 2
                  ELSEIF ( IFIN1.EQ.1 ) THEN
                    ICQF1 = 3
                  ELSE
                    ICQF1 = 0
                  ENDIF
                  IF ( IFIN2.EQ.8 ) THEN
                    ICQF2 = 1
                  ELSEIF ( IFIN2.EQ.4 ) THEN
                    ICQF2 = 2
                  ELSEIF ( IFIN2.EQ.2 ) THEN
                    ICQF2 = 3
                  ELSEIF ( IFIN2.EQ.1 ) THEN
                    ICQF2 = 4
                  ELSE
                    ICQF2 = 0
                  ENDIF
                  IF ( IFIN3.EQ.8 ) THEN
                    ICQF3 = 1
                  ELSEIF ( IFIN3.EQ.4 ) THEN
                    ICQF3 = 2
                  ELSEIF ( IFIN3.EQ.2 ) THEN
                    ICQF3 = 3
                  ELSEIF ( IFIN3.EQ.1 ) THEN
                    ICQF3 = 4
                  ELSE
                    ICQF3 = 0
                  ENDIF
                  IF ( IFIN4.EQ.8 ) THEN
                    ICQF4 = 1
                  ELSEIF ( IFIN4.EQ.4 ) THEN
                    ICQF4 = 2
                  ELSEIF ( IFIN4.EQ.2 ) THEN
                    ICQF4 = 3
                  ELSEIF ( IFIN4.EQ.1 ) THEN
                    ICQF4 = 4
                  ELSE
                    ICQF4 = 0
                  ENDIF
                  IF ( ICQUTI1+ICQUTI2.EQ.0 ) THEN
                    ICQU1 = 0
                  ELSEIF ( ICQUTI1.EQ.1 ) THEN
                    ICQU1 = 2
                  ELSEIF ( ICQUTI2.EQ.1 ) THEN
                    ICQU1 = 1
                  ELSE
                    ICQU1 = 0
                  ENDIF
                  ICQ(IPOS1(IOTP,IDVNM))   = ICQF1*1000 + ICQF2*100 +
     &                                       ICQF3*10   + ICQF4
                  ILELA(IPOS1(IOTP,IDVNM)) = 0
                  ICQ(IPOS2(IOTP,IDVNM))   = ICQU2*10 + ICQU1
                  ILELA(IPOS2(IOTP,IDVNM)) = 0
                  IWSTM(JWG) = 1
                ENDIF

              ENDDO

              IF ( ICECR(JTM).EQ.0 ) THEN
                ICECR(JTM) = 1
                WRITE (INUNICQ,*) CLFLAG,CLMESB,CLDATE,INBART
              ENDIF

              INBECR(JTM) = INBECR(JTM) + 1
              IF ( INBECR(JTM).LE.INBART ) WRITE (INUNICQ,*)
     &                CLLAT,CLLON,CLETM,CLINDIC,IAMEND,ICQ,ILELA
              IWSTM(JW) = 1
            ENDDO

          ENDIF

!  - 3.5 -  fin des boucles sur les obs. et les types d'obs.

        ENDDO

      ENDDO

!-----------------------------------------------------------------------
!  - 4 -  Fermeture du fichier et impressions recapitulatives
!         ---------------------------------------------------

      WRITE (NULOUT,505) IDATE,IHEURE

      DO JTM = 1 , INBTM
        IF ( INBMT(JTM).EQ.0 ) CYCLE
        CLBOUT = '       '
        INBART = INBMTB(JTM)
        IF ( INBMTB(JTM).EQ.0 ) INBART = INBMT(JTM)
        IF ( INBECR(JTM).NE.INBART ) CLBOUT='<----00'
        WRITE (NULOUT,506) CLMES(JTM),INBMT(JTM),INBART,
     &                     INBECR(JTM),CLBOUT
      ENDDO

      WRITE (NULOUT,507)

 402  CLOSE(INUNICQ)

!-----------------------------------------------------------------------
!  - 5 -  Formats
!         -------

 501  FORMAT(//,'  *************************************************',
     &       '****************************************',/,'  *  Cons',
     &       'titution du fichier pour la recopie des codes qualite ',
     &       'dans la BDM  (s/p CAFLGO)  *',/,'  *******************',
     &       '******************************************************',
     &       '****************',/)
 503  FORMAT(' Fin de CAFLGO sans creation du fichier ',/,'     date',
     &       '          : ',I8,'         heure : ',I8,/,'     nombre',
     &       ' d''obs. : ',I8,/)
 504  FORMAT(' Probleme lors de l''ouverture du fichier d''unite log',
     &       'ique ',I2,'   code reponse : ',I14,//,' Fin de CAFLGO ',
     &       'sans creation du fichier ',/)
 505  FORMAT(' Creation du fichier realisee avec succes ',/,'     da',
     &       'te          : ',I8,'         heure : ',I8,//,
     &       '                    nb messages    nb articles.   nb a',
     &       'rticles ',/,'                                    atten',
     &       'dus     significatifs ',/)
 506  FORMAT('   ',A15,I10,2X,I12,3X,I12,9X,A7)
 507  FORMAT(/)

!-----------------------------------------------------------------------
 600  CONTINUE

      RETURN
      END SUBROUTINE CAFLGO
