      SUBROUTINE CAVISO( KSY , KAI , KSB , KDR , KTP , KPL , KST , KOD )
!-----------------------------------------------------------------------
!     CAVISO : Visualisation des observations
!     ------
!   auteur       : Ph. Caille   01/92
!   modification : Ph. Caille   04/96  passage du CMAFOC au CMAFOC
!-----------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
      USE PARDIMO  , ONLY : JPNOTP
      USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES
      USE YOMCST   , ONLY : RG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMONM   ,NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,
     &            NCMNLV   ,NCMBOX   ,NCMSID   ,NCMSID2  ,NCMSID3  ,
     &            NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,NCMSID8  ,
     &            NCMLAT   ,NCMLON   ,NCMALT   ,NCMTLA   ,NCMSTD
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMRDFL  ,NCMFLG   ,NCMPPP   ,
     &            NCMPRL   ,NCMVAR   ,NCMOMN   ,NCMOMF   ,NCMFOE   ,
     &            NCMFGE   ,NCMFGC1  ,NCMFGC2  ,NCMRBPIO
      USE YOMCOCTP , ONLY : NAIREP   ,NSATOB   ,NSATEM
      USE YOMVNMB  , ONLY : NVNUMB
      USE QAKEKI   , ONLY : NDBPAF   ,NDBPACQ  ,NDBPAACQ ,NDBPAAU  ,
     &            NCQFCO   ,NCQFPC   ,NCQFPI   ,NCQFIN   ,NCQECO   ,
     &            NCQEPC   ,NCQEPI   ,NCQEIN   ,NCQKCO   ,NCQKPC   ,
     &            NCQKPI   ,NCQKIN   ,NCLNCO   ,NCLNPC   ,NCLNPI   ,
     &            NCLNIN   ,NCUPS    ,NCUUVT   ,NCUHU    ,NCUT2M   ,
     &            NCUH2M   ,NCUV10   ,NCURR    ,NCUSST

#ifdef DOC
!  But : visualisation des tableaux d'observations
!  ---
!  Sequence d'appel     : CALL CAVISO( KSY , KAI , KSB , KDR , KTP
!  ----------------                    KPL , KST , KOD )
!  Arguments d'entree   :
!  ------------------
!    K..    : nombre d'observations du type considere a imprimer
!    KOD    : = 0 impression de l'observation telle qu'elle
!               1 impression apres modification de certaines unites

!  Arguments de sortie  : impressions
!  -------------------
!  Sous-programme amont : a la demande
!  --------------------
!  Sous-programmes aval :
!  --------------------
!  COMMON utilises      : QAPADO
!  ---------------        YOMOBA  YOMCST  YOMLUN  YOMCT0
!                         YOMCMHDR  YOMCMBDY  YOMNVMB
!  Algorithme :
!  ----------
!  Modifications :
!  -------------
!--------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      CHARACTER CLINDIC*8,CLOCOT*132,CLEBLAN*132
      CHARACTER CLWAG1*3,CLWAG2*4,CLWAG3*19,CLWAG4*8,CLWAG5(3)*9
      CHARACTER CLWAG6(3)*10,CLWAG7(2)*7,CLWAG8(2)*10
      INTEGER   IOBS(JPNOTP),ISID(8),ICQW(16),ICQU(8)
      REAL      ZVAL(10)

#include "fcobs.h"
#include "qabitu.h"

      CLEBLAN(  1: 40) = '                                        '
      CLEBLAN( 41: 80) = '                                        '
      CLEBLAN( 81:132) = '                                          '

      IOBS( 1) = KSY
      IOBS( 2) = KAI
      IOBS( 3) = KSB
      IOBS( 4) = KDR
      IOBS( 5) = KTP
      IOBS( 6) = KPL
      IOBS( 7) = KST
      IOBS( 8) = 0
      IOBS( 9) = 0
      IOBS(10) = 0

      ZRG    = 1.
      IF ( KOD.EQ.1 ) ZRG = RG

      WRITE (NULOUT,201)

!-----------------------------------------------------------------------
!  - 1 -  Impressions
!         -----------

      DO J=1,JPNOTP
        IF ( IOBS(J).LT.0 .OR. IOBS(J).GT.MNBOTP(J) )
     &   IOBS(J) = MNBOTP(J)
      ENDDO

!  boucle sur les types d'observations
      DO J1=1,JPNOTP
        IF ( IOBS(J1).EQ.0 ) CYCLE
        WRITE (NULOUT,202) J1

!  boucle sur les observations
        DO J2=1,IOBS(J1)
          CLINDIC       = '99999999'
          IAD           = MOBPNT(MPROTP(J1)+J2)
          IF (LELAM.AND.ROBSAR(IAD+NCMTLA).EQ.RMDI) CYCLE
! Dans le cas du distribue avec plus de 1 proc, on fait attention
! a ne pas prendre en compte les obs du halo:
          IF (LMESSP.AND.(NPROC.GT.1)) THEN
              ISTD = INTREA(ROBSAR(IAD+NCMSTD))
              IHALO = KBITLU(ISTD,9,1)
              IF (IHALO.EQ.1) CYCLE
          ENDIF
          ICMLET        = INT(ROBSAR(IAD+NCMHLN))
          ICMLBO        = INT(ROBSAR(IAD+NCMBLN))
          ILNBFL        = INT(ROBSAR(IAD+NCMBFL))
          ILNBRIL       = INT(ROBSAR(IAD+NCMBRIL))
          INBWAG        = INT(ROBSAR(IAD+NCMNLV))
          ISID(1)       = INT(ROBSAR(IAD+NCMSID))
          ISID(2)       = INT(ROBSAR(IAD+NCMSID2))
          ISID(3)       = INT(ROBSAR(IAD+NCMSID3))
          ISID(4)       = INT(ROBSAR(IAD+NCMSID4))
          ISID(5)       = INT(ROBSAR(IAD+NCMSID5))
          ISID(6)       = INT(ROBSAR(IAD+NCMSID6))
          ISID(7)       = INT(ROBSAR(IAD+NCMSID7))
          ISID(8)       = INT(ROBSAR(IAD+NCMSID8))

          DO JSID=1,8
            CLINDIC(JSID:JSID) = CHAR( ISID(JSID) )
          ENDDO

          CLOCOT = CLEBLAN

!  impression de la locomotive
          CLOCOT(1:5)  = 'Loco '

          IONM = INT(ROBSAR(IAD+NCMONM))

          IF ( IONM.EQ.NMDI ) THEN
            CLOCOT(6:16) = '     ---   '
          ELSE
            WRITE (CLOCOT(6:16),'(I11)') IONM
          ENDIF

          IBOX = INT(ROBSAR(IAD+NCMBOX))

          IF ( IBOX.EQ.NMDI ) THEN
            CLOCOT(17:20) = ' ---'
          ELSE
            WRITE (CLOCOT(17:20),'(I4)') IBOX
          ENDIF

          IOTP = INT(ROBSAR(IAD+NCMOTP))

          IF ( IOTP.EQ.NMDI ) THEN
            CLOCOT(21:24) = ' ---'
          ELSE
            WRITE (CLOCOT(21:23),'(I3)') IOTP
          ENDIF

          CLOCOT(25:37) = '             '
          IOCH = INT(ROBSAR(IAD+NCMOCH))

          IF ( IOCH.NE.NMDI ) THEN
            ITPM = KBITLU(IOCH,1,10)
            WRITE (CLOCOT(34:36),'(I3)') ITPM
            IF ( IOTP.EQ.NAIREP ) THEN
              ISYN = KBITLU(IOCH,11,5)
              IPHV = KBITLU(IOCH,16,5)
              WRITE (CLOCOT(30:30),'(I1)') IPHV
              WRITE (CLOCOT(32:32),'(I1)') ISYN
            ELSE
              IINT = KBITLU(IOCH,11,10)
              WRITE (CLOCOT(30:32),'(I3)') IINT
            ENDIF
            IF ( IOTP.EQ.NSATOB .OR. IOTP.EQ.NSATEM ) THEN
              IMSV = KBITLU(IOCH,21,6)
              WRITE (CLOCOT(28:28),'(I1)') IMSV
            ENDIF
            IZON = KBITLU(IOCH,27,6)
            WRITE (CLOCOT(26:26),'(I1)') IZON
          ENDIF

          IF ( ROBSAR(IAD+NCMLAT).EQ.RMDI ) THEN
            CLOCOT(37:43) = '  ---  '
          ELSE
            ZLAT = ROBSAR(IAD+NCMLAT) * RDEGREES
            WRITE (CLOCOT(37:43),'(F7.2)') ZLAT
          ENDIF

          IF ( ROBSAR(IAD+NCMLON).EQ.RMDI ) THEN
            CLOCOT(44:51) = '   ---  '
          ELSE
            ZLON = ROBSAR(IAD+NCMLON) * RDEGREES
            WRITE (CLOCOT(44:51),'(F8.2)') ZLON
          ENDIF

          IDAT = INT(ROBSAR(IAD+NCMDAT))

          IF ( IDAT.EQ.NMDI ) THEN
            CLOCOT(52:60) = '   ---   '
          ELSE
            WRITE (CLOCOT(52:60),'(I9)') IDAT
          ENDIF

          IETM = INT(ROBSAR(IAD+NCMETM))

          IF ( IETM.EQ.NMDI ) THEN
            CLOCOT(61:67) = '   --- '
          ELSE
            WRITE (CLOCOT(61:67),'(I7)') IETM
          ENDIF

          IF ( CLINDIC.EQ.'99999999' ) THEN
            CLOCOT(69:76) = '   ---   '
          ELSE
            CLOCOT(69:76) = CLINDIC
          ENDIF

          IF ( ROBSAR(IAD+NCMALT).EQ.RMDI ) THEN
            CLOCOT(77:82) = '  --- '
          ELSE
            WRITE (CLOCOT(77:82),'(F6.0)') ROBSAR(IAD+NCMALT)
          ENDIF

          INLV = INT(ROBSAR(IAD+NCMNLV))

          IF ( INLV.EQ.NMDI ) THEN
            CLOCOT(83:86) = ' ---'
          ELSE
            WRITE (CLOCOT(83:86),'(I4)') INLV
          ENDIF

          WRITE (NULOUT,203) J2,CLOCOT
          WRITE (NULOUT,204)

!  impression des wagons
          DO J3 = 1 , INBWAG
            CLWAG1 = ' - '
            CLWAG2 = ' -- '
            CLWAG3 = ' --   --   --   -- '
            CLWAG4 = '  ----  '
            CLWAG5 = '   ---   '
            CLWAG6 = '     ---  '
            CLWAG7 = '  ---  '
            CLWAG8 = '     ---  '
            ICQU   = -1
            ICQW   = -1

            IADW   = IAD + ICMLET + (J3-1)*ICMLBO
            IIVNM  = INT(ROBSAR(IADW+NCMVNM))
            IADWB  = IADW + ILNBFL + ILNBRIL

            IVNM     = INT(ROBSAR(IADW+NCMVNM))
!               IVCO     = INT(ROBSAR(IADW+NCMVCO))
            IRDFL    = INT(ROBSAR(IADW+NCMRDFL))
            IFLG     = INT(ROBSAR(IADW+NCMFLG))
            ZVAL( 1) = ROBSAR(IADW+NCMPPP)
            ZVAL( 2) = ROBSAR(IADW+NCMPRL)
            ZVAL( 3) = ROBSAR(IADWB+NCMRBPIO)
            ZVAL( 4) = ROBSAR(IADW+NCMVAR)
            ZVAL( 5) = ROBSAR(IADW+NCMOMF)
            ZVAL( 6) = ROBSAR(IADW+NCMOMN)
            ZVAL( 7) = ROBSAR(IADW+NCMFOE)
            ZVAL( 8) = ROBSAR(IADW+NCMFGE)
            ZVAL( 9) = ROBSAR(IADW+NCMFGC1)
            ZVAL(10) = ROBSAR(IADW+NCMFGC2)

            IF ( IIVNM.EQ.NVNUMB(3) .OR. IIVNM.EQ.NVNUMB(4) ) THEN
              IF ( ROBSAR(IADW+NCMOMF).NE.RMDI ) 
     &         ZVAL(5) = ROBSAR(IADW+NCMOMF) / RG
              IF ( ROBSAR(IADW+NCMOMN).NE.RMDI ) 
     &         ZVAL(6) = ROBSAR(IADW+NCMOMN) / RG
              IF ( ROBSAR(IADW+NCMFOE).NE.RMDI ) 
     &         ZVAL(7) = ROBSAR(IADW+NCMFOE) / RG
              IF ( ROBSAR(IADW+NCMFGE).NE.RMDI ) 
     &         ZVAL(8) = ROBSAR(IADW+NCMFGE) / RG
            ENDIF

            IF ( IVNM.EQ.NMDI ) THEN
              CLWAG1 = ' - '
            ELSE
              WRITE (CLWAG1,'(I3)') IVNM
            ENDIF

            IF ( IRDFL.EQ.NMDI ) THEN
              CLWAG2 = ' ---'
            ELSE
              ICQW( 1) = KBITLU(IRDFL,NDBPAF,1)
              ICQW( 2) = KBITLU(IRDFL,NDBPACQ,1)
              ICQW( 3) = KBITLU(IRDFL,NDBPAACQ,1)
              ICQW( 4) = KBITLU(IRDFL,NDBPAAU,1)
              DO JCQ=1,4
                WRITE (CLWAG2(JCQ:JCQ),'(I1)') ICQW(JCQ)
              ENDDO
            ENDIF

            IF ( IFLG.EQ.NMDI ) THEN
              CLWAG3 = '        ---        '
            ELSE
              ICQW( 1) = KBITLU(IFLG,NCQFCO,1)
              ICQW( 2) = KBITLU(IFLG,NCQFPC,1)
              ICQW( 3) = KBITLU(IFLG,NCQFPI,1)
              ICQW( 4) = KBITLU(IFLG,NCQFIN,1)
              ICQW( 5) = KBITLU(IFLG,NCQKCO,1)
              ICQW( 6) = KBITLU(IFLG,NCQKPC,1)
              ICQW( 7) = KBITLU(IFLG,NCQKPI,1)
              ICQW( 8) = KBITLU(IFLG,NCQKIN,1)
              ICQW( 9) = KBITLU(IFLG,NCQECO,1)
              ICQW(10) = KBITLU(IFLG,NCQEPC,1)
              ICQW(11) = KBITLU(IFLG,NCQEPI,1)
              ICQW(12) = KBITLU(IFLG,NCQEIN,1)
              ICQW(13) = KBITLU(IFLG,NCLNCO,1)
              ICQW(14) = KBITLU(IFLG,NCLNPC,1)
              ICQW(15) = KBITLU(IFLG,NCLNPI,1)
              ICQW(16) = KBITLU(IFLG,NCLNIN,1)

              DO JCQ=1,4
                ID  = (JCQ-1)*5
                ICQ = (JCQ-1)*4
                IF (ID.GT.0) CLWAG3(ID:ID) = ' '
                WRITE (CLWAG3(ID+1:ID+1),'(I1)') ICQW(ICQ+1)
                WRITE (CLWAG3(ID+2:ID+2),'(I1)') ICQW(ICQ+2)
                WRITE (CLWAG3(ID+3:ID+3),'(I1)') ICQW(ICQ+3)
                WRITE (CLWAG3(ID+4:ID+4),'(I1)') ICQW(ICQ+4)
              ENDDO

            ENDIF

            IF ( IFLG.EQ.NMDI ) THEN
              CLWAG4 = '   ---  '
            ELSE
              ICQU( 1) = KBITLU(IFLG,NCUPS ,1)
              ICQU( 2) = KBITLU(IFLG,NCUUVT,1)
              ICQU( 3) = KBITLU(IFLG,NCUHU ,1)
              ICQU( 4) = KBITLU(IFLG,NCUT2M,1)
              ICQU( 5) = KBITLU(IFLG,NCUH2M,1)
              ICQU( 6) = KBITLU(IFLG,NCUV10,1)
              ICQU( 7) = KBITLU(IFLG,NCURR ,1)
              ICQU( 8) = KBITLU(IFLG,NCUSST,1)

              DO JCQ=1,8
                WRITE (CLWAG4(JCQ:JCQ),'(I1)') ICQU(JCQ)
              ENDDO

            ENDIF

            DO JVAL = 1 , 3
              IF ( ZVAL(JVAL).NE.RMDI ) 
     &         WRITE (CLWAG5(JVAL),'(F9.1)') ZVAL(JVAL)
            ENDDO

            DO JVAL = 1 , 3
              IF ( ZVAL(JVAL+3).NE.RMDI )
     &         WRITE (CLWAG6(JVAL),'(F10.2)') ZVAL(JVAL+3)
            ENDDO

            IF ( ZVAL(7).NE.RMDI ) WRITE (CLWAG7(1),'(F7.2)') ZVAL(7)
            IF ( ZVAL(8).NE.RMDI ) WRITE (CLWAG7(2),'(F7.2)') ZVAL(8)

            IF ( ZVAL( 9).NE.RMDI ) 
     &       WRITE (CLWAG8(1),'(F10.2)') ZVAL( 9)
            IF ( ZVAL(10).NE.RMDI ) 
     &       WRITE (CLWAG8(2),'(F10.2)') ZVAL(10)

            WRITE (NULOUT,205) CLWAG1,CLWAG2,CLWAG3,CLWAG4,
     &       CLWAG5,CLWAG6,CLWAG7,CLWAG8

          ENDDO

          WRITE (NULOUT,*) ' '
        ENDDO

      ENDDO

      WRITE (NULOUT,206)

!--------------------------------------------------------------------------
!  - 2 -  Formats
!         -------

 201  FORMAT(/,6X,25('*'),/,6X,'*    Debut de CAVISO    *',/,6X,
     &       25('*'),/)
 202  FORMAT(/,' *********************************** ',/,
     &         ' *   Type d''observation numero ',I1,'   * ',/,
     &         ' *********************************** ',/)
 203  FORMAT(11X,'Observation numero ',I4,//,11X,'ONM   BOX OTP ----OC',
     &       'H----   LAT     LON     DAT     ETM    SID     ALT   NLV',
     &       /,A132,/)
 204  FORMAT('VNM RDFL fina cq K cq E lino cod.uti.   PPP      PRL    ',
     &       '  PIO        VAR       OMF       OMN    FOE    FGE      ',
     &       'FGC1      FGC2 ')
 205  FORMAT(A3,1X,A4,1X,A19,1X,A8,3A9,3A10,2A7,2A10)
 206  FORMAT(/,6X,23('*'),/,6X,'*    Fin de CAVISO    *',/,6X,
     &       23('*'),/)

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAVISO
