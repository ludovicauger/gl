      SUBROUTINE VERISAT
!-----------------------------------------------------------------------
!  DK VERISAT : Verification de la tete des SATEMs
!  ----------
!  auteur        : P.MOLL     08/94
!  modifications : Ph.Caille  04/96  passage du CMAFOC au CMAFOC
!-----------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCST   , ONLY : RPI      ,RA       ,RG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMLAT
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMOMN   ,
     &            NCMOMF
      USE YOMVNMB  , ONLY : NVNUMB

      IMPLICIT LOGICAL(L)


      INTEGER     ICON(4,14,2),IDZLN(15)
      REAL        ZMOY(4,14,2),ZECT(4,14,2)
      CHARACTER   CLC(4)*20

#include "fcobs.h"

!-----------------------------------------------------------------------
!  - 1 -  Initialisations
!         ---------------


      CLC(1)    = ' ZONE 90 N - 20 N   '
      CLC(2)    = ' ZONE 20 N - 20 S   '
      CLC(3)    = ' ZONE 20 S - 90 S   '
      CLC(4)    = '   TOUTES ZONES     '
      IDZLN( 1) =   1000
      IDZLN( 2) =   2000
      IDZLN( 3) =   3000
      IDZLN( 4) =   5000
      IDZLN( 5) =   7000
      IDZLN( 6) =  10000
      IDZLN( 7) =  15000
      IDZLN( 8) =  20000
      IDZLN( 9) =  25000
      IDZLN(10) =  30000
      IDZLN(11) =  40000
      IDZLN(12) =  50000
      IDZLN(13) =  70000
      IDZLN(14) =  85000
      IDZLN(15) = 100000

      ICON = 0
      ZMOY = 0.
      ZECT = 0.

!-----------------------------------------------------------------------
!  - 2 -  Impressions
!         -----------


      DO JOBS = 1 , NOBTOT
        IADO   = MOBPNT(JOBS)
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        IRLN   = INTREA(ROBSAR(IADO+NCMRLN))
        ITYP   = INTREA(ROBSAR(IADO+NCMOTP))
        ZLAT   = ROBSAR(IADO+NCMLAT)*180./RPI
        IF ( ITYP.NE.7 ) GOTO 203
        IZO = 2
        IF ( ZLAT.GT. 20. ) IZO = 1
        IF ( ZLAT.LT.-20. ) IZO = 3

        DO JW = IADO+ICMHLN , IADO+IRLN-1 , ICMBLN
          IPH  = NINT(ROBSAR(JW+NCMPPP))
          IPL  = NINT(ROBSAR(JW+NCMPRL))
          IVNM = INTREA(ROBSAR(JW+NCMVNM))
          IF ( IVNM.NE.NVNUMB(4) ) GOTO 202

          DO JL = 1 , 14
            IF ( IPH.EQ.IDZLN(JL) ) THEN
              IF ( IPL.EQ.IDZLN(JL+1) ) THEN
                ZRESO = ROBSAR(JW+NCMOMF)
                ZRESA = ROBSAR(JW+NCMOMN)

                IF ( ABS(ZRESO).LE.10000 .) THEN
                  ICON(IZO,JL,1) = ICON(IZO,JL,1) + 1
                  ZMOY(IZO,JL,1) = ZMOY(IZO,JL,1) + ZRESO
                  ICON(4  ,JL,1) = ICON(4  ,JL,1) + 1
                  ZMOY(4  ,JL,1) = ZMOY(4  ,JL,1) + ZRESO
                ENDIF

                IF ( ABS(ZRESA).LE.10000. ) THEN
                  ICON(IZO,JL,2) = ICON(IZO,JL,2) + 1
                  ZMOY(IZO,JL,2) = ZMOY(IZO,JL,2) + ZRESA
                  ICON(4  ,JL,2) = ICON(4  ,JL,2) + 1
                  ZMOY(4  ,JL,2) = ZMOY(4  ,JL,2) + ZRESA
                ENDIF

              ENDIF
            ENDIF
          ENDDO
  202     continue
        ENDDO
  203   continue
      ENDDO

      DO JL = 1 , 14
        DO JZ = 1 , 4
          IF ( ICON(JZ,JL,1).EQ.0 ) ICON(JZ,JL,1)=1
          IF ( ICON(JZ,JL,2).EQ.0 ) ICON(JZ,JL,2)=1
          ZMOY(JZ,JL,1) = ZMOY(JZ,JL,1) / REAL(ICON(JZ,JL,1))
          ZMOY(JZ,JL,2) = ZMOY(JZ,JL,2) / REAL(ICON(JZ,JL,2))
        ENDDO
      ENDDO

!------------------------------------------------------------------------

      DO JOBS = 1 , NOBTOT
        IADO   = MOBPNT(JOBS)
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        IRLN   = INTREA(ROBSAR(IADO+NCMRLN))
        ITYP   = INTREA(ROBSAR(IADO+NCMOTP))
        ZLAT   = ROBSAR(IADO+NCMLAT)*180./RPI
        IF ( ITYP.NE.7 ) GOTO 303
        IZO = 2
        IF ( ZLAT.GT. 20. ) IZO = 1
        IF ( ZLAT.LT.-20. ) IZO = 3

        DO JW = IADO+ICMHLN , IADO+IRLN-1 , ICMBLN
          IPH  = NINT(ROBSAR(JW+NCMPPP))
          IPL  = NINT(ROBSAR(JW+NCMPRL))
          IVNM = INTREA(ROBSAR(JW+NCMVNM))
          IF ( IVNM.NE.NVNUMB(4) ) GOTO 302
          DO JL = 1 , 14
            IF ( IPH.EQ.IDZLN(JL) ) THEN
              IF ( IPL.EQ.IDZLN(JL+1) ) THEN
                ZRESO = ROBSAR(JW+NCMOMF)
                ZRESA = ROBSAR(JW+NCMOMN)

                IF ( ABS(ZRESO).LE.10000. ) THEN
                  ZECT(IZO,JL,1) =
     &             ZECT(IZO,JL,1)+(ZRESO-ZMOY(IZO,JL,1))**2
                  ZECT(4  ,JL,1) =
     &             ZECT(4  ,JL,1)+(ZRESO-ZMOY(4  ,JL,1))**2
                ENDIF

                IF ( ABS(ZRESA).LE.10000. ) THEN
                  ZECT(IZO,JL,2) =
     &             ZECT(IZO,JL,2)+(ZRESA-ZMOY(IZO,JL,2))**2
                  ZECT(4  ,JL,2) =
     &             ZECT(4  ,JL,2)+(ZRESA-ZMOY(4  ,JL,2))**2
                ENDIF

              ENDIF
            ENDIF
          ENDDO
  302     continue
        ENDDO
  303   continue
      ENDDO

      DO JL = 1 , 14
        IDZLN(JL) = IDZLN(JL) / 100
        DO JZ = 1 , 4
          ZECT(JZ,JL,1) =
     &        SQRT( ABS( ZECT(JZ,JL,1)/REAL(ICON(JZ,JL,1)) ) )/RG
          ZECT(JZ,JL,2) =
     &        SQRT( ABS(ZECT(JZ,JL,2)/REAL(ICON(JZ,JL,2)) ) )/RG
          ZMOY(JZ,JL,1) = ZMOY(JZ,JL,1) / RG
          ZMOY(JZ,JL,2) = ZMOY(JZ,JL,2) / RG
        ENDDO
      ENDDO
      IDZLN(15) = IDZLN(15) / 100

!------------------------------------------------------------------------

      WRITE (NULOUT,501)
      DO JZ = 1 , 4
        WRITE (NULOUT,502) CLC(JZ)
        DO JL = 1 , 14
          WRITE(NULOUT,503) IDZLN(JL),'-',IDZLN(JL+1),ZMOY(JZ,JL,1),
     &                      ZECT(JZ,JL,1),ICON(JZ,JL,1),
     &                      ZMOY(JZ,JL,2),ZECT(JZ,JL,2),ICON(JZ,JL,2)
        ENDDO
      ENDDO

!------------------------------------------------------------------------

 501  FORMAT(/,14X,34('-'),/,15X,'VERIFICATION DU BIAIS DES SATEMS',/,
     &       14X,34('-'),/)
 502  FORMAT(/,20X,A20,//,'   COUCHE       MOY RO   ECT RO    NB RO  ',
     &       '      MOY RA   ECT RA    NB RA  ',/)
 503  FORMAT(2X,I4,A1,I4,5X,F7.2,2X,F7.2,2X,I7,5X,F7.2,2X,F7.2,2X,I7)

!------------------------------------------------------------------------
      RETURN
      END SUBROUTINE VERISAT
