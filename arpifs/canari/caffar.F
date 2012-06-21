      SUBROUTINE CAFFAR
!---------------------------------------------------------------------------
!  DK CAFFAR : initialisation  de la fonction de transfert des fonctions
!  ---------   de structures sur la sphere transformee et de la pression 
!              d'utilisation des parametres en Log P (NCMRBPIO)
!  auteur        : P. Moll 
!  modifications : Ph. Caille  03/96
!---------------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM    ,LRPLANE  ,LMESSP   ,NPROC
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMTLA
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMRDFL  ,NCMFLG   ,NCMPPP   ,
     &            NCMPRL   ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMGEM   , ONLY : RSTRET   ,RC2P1    ,RC2M1
      USE YOMANCS  , ONLY : RMDI
      USE YOMLUN   , ONLY : NULOUT
      USE QALORI   , ONLY : QCAOBS   ,RCALPH
      USE QAKEKI   , ONLY : NDBCVF   ,NCQFCO   ,NCQFPC   ,NCQFPI   ,
     &            NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,NCQEIN   ,
     &            NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,NCUPS    ,
     &            NCUUVT   ,NCUHU    ,NCUT2M   ,NCUH2M   ,NCUV10   ,
     &            NCURR    ,NCUSST

      IMPLICIT LOGICAL(L)

#include "fcobs.h"
#include "qabitu.h"

      ZUS2C = 0.
      IF ( .NOT. LRPLANE ) ZUS2C = 1. / (2.*RSTRET)

!---------------------------------------------------------------------------
!  - 1 -  Boucle sur les differentes observations
!         ---------------------------------------

!  Dans le cas du distribue avec plusieurs processeurs, il faut
!  redimensionner QCAOBS pour prendre en compte les obs du halo
!  qui ont ete rajoutees

! augmentation de NOBTOT
      IF (LMESSP.AND.(NPROC.GT.1)) THEN
        IF (ALLOCATED(QCAOBS)) DEALLOCATE(QCAOBS)
        WRITE (NULOUT,*) '  '
        ALLOCATE(QCAOBS(2,NOBTOT))
        WRITE(NULOUT,9990) 'QCAOBS    ', SIZE(QCAOBS), SHAPE(QCAOBS)
      ENDIF

      DO JOBS = 1 , NOBTOT
        IADO   = MOBPNT(JOBS)
        IRLN   = INTREA(ROBSAR(IADO+NCMRLN))
        ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))

        IF ( LELAM ) THEN
          ZGM = 3.5
        ELSE
          ZRMU   = SIN(ROBSAR(IADO+NCMTLA))
          ZMUDEN = RC2P1 + ZRMU * RC2M1
          ZGM    = ZMUDEN * ZUS2C
        ENDIF

        QCAOBS(1,JOBS) = EXP( RCALPH * (1./ZGM - ZGM) )
        QCAOBS(2,JOBS) = 1. / SQRT(QCAOBS(1,JOBS))

!---------------------------------------------------------------------------
!  - 2 -  Boucle sur les wagons
!         ---------------------

        DO JW = IADO+ICMHLN , IADO+IRLN-1 , ICMBLN

! reinitialisation des codes qualite pour CANARI/ALADIN (via LELAM)

          IF ( LELAM ) THEN
            IFLG = INTREA(ROBSAR(JW+NCMFLG))
            IVAL = 0
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQFCO)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQFPC)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQFPI)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQFIN)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQECO)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQEPC)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQEPI)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQEIN)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQKCO)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQKPC)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQKPI)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCQKIN)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUPS)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUUVT)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUHU)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUT2M)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUH2M)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUV10)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCURR)
            IFLG  = KBIT1OU0(IFLG,IVAL,NCUSST)
            ROBSAR(JW+NCMFLG) = REAINT(IFLG)
          ENDIF

! modification PPP pour eviter explosion (valeur manquante substituee par 1.)

          IF ( ROBSAR(JW+NCMPPP).GT.110000. .OR.
     &         ROBSAR(JW+NCMPPP).LE.0.      .OR.
     &         ROBSAR(JW+NCMPPP).EQ.RMDI         ) THEN
            ROBSAR(JW+NCMPPP) = 1.
            IRDFL   = INTREA(ROBSAR(JW+NCMRDFL))
            IFLAG   = 1
            IRDFL   = KBIT1OU0(IRDFL,IFLAG,NDBCVF)
            ROBSAR(JW+NCMRDFL) = REAINT(IRDFL)
          ENDIF

! id pour PRL pour les donnees de couches

          IVNM = INTREA(ROBSAR(JW+NCMVNM))

          IF ( ( IVNM.EQ.NVNUMB(4) .OR. IVNM.EQ.NVNUMB(58) ) .AND.
     &         ( ROBSAR(JW+NCMPRL).GT.110000. .OR.
     &           ROBSAR(JW+NCMPRL).EQ.RMDI    .OR.
     &           ROBSAR(JW+NCMPRL).LE.0.           ) ) THEN
            ROBSAR(JW+NCMPRL) = 1.
            IRDFL   = INTREA(ROBSAR(JW+NCMRDFL))
            IFLAG   = 1
            IRDFL   = KBIT1OU0(IRDFL,IFLAG,NDBCVF)
            ROBSAR(JW+NCMRDFL) = REAINT(IRDFL)
          ENDIF

! initialisation NCMRBPIO
! NCMRBPIO sera modifie par SURFACEO ou UPPERAIR si APACHE via MOPRCLS

          IF ( IVNM.EQ.NVNUMB(58) ) THEN
            ROBSAR(JW+ILFW+ILRIW+NCMRBPIO) =
     &       LOG( (ROBSAR(JW+NCMPPP)+ROBSAR(JW+NCMPRL)) * 0.5 )
          ELSEIF (IVNM.EQ.NVNUMB(50)) THEN
            ROBSAR(JW+ILFW+ILRIW+NCMRBPIO)=RMDI
          ELSE
            ROBSAR(JW+ILFW+ILRIW+NCMRBPIO)=LOG(ROBSAR(JW+NCMPPP))
          ENDIF

! passage de PRL en Log P pour les SATEM

          IF ( IVNM.EQ.NVNUMB(4) ) 
     &      ROBSAR(JW+NCMPRL) = LOG( ROBSAR(JW+NCMPRL) )

        ENDDO

      ENDDO

!-----------------------------------------------------------------------
9990  FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE CAFFAR
