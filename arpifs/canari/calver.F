      SUBROUTINE CALVER(KSET,KPOS,PRES,KCOUNT,PRESF5,KCMXXX,KBRD)
!-----------------------------------------------------------------------
!  DK CALVER : Vertical interpolation of the model errors
!  ---------   to observation points.

!  auteur        : Patrick Moll 91-01-04
!  modifications : Ph. Caille  03/96
!-----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : ROMEGA   ,RD
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCTOBS , ONLY : ECCORI
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMONM   ,NCMLAT
      USE YOMCMBDY , ONLY : NCMVNM
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMANCS  , ONLY : RMDI
      USE QALBAR   , ONLY : LRESCPL
      USE QALORI   , ONLY : QCAOBS
      USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST
      USE QACOST   , ONLY : QPOHZ    ,QRNU     ,QPOVZ

      IMPLICIT LOGICAL(L)

#include "fcobs.h"

!   PRESF5 :  FULL LEVEL PRESSURE VALUES AT OBS POINTS OF SET KSET
!   PRES   :  PRESSURE LEVELS OF OBS

      REAL PRESF5(NMXLEN,NFLEV) , PRES(NMXLEN,NMXNVO)

!   KPOS   :  LOCATION OF A GIVEN OBS IN THE ARRAY OBSAR
!   KCOUNT :  NUMBER OF OBS TO TREAT IN A GIVEN SET

      INTEGER KPOS(NMXLEN,NMXNVO) , KCOUNT(NMXLEN)

!   LOCAL ARRAYS

      REAL ZPHI(0:NFLEV) , ZHUM(0:NFLEV) , ZSTRET (2)

      INTEGER(KIND=8) IONM , IVAL

#include "qavari.h"

      IGPTSK = 0
      ZQVAL  = RMDI
      ICMXXX = KCMXXX
      IVAL   = 1000000

!-----------------------------------------------------------------------
!  - 1 -  Interpolation verticale du guess aux points d'obS.
!         --------------------------------------------------


      IF ( .NOT. LRESCPL ) RETURN

      CALL TSKVAL(ITASK,IGPTSK)

!  - 1.1 -  boucle sur les obs.

      DO JOBS = 1 , MLNSET(KSET)
        IABNOB    = MABNOB(JOBS,KSET)
        ZRCORI    = MAX( ABS(ECCORI(IABNOB)) , ROMEGA )
        IADO      = MOBPNT(IABNOB)
        ILFW      = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW     = INTREA(ROBSAR(IADO+NCMBRIL))
        ZLAT      = ROBSAR(IADO+NCMLAT)
        IONM      = ROBSAR(IADO+NCMONM)
        INDICE    = MOD( IONM , IVAL )
        ZSTRET(1) = QCAOBS(1,INDICE)
        ZSTRET(2) = QCAOBS(2,INDICE)
        IF ( KBRD.EQ.1 ) ICMXXX = ILFW + ILRIW + KCMXXX

!  - 1.2 -  boucle sur les wagons

        DO JWAG = 1 , KCOUNT(JOBS)
          PRESLOG = LOG(PRES(JOBS,JWAG))
          CALL CAINSU(ZLAT,PRESLOG,ZSTRET,1,IGPTSK)
          ZKZ  = QPOVZ(1,IGPTSK)
          ZA2  = QPOHZ(0,IGPTSK)**2
          ZNU2 = QRNU(0,IGPTSK)**2

!  localisation verticale de l'obs.
!  --------------------------------

          IF (PRES(JOBS,JWAG).GE.PRESF5(JOBS,NFLEV)) THEN
            IPB=0
          ELSE
            DO JJPB = NFLEV-1 , 1 , -1
              IPB = JJPB + 1
              IF (PRES(JOBS,JWAG).GT.PRESF5(JOBS,JJPB)) GOTO 102
            ENDDO
            IPB = 1
 102        CONTINUE
          ENDIF

!  on remplit les verticales d'erreur de hu et de phi
!  et la valeur d'erreur de sst
!  --------------------------------------------------

          IABNOB = MABNOB(JOBS,KSET)

          DO JLEV = 1 , NFLEV
            ZHUM(JLEV) = EMMH(JLEV,IABNOB)
            ZPHI(JLEV) = EMMZ(JLEV,IABNOB)
          ENDDO

          ZSST  = EMMST(IABNOB)
          INUMB = INTREA(ROBSAR(KPOS(JOBS,JWAG)+NCMVNM))

          IF ( INUMB.EQ.NVNUMB( 5) .OR. INUMB.EQ.NVNUMB( 7) .OR.
     &         INUMB.EQ.NVNUMB(46) .OR. INUMB.EQ.NVNUMB(34) .OR.
     &         INUMB.EQ.NVNUMB(58) ) THEN

!  interpolation du champ d'humidite
!  ----------------------------------

            IF ( IPB.EQ.1 ) THEN
!  l'obs. se trouve au-dessus du dernier niveau du modele.
              ZQVAL = ZHUM(1)
            ELSEIF ( IPB.EQ.0 ) THEN
!  l'obs. se trouve au-dessous du dernier niveau du modele.
              ZQVAL = ZHUM(NFLEV)
            ELSE
!  cas normal : on interpole l'humidite lineairement en log(p)
              ZA    = (ZHUM(IPB-1)-ZHUM(IPB))/
     &         LOG(PRESF5(JOBS,IPB-1)/PRESF5(JOBS,IPB))
              ZB    = ZHUM(IPB)-ZA*LOG(PRESF5(JOBS,IPB))
              ZQVAL = ZA*LOG(PRES(JOBS,JWAG)) + ZB
            ENDIF

          ELSEIF ( INUMB.NE.NVNUMB(12) ) THEN

!  interpolation du champ de geopotentiel
!  ---------------------------------------

            IF ( IPB.EQ.1 ) THEN
! l'obs se trouve au-dessus du dernier niveau du modele
              ZQVAL = ZPHI(1)
            ELSEIF ( IPB.EQ.0 ) THEN
! l'obs se trouve au-dessous du dernier niveau du modele
              ZQVAL = ZPHI(NFLEV)
            ELSE
! cas normal : on interpole le geopotentiel lineairement en log(p)
              ZA    = (ZPHI(IPB-1)-ZPHI(IPB))/
     &         LOG(PRESF5(JOBS,IPB-1)/PRESF5(JOBS,IPB))
              ZB    = ZPHI(IPB)-ZA*LOG(PRESF5(JOBS,IPB))
              ZQVAL = ZA*LOG(PRES(JOBS,JWAG)) + ZB
            ENDIF

          ENDIF

!  calcul et saisie de la valeur finale dans ROBSAR
!  ------------------------------------------------

          IF ( INUMB.EQ.NVNUMB( 5) .OR. INUMB.EQ.NVNUMB( 7) .OR.
     &         INUMB.EQ.NVNUMB(46) .OR. INUMB.EQ.NVNUMB(34) .OR.
     &         INUMB.EQ.NVNUMB(58) ) THEN
            ROBSAR(KPOS(JOBS,JWAG)+ICMXXX) = ZQVAL
          ELSEIF ( INUMB.EQ.NVNUMB( 1) .OR. INUMB.EQ.NVNUMB( 2)
     &         .OR. INUMB.EQ.NVNUMB(56) .OR. INUMB.EQ.NVNUMB(57) ) THEN
            ROBSAR(KPOS(JOBS,JWAG)+ICMXXX) =
     &       FSIGU(ZQVAL/ZRCORI,ZA2,ZNU2)
          ELSEIF ( INUMB.EQ.NVNUMB(3).OR.INUMB.EQ.NVNUMB(4) ) THEN
            ROBSAR(KPOS(JOBS,JWAG)+ICMXXX) = ZQVAL
          ELSEIF ( INUMB.EQ.NVNUMB(8).OR.INUMB.EQ.NVNUMB(10)) THEN
            ROBSAR(KPOS(JOBS,JWAG)+ICMXXX) = FSIGT(ZQVAL/RD,ZKZ)
          ELSEIF ( INUMB.EQ.NVNUMB(12) ) THEN
            ROBSAR(KPOS(JOBS,JWAG)+ICMXXX) = ZSST
          ELSE
            WRITE(NULOUT,FMT='('' Erreur dans CALVER '')')
            CALL ABOR1('CALVER')
          ENDIF

!  - 1.3 -  fin de la boucle sur les wagons

        ENDDO

!  - 1.4 -  fin de la boucle sur les obs.

      ENDDO

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALVER
