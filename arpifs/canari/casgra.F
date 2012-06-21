      SUBROUTINE CASGRA (KTYPA,KTYPO,KH,KTSK,PLAT,PLON,PDISTR,KMXGSL)
!--------------------------------------------------------------------
!     CASGRA : Extraction des observations dans le rayon PDISTR
!     ------   (sur la sphere reelle) autour du point (PLAT,PLON)
!  auteur        : M.C.Pierrard 03/90
!  modifications : VC 02/93, Ph. Caille  05/96
!--------------------------------------------------------------------
!   CACHBU indique les boites concernees
!   Dans chaque boite on prend les adresses des obs. du type KTYPO
!   comprises dans le cercle de rayon PDISTR sur la sphere geographique reelle

!  Arguments d'entree   :
!  ------------------
!    KTYPO  : type des observations a selectionner
!    KH     : position horizontale du point traite
!    KTSK   : numero de tache
!    PLAT   : latitude du point en radians
!    PLON   : longitude du point en radians
!    PDISTR : distance maximale de recherche des observations
!    KMXGSL : nombre maximum d'obs. du type KTYPO a selectionner

!  Arguments de sortie  : implicite dans common QANADA
!  -------------------
!  Sous-programme amont : CASGVA
!  --------------------
!  Sous-programmes aval : CACHBU
!  --------------------
!  COMMON utilises      : QACTES QABOIT QANADA
!  ---------------        YOMOBA YOMCST YOMLUN YOMCMHDR
!--------------------------------------------------------------------

      USE QAPABL   , ONLY : JP3KSE
      USE QAPABO   , ONLY : JPBNBT
      USE YOMCST   , ONLY : RA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMLAT   ,NCMLON
      USE QABOIT   , ONLY : MPROBO   ,MNBOBO
      USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG

      IMPLICIT LOGICAL (L)

      INTEGER   KTYPA, KTYPO, KMXGSL, KH, KTSK
      REAL      PLAT, PLON, PDISTR

      INTEGER   INUMB(JPBNBT), IAD(4000)
      REAL      ZD(4000)

#include "qadits.h"

!-----------------------------------------------------------------------
!  - 1 -  Quelles sont les boites qui coupent le cercle de recherche ?
!         ------------------------------------------------------------

      ILNBB = 0
      CALL CACHBU (PLAT, PLON, PDISTR, INUMB, ILNBB)

!-----------------------------------------------------------------------
!  - 2 -  Extraction des observations
!         ---------------------------

      DO JB = 1 , ILNBB
        IBOITE = INUMB(JB)
        INBOBS = MNBOBO(IBOITE,KTYPO)
        DO JOB = 1 , INBOBS
          IAD(JOB) = MOBPNT(MPROBO(IBOITE,KTYPO)+JOB-1)
          ZLAT = ROBSAR(IAD(JOB)+NCMLAT)
          ZLON = ROBSAR(IAD(JOB)+NCMLON)
          ZD(JOB) = CADIT2(ZLAT,ZLON,PLAT,PLON)
        ENDDO

! selection si le critere distance est satisfait

        IDEC = 0
        DO JTYPO = 1 , KTYPO-1
          IDEC = IDEC + NINSELG(JTYPO,KH,KTSK)
        ENDDO
        DO JOB = 1, INBOBS
          IF (((KTYPA.NE.KTYPO .AND. KTYPA.NE.KTYPO+10) .OR.
     &          ZD(JOB).GT.0.) .AND. ZD(JOB).LE.PDISTR**2 ) THEN
            IDEC1=IDEC+NINSELG(KTYPO,KH,KTSK)+1
            IF ( IDEC1.GT.JP3KSE ) THEN
              WRITE (NULOUT,291) KTYPO
              GOTO 300
            ENDIF
            NINSELG(KTYPO,KH,KTSK)=NINSELG(KTYPO,KH,KTSK)+1
            NIASELG(IDEC1,KH,KTSK)=IAD(JOB)
            RZDSELG(IDEC1,KH,KTSK)=ZD(JOB)
            IF ( NINSELG(KTYPO,KH,KTSK).EQ.KMXGSL ) THEN
              WRITE (NULOUT,292) JB,ILNBB,KTYPO,KMXGSL,
     &                           PLAT*RDEGREES,PLON*RDEGREES
              GOTO 300
            ENDIF
          ENDIF
        ENDDO
      ENDDO

 291  FORMAT(' debordement nb total obs selectionnees (type=',I2,')')
 292  FORMAT(' no boite lue =',I4,' sur ',I4,'  KTYPO =',I2,
     &       '  KMXGSL =',I5,'  Lat. =',F6.2,' Lon. =',F7.2,
     &       '  *** Debordement dans CASGRA *** ')

!-----------------------------------------------------------------------
 300  CONTINUE

      RETURN
      END SUBROUTINE CASGRA
