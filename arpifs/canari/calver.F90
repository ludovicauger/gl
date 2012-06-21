SUBROUTINE CALVER(KDLEN,KDBDY,KSET,KMXCOUNT,KPOS,KPNLV,PRES,KCOUNT,PRESF5,KCMXXX,KBRD)
!-----------------------------------------------------------------------
! Vertical interpolation of the model errors to observation points.
!-----------------------------------------------------------------------
!**   MODIFICATIONS
!     -------------
!     P. Moll         99/10/15 : Put Apache and ACHMT in cy22 (for MF)
!   
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEV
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
USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST    ,&
            &EMMT2   ,EMMH2    ,EMMSN    ,EMMV1
USE QACOST   , ONLY : QPOHZ    ,QRNU     ,QPOVZ


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBRD
INTEGER_M :: KCMXXX
INTEGER_M :: KSET,KDLEN,KDBDY,KMXCOUNT



#include "fcobs.h"

!   PRESF5 :  FULL LEVEL PRESSURE VALUES AT OBS POINTS OF SET KSET
!   PRES   :  PRESSURE LEVELS OF OBS

REAL_B :: PRESF5(KDLEN,NFLEV) , PRES(KDLEN,KMXCOUNT)

!   KPOS   :  LOCATION OF A GIVEN OBS IN THE ARRAY OBSAR
!   KCOUNT :  NUMBER OF OBS TO TREAT IN A GIVEN SET

INTEGER_M, DIMENSION(KDLEN,KDBDY) :: KPOS,KPNLV
INTEGER_M :: KCOUNT(KDLEN)

!   LOCAL ARRAYS

REAL_B :: ZPHI(0:NFLEV) , ZHUM(0:NFLEV) , ZSTRET (2)

INTEGER_B :: IONM , IVAL

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABNOB, IADO, ICMXXX, IGPTSK, ILFW, ILRIW,&
             &INDICE, INUMB, IPB, ITASK, JJPB, JLEV, JOBS,&
             &JWAG, IPOS, IPOSP1

!     LOCAL REAL SCALARS
REAL_B :: PKZ1, PRESLOG, ZA, ZA2, ZB, ZKZ, ZLAT, ZNU2, ZQVAL, ZRCORI, ZSST
REAL_B :: ZT2, ZSN, ZH2, ZV1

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
  IF ( KBRD == 1 ) ICMXXX = ILFW + ILRIW + KCMXXX

!  - 1.2 -  boucle sur les wagons

  DO JWAG = 1 , KCOUNT(JOBS)
    IPOS = KPOS(JOBS,KPNLV(JOBS,JWAG))
    IPOSP1 = KPOS(JOBS,KPNLV(JOBS,JWAG)+1)
    PRESLOG = LOG(PRES(JOBS,JWAG))
    CALL CAINSU(ZLAT,PRESLOG,ZSTRET,1,IGPTSK)
    ZKZ  = QPOVZ(1,IGPTSK)
    ZA2  = QPOHZ(0,IGPTSK)**2
    ZNU2 = QRNU(0,IGPTSK)**2

!  localisation verticale de l'obs.
!  --------------------------------

    IF (PRES(JOBS,JWAG) >= PRESF5(JOBS,NFLEV)) THEN
      IPB=0
    ELSE
      DO JJPB = NFLEV-1 , 1 , -1
        IPB = JJPB + 1
        IF (PRES(JOBS,JWAG) > PRESF5(JOBS,JJPB)) GOTO 102
      ENDDO
      IPB = 1
      102 CONTINUE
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
    ZSN   = EMMSN(IABNOB)
    ZT2   = EMMT2(IABNOB)
    ZH2   = EMMH2(IABNOB)
    ZV1   = EMMV1(IABNOB)

    INUMB = INTREA(ROBSAR(IPOS+NCMVNM))

!   on ne veut pas de Q et de pwc pour le moment

    IF ( INUMB == NVNUMB( 6)  ) RETURN
    IF ( INUMB == NVNUMB( 63) ) RETURN

    IF ( INUMB == NVNUMB( 5) ) THEN

!  interpolation du champ d'humidite
!  ----------------------------------

      IF ( IPB == 1 ) THEN
!  l'obs. se trouve au-dessus du dernier niveau du modele.
        ZQVAL = ZHUM(1)
      ELSEIF ( IPB == 0 ) THEN
!  l'obs. se trouve au-dessous du dernier niveau du modele.
        ZQVAL = ZHUM(NFLEV)
      ELSE
!  cas normal : on interpole l'humidite lineairement en log(p)
        ZA    = (ZHUM(IPB-1)-ZHUM(IPB))/&
         &LOG(PRESF5(JOBS,IPB-1)/PRESF5(JOBS,IPB))
        ZB    = ZHUM(IPB)-ZA*LOG(PRESF5(JOBS,IPB))
        ZQVAL = ZA*LOG(PRES(JOBS,JWAG)) + ZB
      ENDIF

    ELSEIF ( INUMB == NVNUMB(1) .OR. INUMB == NVNUMB(2) .OR.&
            &INUMB == NVNUMB(3) .OR. INUMB == NVNUMB(4) .OR.&
            &INUMB == NVNUMB(8)                         ) THEN

!  interpolation du champ de geopotentiel
!  ---------------------------------------

      IF ( IPB == 1 ) THEN
! l'obs se trouve au-dessus du dernier niveau du modele
        ZQVAL = ZPHI(1)
      ELSEIF ( IPB == 0 ) THEN
! l'obs se trouve au-dessous du dernier niveau du modele
        ZQVAL = ZPHI(NFLEV)
      ELSE
! cas normal : on interpole le geopotentiel lineairement en log(p)
        ZA    = (ZPHI(IPB-1)-ZPHI(IPB))/&
         &LOG(PRESF5(JOBS,IPB-1)/PRESF5(JOBS,IPB))
        ZB    = ZPHI(IPB)-ZA*LOG(PRESF5(JOBS,IPB))
        ZQVAL = ZA*LOG(PRES(JOBS,JWAG)) + ZB
      ENDIF

    ENDIF

!  calcul et saisie de la valeur finale dans ROBSAR
!  ------------------------------------------------
    IF ( INUMB == NVNUMB( 5) ) THEN
      ROBSAR(IPOS+ICMXXX) = ZQVAL
    ELSEIF ( INUMB == NVNUMB( 1)) THEN
      ROBSAR(IPOS+ICMXXX) =FSIGU(ZQVAL/ZRCORI,ZA2,ZNU2)
      ROBSAR(IPOSP1+ICMXXX) = ROBSAR(IPOS+ICMXXX)
    ELSEIF ( INUMB == NVNUMB(3) .OR. INUMB == NVNUMB(4)  ) THEN
      ROBSAR(IPOS+ICMXXX) = ZQVAL
    ELSEIF ( INUMB == NVNUMB( 8)) THEN
      ROBSAR(IPOS+ICMXXX) = FSIGT(ZQVAL/RD,ZKZ)
    ELSEIF ( INUMB == NVNUMB(12)) THEN
      ROBSAR(IPOS+ICMXXX) = ZSST
    ELSEIF ( INUMB == NVNUMB(25) .OR. INUMB == NVNUMB(34) .OR.&
            &INUMB == NVNUMB(46)                          ) THEN
      ROBSAR(IPOS+ICMXXX) = ZSN
    ELSEIF ( INUMB == NVNUMB( 7)) THEN
      ROBSAR(IPOS+ICMXXX) = ZH2
    ELSEIF ( INUMB == NVNUMB(10)) THEN
      ROBSAR(IPOS+ICMXXX) = ZT2
    ELSEIF ( INUMB == NVNUMB(56)) THEN
      ROBSAR(IPOS+ICMXXX) = ZV1
      ROBSAR(IPOSP1+ICMXXX) = ROBSAR(IPOS+ICMXXX)
    ELSEIF ( INUMB == NVNUMB(62)) THEN
      ROBSAR(IPOS+ICMXXX) = ZV1
      ROBSAR(IPOSP1+ICMXXX) = ROBSAR(IPOS+ICMXXX)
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
