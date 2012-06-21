      SUBROUTINE CARH2Q
!--------------------------------------------------------------------
!  DK CARH2Q : Conversion des humidites relatives en humidites 
!  ---------   specifiques pour les TEMP
!--------------------------------------------------------------------
!  Sous-programme amont : CANARI
!  --------------------
!  Auteur               : Ph. Caille  06/97
!  ------
!  Modifications        : F. Veerse 01/12/97 Appel a CAIFC1
!--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,NMXWAG   ,NOBTOV   ,
     &            NOBNTV
      USE YOMANCS  , ONLY : RMDI     ,RDEGREES
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBPNT   ,MAPOMM   ,
     &            MUTILW   ,MPROTP   ,MNBOTP
      USE YOMCMDDR , ONLY : NCD1NUP  ,NCD1TO   ,NCD1AL
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMONM   ,NCMOTP   ,NCMOCH   ,NCMNLV   ,
     &            NCMBOX   ,NCMLAT   ,NCMLON   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMRDFL  ,NCMFLG   ,
     &            NCMDSTA  ,NCMDEV1  ,NCMDBLE  ,NCMESQN  ,NCMPPP   ,
     &            NCMPRL   ,NCMVAR   ,NCMOMN   ,NCMOMF   ,NCMFOE   ,
     &            NCMOER   ,NCMRER   ,NCMPER   ,NCMFGE   ,NCMFGC1  ,
     &            NCMFGC2  ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCT0   , ONLY : LCASIG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE QALBAR   , ONLY : LRESCPL  ,NRESECR
      USE QACTDO   , ONLY : LADTP
      USE QAOBEX   , ONLY : MOXPNT
      USE QABOIT   , ONLY : MPROBO   ,MNBOBO
      USE QACTEX   , ONLY : LAEOMF   ,NAEINC
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD

      IMPLICIT LOGICAL (L)


      REAL    , DIMENSION(:),     ALLOCATABLE :: ZOBS
      INTEGER , DIMENSION(:),     ALLOCATABLE :: INBHTP
      INTEGER , DIMENSION(:,:),   ALLOCATABLE :: ISUITET
      INTEGER , DIMENSION(:),     ALLOCATABLE :: INDEXT
      INTEGER , DIMENSION(:),     ALLOCATABLE :: IXADO

      INTEGER   ICODE(1000),IOBPNT(NOBTOT)
      INTEGER   ISUITE(1,1000),IWORK(65536),INDEX(1000)
      INTEGER   ISUITEB(1,NOBTOT),INDEXB(NOBTOT)
      INTEGER   INBOTP(JPNOTP),IPROTP(JPNOTP)
      REAL      ZWAGO(50000)

#include "fcobs.h"
#include "qabitu.h"
#include "fcttrm.h"

      INBOTP(:) = 0
      IPROTP(:) = 0

      WRITE (NULOUT,001)
 001  FORMAT(/,6X,24('*'),/,6X,'*   Debut de CARH2Q   *',/,6X,24('*'),/)

!--------------------------------------------------------------------------
!  - 1 -  Extension de ROBSAR via ZOBS
!         ----------------------------

      WRITE (NULOUT,101)

!  tri de toutes les observations (-> MOXPNT)
!  ------------------------------------------

      INBOBS = MOBDD1(NCD1TO,1)

      ALLOCATE (ISUITET(1,INBOBS))
      ALLOCATE (INDEXT(INBOBS))
      ALLOCATE (IXADO(INBOBS))
      WRITE (NULOUT,102) 'ISUITET   ',SIZE(ISUITET)
      WRITE (NULOUT,102) 'INDEXT    ',SIZE(INDEXT)
      WRITE (NULOUT,102) 'IXADO     ',SIZE(IXADO)

      DO JO=1,INBOBS
        IADO = MOXPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        ISUITET(1,JO) = JO + IOTP*1000000
      ENDDO

      IMODE   = 0
      IRECL   = 1
      IKEYL   = 8
      IRADSIZ = 2

      CALL ORDERS(IMODE,IWORK,ISUITET,INDEXT,INBOBS,IRECL,IKEYL,IRADSIZ)

      DO JO=1,INBOBS
        IXADO(JO) = MOXPNT( MOD( ISUITET(1,INDEXT(JO)) , 1000000 ) )
      ENDDO

      ITYPO = 0

      DO JO=1,INBOBS
        IADO = IXADO(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          IPROTP(ITYPO) = JO - 1
        ENDIF
        INBOTP(IOTP) = INBOTP(IOTP) + 1
      ENDDO

      ALLOCATE (INBHTP(INBOTP(NTEMP)))
      WRITE (NULOUT,102) 'INBHTP    ',SIZE(INBHTP)
      INBHTP = 0

!  recherche du nombre de wagons a ajouter
!  ---------------------------------------

      ILNOBS = MOBDD1(NCD1AL,1)
      ILNSUP = 0
      DO JO=1,INBOTP(NTEMP)
        IADO = IXADO(IPROTP(NTEMP)+JO)
        IHLN = INT(ROBSAR(IADO+NCMHLN))
        IBLN = INT(ROBSAR(IADO+NCMBLN))
        INBW = INT(ROBSAR(IADO+NCMNLV))
        IOTP = INTREA( ROBSAR(IADO+NCMOTP) )
        IOCH = INTREA( ROBSAR(IADO+NCMOCH) )
        ICDT = IBITS(IOCH,NCDTBP,NCDTOC)
        ZLAT = REAL( INT(ROBSAR(IADO+NCMLAT)*RDEGREES*1000.) ) * 0.001
        ZLON = REAL( INT(ROBSAR(IADO+NCMLON)*RDEGREES*1000.) ) * 0.001
        INW  = 0

        ISELECT = 0
        IF ( IOTP.EQ.NTEMP .AND. LADTP )
     &     CALL CAILLO(IOTP,ICDT,ZLAT,ZLON,ISELECT)

        IF ( ISELECT.EQ.1 ) THEN
          DO JW=1,INBW
            IADW = IADO + IHLN + (JW-1)*IBLN
            IVNM = INT(ROBSAR(IADW+NCMVNM))
            IF ( IVNM.EQ.NVNUMB(5) .OR. IVNM.EQ.NVNUMB(8) ) THEN
              INW  = INW + 1
              ISUITE(1,INW) = NINT(ROBSAR(IADW+NCMPPP)/10.)*100000
     &         + IVNM*1000 + JW
            ENDIF
          ENDDO

          IMODE   = 0
          IRECL   = 1
          IKEYL   = 8
          IRADSIZ = 2

          CALL ORDERS(IMODE,IWORK,ISUITE,INDEX,INW,IRECL,IKEYL,
     &                IRADSIZ)

          ICODE = 0
          INWH  = 0

          DO JW=1,INW-1
            IF ( ICODE(JW).EQ.0 ) THEN
              JW1   = MOD( ISUITE(1,INDEX(JW)) , 1000 )
              IVNM1 = MOD( ISUITE(1,INDEX(JW))/1000 , 100 )
              IADW1 = IADO + IHLN + (JW1-1)*IBLN
              ZPPP1 = ROBSAR(IADW1+NCMPPP)
              JW2   = MOD( ISUITE(1,INDEX(JW+1)) , 1000 )
              IVNM2 = MOD( ISUITE(1,INDEX(JW+1))/1000 , 100 )
              IADW2 = IADO + IHLN + (JW2-1)*IBLN
              ZPPP2 = ROBSAR(IADW2+NCMPPP)
              IF ( ABS(ZPPP1-ZPPP2).LE.5..AND.IVNM1.NE.IVNM2 ) THEN
                INWH        = INWH + 1
                ICODE(JW)   = 1
                ICODE(JW+1) = 1
              ELSE
                ICODE(JW) = 1
              ENDIF
            ENDIF
          ENDDO
          ILNSUP     = ILNSUP + INWH*IBLN
          INBHTP(JO) = INWH * IBLN
        ELSE
          INBHTP(JO) = 0
        ENDIF
      ENDDO

!  Copie de ROBSAR sur ZOBS etendu
!  -------------------------------

      ILNOBS = ILNOBS + ILNSUP
      ALLOCATE(ZOBS(ILNOBS))
      WRITE (NULOUT,102) 'ZOBS      ',SIZE(ZOBS)
 101  FORMAT(/'   Allocation de tableaux ',/,3X,22('-'),/)
 102  FORMAT(' tableau ',A10,' alloue ',I8)

      IFIN = 0

      DO JO=1,INBOTP(NSYNOP)
        IADO = IXADO(IPROTP(NSYNOP)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NAIREP)
        IADO = IXADO(IPROTP(NAIREP)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NSATOB)
        IADO = IXADO(IPROTP(NSATOB)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NDRIBU)
        IADO = IXADO(IPROTP(NDRIBU)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NPILOT)
        IADO = IXADO(IPROTP(NPILOT)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NSATEM)
        IADO = IXADO(IPROTP(NSATEM)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NPAOB)
        IADO = IXADO(IPROTP(NPAOB)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NSCATT)
        IADO = IXADO(IPROTP(NSCATT)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NRARAD)
        IADO = IXADO(IPROTP(NRARAD)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFIN = IFIN + IRLN
      ENDDO

      DO JO=1,INBOTP(NTEMP)
        IADO = IXADO(IPROTP(NTEMP)+JO)
        IRLN = INT(ROBSAR(IADO+NCMRLN))
        DO JW=1,IRLN
          ZOBS(IFIN+JW) = ROBSAR(IADO+JW)
        ENDDO
        IFINB = IFIN + IRLN
        DO JW=1,INBHTP(JO)
          ZOBS(IFINB+JW) = RMDI
        ENDDO
        IRLN = IRLN + INBHTP(JO)
        ZOBS(IFIN+NCMRLN) = REAL(IRLN)
        IFIN = IFIN + IRLN
      ENDDO

      IF ( IFIN.NE.ILNOBS ) THEN
        WRITE (NULOUT,103) IFIN,ILNOBS
 103    FORMAT(/,' Probleme dans CARH2Q pour la nouvelle allocation ',
     &   'de ROBSAR ',//,' IFIN   = ',I12,/,' ILNOBS = ',I12,//)
        STOP
      ENDIF

!  Nouvelle initialisation de ROBSAR
!  ---------------------------------

      IF ( ALLOCATED(ROBSAR) ) DEALLOCATE(ROBSAR)
      ALLOCATE(ROBSAR(ILNOBS))
      WRITE (NULOUT,102) 'ROBSAR    ',SIZE(ROBSAR)

      DO J=1,IFIN
        ROBSAR(J) = ZOBS(J)
      ENDDO

      DEALLOCATE(ZOBS)
      DEALLOCATE(INBHTP)

      NOBSLN           = ILNOBS
      MOBDD1(NCD1AL,1) = ILNOBS

      CALL CASTRO

      DO JO=1,NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        ISUITET(1,JO) = JO + IOTP*1000000
      ENDDO

      IMODE   = 0
      IRECL   = 1
      IKEYL   = 8
      IRADSIZ = 2

      CALL ORDERS(IMODE,IWORK,ISUITET,INDEXT,NOBTOT,IRECL,IKEYL,IRADSIZ)

      DO JO=1,NOBTOT
        IXADO(JO) = MOBPNT( MOD( ISUITET(1,INDEXT(JO)) , 1000000 ) )
      ENDDO
      DO JO=1,NOBTOT
        MOBPNT(JO) = IXADO(JO)
      ENDDO

      ITYPO  = 0
      MNBOTP = 0
      MPROTP = 0

      DO JO=1,NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          MPROTP(ITYPO) = JO - 1
        ENDIF
        MNBOTP(IOTP) = MNBOTP(IOTP) + 1
      ENDDO

!--------------------------------------------------------------------------
!  - 2 -  Saisie des humidites specifiques
!         --------------------------------

      DO JO=1,MNBOTP(NTEMP)
        IADO  = MOBPNT(MPROTP(NTEMP)+JO)
        IHLN  = INT(ROBSAR(IADO+NCMHLN))
        IBLN  = INT(ROBSAR(IADO+NCMBLN))
        IBFL  = INT(ROBSAR(IADO+NCMBFL))
        IBRIL = INT(ROBSAR(IADO+NCMBRIL))
        INBW  = INT(ROBSAR(IADO+NCMNLV))
        INW   = 0
        INWHS = 0
        IADHS = IADO + IHLN + INBW*IBLN

        DO JW=1,INBW
          IADW = IADO + IHLN + (JW-1)*IBLN
          IVNM = INT(ROBSAR(IADW+NCMVNM))
          IF ( IVNM.EQ.NVNUMB(5) .OR. IVNM.EQ.NVNUMB(8) ) THEN
            INW  = INW + 1
            ISUITE(1,INW) = NINT(ROBSAR(IADW+NCMPPP)/10.)*100000 +
     &       IVNM*1000 + JW
          ENDIF
        ENDDO

        IMODE   = 0
        IRECL   = 1
        IKEYL   = 8
        IRADSIZ = 2

        CALL ORDERS(IMODE,IWORK,ISUITE,INDEX,INW,IRECL,IKEYL,IRADSIZ)

        ICODE = 0

        DO JW=1,INW-1
          IF ( ICODE(JW).EQ.0 ) THEN
            JW1   = MOD( ISUITE(1,INDEX(JW)) , 1000 )
            IVNM1 = MOD( ISUITE(1,INDEX(JW))/1000 , 100 )
            IADW1 = IADO + IHLN + (JW1-1)*IBLN
            ZPPP1 = ROBSAR(IADW1+NCMPPP)
            ZOER1 = ROBSAR(IADW1+NCMOER)
            JW2   = MOD( ISUITE(1,INDEX(JW+1)) , 1000 )
            IVNM2 = MOD( ISUITE(1,INDEX(JW+1))/1000 , 100 )
            IADW2 = IADO + IHLN + (JW2-1)*IBLN
            ZPPP2 = ROBSAR(IADW2+NCMPPP)
            ZOER2 = ROBSAR(IADW2+NCMOER)

            IF ( ABS(ZPPP1-ZPPP2).LE.5. .AND. IVNM1.NE.IVNM2 ) THEN
              IADHSB      = IADHS + IBFL + IBRIL
              ICODE(JW)   = 1
              ICODE(JW+1) = 1

              ZP          = ZPPP1
              ZPEE        = 0.
              ZQEEFH      = 0.
              ZQEEFP      = 0.
              ZQEEFT      = 0.

              IF ( IVNM1.EQ.NVNUMB(5) ) THEN
                IADHR  = IADW1
                ZT     = ROBSAR(IADW2+NCMVAR)
                ZTEE   = ROBSAR(IADW2+NCMOER)
                ITFLG  = INT(ROBSAR(IADW2+NCMFLG))
                ZHU    = ROBSAR(IADW1+NCMVAR)
                ZHUEE  = ROBSAR(IADW1+NCMOER)
                IHUFLG = INT(ROBSAR(IADW1+NCMFLG))
              ELSE
                IADHR  = IADW2
                ZT     = ROBSAR(IADW1+NCMVAR)
                ZTEE   = ROBSAR(IADW1+NCMOER)
                ITFLG  = INT(ROBSAR(IADW1+NCMFLG))
                ZHU    = ROBSAR(IADW2+NCMVAR)
                ZHUEE  = ROBSAR(IADW2+NCMOER)
                IHUFLG = INT(ROBSAR(IADW2+NCMFLG))
              ENDIF

!  calcul de l'humidite specifique et de l'erreur d'obs.
!  -----------------------------------------------------

              ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
              ZES    = FOEW(ZT,ZDELTA)
              ZESOP  = ZES / ZP
              ZQS    = FOQS(ZESOP)
              ZQ     = ZHU * ZQS
              ZQ     = FOQS(ZHU*ZESOP)
              ZQEEFH = ZQS * ZHUEE
              ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA)) 
              ZQEEFT = ZQEEFT * ZHU * ZTEE

              ITFCO  = KBITLU(ITFLG,1,1)
              ITFPC  = KBITLU(ITFLG,2,1)
              ITFPI  = KBITLU(ITFLG,3,1)
              ITFIN  = KBITLU(ITFLG,4,1)
              IHUFCO = KBITLU(IHUFLG,1,1)
              IHUFPC = KBITLU(IHUFLG,2,1)
              IHUFPI = KBITLU(IHUFLG,3,1)
              IHUFIN = KBITLU(IHUFLG,4,1)
              IQFLG  = 0

              IF ( ITFIN+IHUFIN.GE.1 ) THEN
                IQFLG = KBIT1OU0(IQFLG,1,4)
                IQFLG = KBIT1OU0(IQFLG,0,3)
                IQFLG = KBIT1OU0(IQFLG,0,2)
                IQFLG = KBIT1OU0(IQFLG,0,1)
              ELSEIF ( ITFPI+IHUFPI.GE.1 ) THEN
                IQFLG = KBIT1OU0(IQFLG,0,4)
                IQFLG = KBIT1OU0(IQFLG,1,3)
                IQFLG = KBIT1OU0(IQFLG,0,2)
                IQFLG = KBIT1OU0(IQFLG,0,1)
              ELSEIF ( ITFPC+IHUFPC.GE.1 ) THEN
                IQFLG = KBIT1OU0(IQFLG,0,4)
                IQFLG = KBIT1OU0(IQFLG,0,3)
                IQFLG = KBIT1OU0(IQFLG,1,2)
                IQFLG = KBIT1OU0(IQFLG,0,1)
              ELSEIF ( ITFCO+IHUFCO.GE.1 ) THEN
                IQFLG = KBIT1OU0(IQFLG,0,4)
                IQFLG = KBIT1OU0(IQFLG,0,3)
                IQFLG = KBIT1OU0(IQFLG,0,2)
                IQFLG = KBIT1OU0(IQFLG,1,1)
              ENDIF

              ROBSAR(IADHS+NCMVNM)    = REAL(NVNUMB(63))
              ROBSAR(IADHS+NCMVCO)    = ROBSAR(IADHR+NCMVCO)
              ROBSAR(IADHS+NCMRDFL)   = ROBSAR(IADHR+NCMRDFL)
              ROBSAR(IADHS+NCMFLG)    = REAINT(IQFLG)
              ROBSAR(IADHS+NCMDSTA)   = ROBSAR(IADHR+NCMDSTA)
              ROBSAR(IADHS+NCMDEV1)   = ROBSAR(IADHR+NCMDEV1)
              ROBSAR(IADHS+NCMDBLE)   = ROBSAR(IADHR+NCMDBLE)
              ROBSAR(IADHS+NCMESQN)   = ROBSAR(IADHR+NCMESQN)
              ROBSAR(IADHS+NCMPPP)    = ROBSAR(IADHR+NCMPPP)
              ROBSAR(IADHS+NCMPRL)    = ROBSAR(IADHR+NCMPRL)
              ROBSAR(IADHS+NCMVAR)    = ZQ
              ROBSAR(IADHS+NCMOMN)    = RMDI
              ROBSAR(IADHS+NCMOMF)    = RMDI
!                ROBSAR(IADHS+NCMFOE)    = ZQEEFH + ZQEEFT
!                ROBSAR(IADHS+NCMOER)    = ZQEEFH + ZQEEFT
              ROBSAR(IADHS+NCMFOE)    = ZQEEFH
              ROBSAR(IADHS+NCMOER)    = ZQEEFH
              ROBSAR(IADHS+NCMRER)    = ROBSAR(IADHR+NCMRER)
              ROBSAR(IADHS+NCMPER)    = ROBSAR(IADHR+NCMPER)
              ROBSAR(IADHS+NCMFGE)    = RMDI
              ROBSAR(IADHS+NCMFGC1)   = RMDI
              ROBSAR(IADHS+NCMFGC2)   = RMDI
              ROBSAR(IADHSB+NCMRBPIO) = LOG(ROBSAR(IADHR+NCMPPP))
              IADHS = IADHS + IBLN
              INWHS = INWHS + 1
            ELSE
              ICODE(JW) = 1
            ENDIF

          ENDIF
        ENDDO

        ROBSAR(IADO+NCMNLV) = INBW + INWHS
      ENDDO

!--------------------------------------------------------------------------
!  - 3 -  Tri des wagons pour les TEMP, par pressions decroissantes
!         ---------------------------------------------------------

      DO JO=1,MNBOTP(NTEMP)
        IADO  = MOBPNT(MPROTP(NTEMP)+JO)
        IHLN  = INT(ROBSAR(IADO+NCMHLN))
        IBLN  = INT(ROBSAR(IADO+NCMBLN))
        IBFL  = INT(ROBSAR(IADO+NCMBFL))
        IBRIL = INT(ROBSAR(IADO+NCMBRIL))
        INLV  = INT(ROBSAR(IADO+NCMNLV))

        DO JW=1,INLV
          IADW = IADO + IHLN + (JW-1)*IBLN
          IVNM = INT(ROBSAR(IADW+NCMVNM))
          IF ( IVNM.EQ.7 ) IVNM = 31
          IF ( ROBSAR(IADW+NCMPPP).NE.RMDI ) THEN
            IPPP = 13000 - INT(ROBSAR(IADW+NCMPPP)/10.)
          ELSE
            IPPP = 13000
          ENDIF
          ISUITE(1,JW) = IPPP*1000000 + IVNM*1000 + JW
        ENDDO

        IMODE   = 0
        IRECL   = 1
        IKEYL   = 8
        IRADSIZ = 2

        CALL ORDERS(IMODE,IWORK,ISUITE,INDEX,INLV,IRECL,IKEYL,IRADSIZ)

        IDW = 0
        DO JW=1,INLV
          JWC  = MOD( ISUITE(1,INDEX(JW)) , 1000 )
          IADW = IADO + IHLN + (JWC-1)*IBLN
          DO JIW=1,IBLN
            IF ( INT(ROBSAR(IADW+NCMVNM)).EQ.31 )
     &           ROBSAR(IADW+NCMVNM) = REAL(7)
            ZWAGO(IDW+JIW) = ROBSAR(IADW+JIW)
          ENDDO
          IDW = IDW + IBLN
        ENDDO
        IADW = IADO + IHLN
        DO JIW=1,IDW
          ROBSAR(IADW+JIW) = ZWAGO(JIW)
        ENDDO
      ENDDO

!--------------------------------------------------------------------------
!  - 4 -  Nouveau tri des observations et initialisations diverses
!         --------------------------------------------------------

      MNBOTP = 0

      DO JO = 1 , NOBTOT
        IADO  = MOBPNT(JO)
        IABOX = 0
        CALL CABOTU (ROBSAR(IADO+NCMLAT),ROBSAR(IADO+NCMLON),IABOX)
        ROBSAR(IADO+NCMBOX) = REAINT(IABOX)
      ENDDO

      DO JO = 1 , NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        IBOX = INTREA(ROBSAR(IADO+NCMBOX))
        ISUITEB(1,JO) = JO + IBOX*100000 + IOTP*100000000
      ENDDO

      IMODE   = 0
      IRECL   = 1
      IKEYL   = 8
      IRADSIZ = 2

      CALL ORDERS(IMODE,IWORK,ISUITEB,INDEXB,NOBTOT,IRECL,IKEYL,
     &            IRADSIZ)

      DO JO = 1 , NOBTOT
        IOBPNT(JO) = MOBPNT( MOD( ISUITEB(1,INDEXB(JO)) , 100000 ) )
      ENDDO
      DO JO = 1 , NOBTOT
        MOBPNT(JO) = IOBPNT(JO)
      ENDDO

      ITYPO = 0

      DO JO = 1 , NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          MPROTP(ITYPO) = JO - 1
        ENDIF
        MNBOTP(IOTP) = MNBOTP(IOTP) + 1
      ENDDO

      NOBTOV = MNBOTP(NSATEM) + MNBOTP(NRARAD)
      NOBNTV = NOBTOT - NOBTOV

      DO JTO = 1 , JPNOTP
        INOTOT = 0
        INUBAV = 0
        IF  ( MNBOTP(JTO).EQ.0 ) CYCLE

        IF ( JTO.GT.1 ) THEN
          DO JO = 1 , JTO-1
            INOTOT = INOTOT + MNBOTP(JO)
          ENDDO
        ENDIF

        DO JO = 1 , MNBOTP(JTO)
          INUMBO = INTREA(ROBSAR(MOBPNT(MPROTP(JTO)+JO)+NCMBOX))
          IF ( INUMBO.NE.INUBAV ) MPROBO(INUMBO,JTO) = INOTOT + JO
          MNBOBO(INUMBO,JTO) = MNBOBO(INUMBO,JTO) + 1
          INUBAV = INUMBO
        ENDDO

      ENDDO

      INDTOV = 0
      INDNTV = 0
      INOWT  = 0

      DO JO = 1 , NOBTOT
        IADO   = MOBPNT(JO)
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        INDOBS = INTREA(ROBSAR(IADO+NCMOTP))
        INBWAG = INTREA(ROBSAR(IADO+NCMNLV))
        IF ( INDOBS.EQ.NSATEM .OR. INDOBS.EQ.NRARAD ) THEN
          INDTOV     = INDTOV + 1
          MAPOMM(JO) = INDTOV
        ELSE
          INDNTV     = INDNTV + 1
          MAPOMM(JO) = INDNTV
        ENDIF
        ROBSAR(IADO+NCMONM) = 1000000*MAPOMM(JO) + JO
        DO JW = 1 , INBWAG
          IADW  = IADO + ICMHLN + (JW-1)*ICMBLN
          INOWT = INOWT + 1
          ROBSAR(IADW+NCMESQN) = INOWT
        ENDDO
      ENDDO

      NMXWAG = INOWT
      IF (ALLOCATED(MUTILW)) DEALLOCATE(MUTILW)
      ALLOCATE( MUTILW(NMXWAG) )
      MUTILW(:) = 0

!--------------------------------------------------------------------------
!  - 5 -  Calcul des residus observes
!         ---------------------------

      WRITE (NULOUT,*) '  '
      WRITE (NULOUT,*) ' initialisation des residus en fin de CARH2Q '
      WRITE (NULOUT,*) '  '
      NRESECR = NCMOMF
      LRESCPL = .NOT.LAEOMF
      LCASIG  = .NOT.LAEOMF
      CALL CADAVR
      MOBDD1(NCD1NUP,1) = 0
      IF (NAEINC.EQ.1) CALL CAIFC1

!--------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CARH2Q
