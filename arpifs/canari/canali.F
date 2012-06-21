      SUBROUTINE CANALI
!-----------------------------------------------------------------------
!     CANALI : Lecture et impression des NAMELIST utilisees dans
!     ------   l'analyse par interpolation optimale CANARI

!    Auteurs : AAD team
!-----------------------------------------------------------------------
!  But : Lecture et impression des NAMELIST gerant l'analyse
!  ---
!  Sequence d'appel     : CALL CANALI
!  ----------------
!  Arguments d'entree   : implicites via les COMMON
!  ------------------
!  Arguments de sortie  : implicites via les COMMON
!  -------------------
!  Sous-programme amont : CAN1
!  --------------------
!  COMMON utilises      : PARDIMO - YOMDIM - YOMDIMO - YOMLUN
!  ---------------        QALORI - QACTEX - QACTDO - QACTAN - QAIMPO
!                         QAMCOK - QAPAVU - QAPREX - QADOCK

!  NAMELIST utilisees   : NALORI - NACTEX - NACTDO -  NAIMPO
!  ------------------     NAMCOK - NADOCK
!  Algorithme :
!  ----------
!------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE QAPAVU   , ONLY : JPPXZ    ,JPPXT    ,JPPXU    ,JPPXV    ,
     &            JPPXDZ   ,JPPXHU   ,JPPXST   ,JPPXSN
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NOBFNUM
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMPM3A  , ONLY : NLON     ,NGL      ,NTINC    ,NPMSTART ,
     &            NKVERT   ,QPRES    ,CCEXP    ,LTESK3D  ,LOPE     ,
     &            LCORR    ,LVERT    ,LASS     ,LRTRJ    ,LWTRJ    ,
     &            LP0      ,NPOINT   ,NINC     ,MPARAM   ,MSMAX    ,
     &            MLON     ,MGL      ,MSEFRE   ,LOPP
      USE YOMPM3B  , ONLY : QVALH    ,QVBH     ,NVERT
      USE YOMGEM   , ONLY : VP00     ,NBDYSZ
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM
      USE YOMCT0   , ONLY : LELAM
      USE QALORI   , ONLY : RCALPH   ,RCAUTE   ,RCAPRP   ,NCAMNS   ,
     &            NCAPLS
      USE QACTEX   , ONLY : LAEINC   ,LAEOBS   ,LAERH2Q  ,LAEOMF   ,
     &            LAEOMN   ,LAECHK   ,LAEPDS   ,LAEUVT   ,LAEHUM   ,
     &            LAET2M   ,LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST   ,
     &            LAEICS   ,LAECDS   ,LAESTU   ,LAESTA   ,LAEWIO   ,
     &            LAERFO   ,LAEOCH   ,LAEFCQ   ,LAEKAL   ,LCAPACH  ,
     &            LSONLY   ,NAEINC   ,RCLIMCA  ,RCLISST  ,RLISWS
      USE YOMOBS   , ONLY : NOBSHOR  ,NSUSDO
      USE YOMDPHY  , ONLY : NVCAN
      USE QACOBS   , ONLY : OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON
      USE QACTDO   , ONLY : LADSY    ,LADSY1   ,LADSY2   ,LADSY3   ,
     &            LADSY4   ,LADAI    ,LADAI1   ,LADAI2   ,LADAI3   ,
     &            LADSB    ,LADSB1   ,LADSB2   ,LADSB3   ,LADSB4   ,
     &            LADSB5   ,LADDR    ,LADDR1   ,LADDR2   ,LADDR3   ,
     &            LADDR4   ,LADTP    ,LADTP1   ,LADTP2   ,LADPL    ,
     &            LADPL1   ,LADPL2   ,LADST    ,LADST1   ,LADST2   ,
     &            LADST3   ,LADPB    ,LADPB1   ,LADSC    ,LADSC1   ,
     &            LADRA    ,LADRA1
      USE YOMANA   , ONLY : ALATNB   ,ALATSB   ,ALONWB   ,ALONEB   ,
     &            ALEVINF  ,ALEVSUP
      USE QACTAN   , ONLY : NCANLI   ,NCANLS
      USE QAIMPO   , ONLY : LAVISO   ,LAVOLO   ,LAVORO   ,LAVOCQ   ,
     &            LAVOAN   ,NBSYVO   ,NBAIVO   ,NBSBVO   ,NBDRVO   ,
     &            NBTPVO   ,NBPLVO   ,NBSTVO   ,NINDVO   ,NBCLVO
      USE QAMCOK   , ONLY : RCOEFK
      USE QAGPSF   , ONLY : RCAPER
      USE QAPREX   , ONLY : JPANAL   ,NAPS     ,NATT     ,NAUV     ,
     &            NAHU     ,NAT2     ,NAH2     ,NAV1     ,NASN     ,NAST
      USE QADOCK   , ONLY : NMXGBA   ,NMXGQA   ,QDSTRA   ,QDSTVA   ,
     &            MINMA

      IMPLICIT LOGICAL (L)

#include "nampm3d.h"
#include "nalori.h"
#include "nactex.h"
#include "nactdo.h"
#include "naimpo.h"
#include "namcok.h"
#include "nadock.h"

      REAL ZVALH(0:99),ZVBH(0:99)

      WRITE (NULOUT,801)

!--------------------------------------------------------------------
!  - 1 - Initialisation de NALORI (ex-CASNOI) et QALORI.
!        ----------------------------------------------

!  - 1.1 -  initialisation de NALORI et QALORI

      RCALPH=0.
      RCAUTE=0.
      RCAPRP=0.
      NCAMNS=0
      NCAPLS=0

!  - 1.2 -  lecture de NALORI

      CALL POSNAM(NULNAM,'NALORI')
      READ (NULNAM,NALORI,ERR=701,END=713)

!  - 1.3 -  impression de NALORI

      WRITE (NULOUT,811) RCALPH , RCAUTE

!--------------------------------------------------------------------
!  - 2 -  Initialisation et impression de NACTEX.
!         --------------------------------------

!  - 2.1 -  initialisation de NACTEX

      LAEINC  = .FALSE.
      LAEOBS  = .FALSE.
      LAERH2Q = .FALSE.
      LAEOMF  = .FALSE.
      LAEOMN  = .FALSE.
      LAECHK  = .FALSE.
      LAEPDS  = .FALSE.
      LAEUVT  = .FALSE.
      LAEHUM  = .FALSE.
      LAET2M  = .FALSE.
      LAEH2M  = .FALSE.
      LAEV1M  = .FALSE.
      LAESNM  = .FALSE.
      LAESST  = .FALSE.
      LAEICS  = .FALSE.
      LAECDS  = .FALSE.
      LAESTU  = .FALSE.
      LAESTA  = .FALSE.
      LAEKAL  = .FALSE.
      LAEWIO  = .FALSE.
      LAERFO  = .FALSE.
      LAEOCH  = .FALSE.
      LAEFCQ  = .FALSE.
      LCAPACH = .FALSE.
      LSONLY  = .FALSE.
      NAEINC  = 0
      RCLIMCA = 0.0
      RCLISST = 0.0
      RLISWS  = 0.0

!  - 2.2 -  lecture de NACTEX

      CALL POSNAM(NULNAM,'NACTEX')
      READ (NULNAM,NACTEX,ERR=703,END=715)

!  - 2.3 -  impression de NACTEX

      WRITE (NULOUT,802) LAEINC , LAEOBS , LAERH2Q, LAEOMF , LAEOMN ,
     &                   LAECHK , LAEPDS , LAEUVT , LAEHUM , LAET2M , 
     &                   LAEH2M , LAEV1M , LAESNM
      WRITE (NULOUT,803) LAESST , LAEICS , LAECDS , LAESTU , 
     &                   LAESTA , LAEKAL , LAEWIO , LAERFO ,
     &                   LAEOCH , LAEFCQ , LCAPACH, LSONLY ,
     &                   NAEINC , RCLIMCA, RCLISST, RLISWS

!  - 2.4 -  Initialisation de ce qu'il faut pour extraire des
!           variances necessaires a la conf 351 en consommant
!           le moins de memoire possible      !!!

      IF (LSONLY) THEN
         LAEUVT  = .FALSE.
         LAEHUM  = .FALSE.
      ENDIF

      IF (LAEKAL) THEN

        NKVERT = 6
        MSMAX  = 42
        MLON   = 128
        MGL    = 64

        ZVALH(0) =  0.000000         /  VP00
        ZVALH(1) =  22632.414504     /  VP00
        ZVALH(2) =  27158.897404     /  VP00
        ZVALH(3) =  20369.173053     /  VP00
        ZVALH(4) =  9052.965802      /  VP00
        ZVALH(5) =  0.000000         /  VP00
        ZVALH(6) =  0.000000         /  VP00

        ZVBH(0) =   0.0000000000
        ZVBH(1) =   0.0000000000
        ZVBH(2) =    .1827433601
        ZVBH(3) =    .4611725603 
        ZVBH(4) =    .7482300804 
        ZVBH(5) =    .9568584003 
        ZVBH(6) =   1.0000000000

!   Read specified namelist
        CALL POSNAM(NULNAM,'NAMPM3D')
        READ(NULNAM,NAMPM3D)
        MSEFRE = (MSMAX+1)*(MSMAX+2)

        ALLOCATE(NVERT (0:NKVERT))
        ALLOCATE(RCAPER(3,NKVERT,NBDYSZ))
        ALLOCATE(QVALH(0:NKVERT))
        ALLOCATE(QVBH (0:NKVERT))
        DO JVERT = 0 , NKVERT
          QVALH(JVERT) = ZVALH(JVERT)
          QVBH (JVERT) = ZVBH (JVERT)
        ENDDO
        RCAPER(:,:,:)=0.

        WRITE(NULOUT,9900)
        WRITE(NULOUT,9990)
     &   'RCAPER    ',SIZE(RCAPER    ),SHAPE(RCAPER    )
        WRITE(NULOUT,9990)
     &   'NVERT     ',SIZE(NVERT     ),SHAPE(NVERT     )
        WRITE(NULOUT,9990)
     &   'QVALH     ',SIZE(QVALH     ),SHAPE(QVALH     )
        WRITE(NULOUT,9990)
     &   'QVBH      ',SIZE(QVBH      ),SHAPE(QVBH      )

      ENDIF

 9900 FORMAT(/,' ALLOCATION TABLEAUX SPECIAUX POUR C351 : ',/)
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!--------------------------------------------------------------------
!  - 3 -  Initialisation et impression de NACTDO.
!         --------------------------------------

      WRITE (NULOUT,814) OBNLAT,OBSLAT,OBWLON,OBELON,
     &                   NOBFNUM,NOBSHOR,NSUSDO

!  - 3.1 -  initialisation de NACTDO

      LADSY  = .TRUE.
      LADSY1 = .TRUE.
      LADSY2 = .TRUE.
      LADSY3 = .TRUE.
      LADSY4 = .TRUE.
      LADAI  = .TRUE.
      LADAI1 = .TRUE.
      LADAI2 = .TRUE.
      LADAI3 = .TRUE.
      LADSB  = .TRUE.
      LADSB1 = .TRUE.
      LADSB2 = .TRUE.
      LADSB3 = .TRUE.
      LADSB4 = .TRUE.
      LADSB5 = .TRUE.
      LADDR  = .TRUE.
      LADDR1 = .TRUE.
      LADDR2 = .TRUE.
      LADDR3 = .TRUE.
      LADDR4 = .TRUE.
      LADTP  = .TRUE.
      LADTP1 = .TRUE.
      LADTP2 = .TRUE.
      LADPL  = .TRUE.
      LADPL1 = .TRUE.
      LADPL2 = .TRUE.
      LADST  = .TRUE.
      LADST1 = .TRUE.
      LADST2 = .TRUE.
      LADST3 = .TRUE.
      LADPB  = .FALSE.
      LADPB1 = .FALSE.
      LADSC  = .FALSE.
      LADSC1 = .FALSE.
      LADRA  = .FALSE.
      LADRA1 = .FALSE.

!  - 3.2 -  lecture de NACTDO

      CALL POSNAM(NULNAM,'NACTDO')
      READ (NULNAM,NACTDO,ERR=705,END=717)

!  - 3.3 -  impression de NACTDO

      WRITE (NULOUT,806) LADSY,LADAI,LADSB,LADDR,LADTP,LADPL,LADST,
     &                   LADPB,LADSC,LADRA
      WRITE (NULOUT,804) LADSY1,LADSY2,LADSY3,LADSY4,
     &                   LADAI1,LADAI2,LADAI3,
     &                   LADSB1,LADSB2,LADSB3,LADSB4,LADSB5,
     &                   LADDR1,LADDR2,LADDR3,LADDR4
      WRITE (NULOUT,805) LADTP1,LADTP2,
     &                   LADPL1,LADPL2,
     &                   LADST1,LADST2,LADST3,
     &                   LADPB1,
     &                   LADSC1,
     &                   LADRA1

!-----------------------------------------------------------------------
!  - 4 -  Initialisation de QACTAN (niveaux du domaine d'analyse).
!         Mise a jour du masque selon le domaine a analyser.
!         Impression de NAMANA (domaine d'analyse pour ARPEGE).
!         -------------------------------------------------------

!  - 4.1 -  initialisation de QACTAN

      NCANLI = 1
      NCANLS = NFLEVG

!  - 4.2 -  verification de la taille du buffer des champs
!           points de grille speciaux pour CANARI

      IF (NVCAN.LT.8) THEN
        WRITE (NULOUT,*) ' --> probleme sur NVCAN = ',NVCAN
        CALL ABOR1(' ** Pb dans CANALI : NVCAN trop petit ** ')
      ENDIF

!  - 4.3 -  prise en compte d'un domaine d'analyse reduit

      IF ( LAEPDS .OR. LAEUVT .OR. LAEHUM .OR. LAET2M .OR. LAEH2M .OR.
     &     LAEV1M .OR. LAESNM .OR. LAESST .OR. LAEICS .OR. LAECDS ) THEN

! sur l'horizontale (pour ARPEGE seulement):
        IF ( .NOT.LELAM ) THEN
!    --> possibilite non implementee !
          ALATNB=90.
          ALATSB=-90.
          ALONWB=-180.
          ALONEB=180.
          WRITE (NULOUT,813) ALATNB,ALATSB,ALONWB,ALONEB,ALEVINF,ALEVSUP
        ENDIF

! sur la verticale:
!    --> non implemente (calcul NCANLI et NCANLS selon ALEVINF et ALEVSUP)

        WRITE (NULOUT,808) NCANLI,NCANLS

      ENDIF

!-----------------------------------------------------------------------
!  - 5 -  Initialisation et impression de NAIMPO.
!         --------------------------------------

!  - 5.1 -  initialisation de NAIMPO

      LAVOLO = .FALSE.
      LAVORO = .FALSE.
      LAVOCQ = .FALSE.
      LAVOAN = .FALSE.
      LAVISO = .FALSE.
      NBSYVO = 5
      NBAIVO = 5
      NBSBVO = 5
      NBDRVO = 5
      NBTPVO = 3
      NBPLVO = 3
      NBSTVO = 5
      NINDVO = 1
      NBCLVO = 132

!  - 5.2 -  lecture de NAIMPO

      CALL POSNAM(NULNAM,'NAIMPO')
      READ (NULNAM,NAIMPO,ERR=709,END=721)

!  - 5.3 -  controle et impression de NAIMPO

      NBSYVO = MAX( 0 , MIN( NBSYVO ,  7000 ) )
      NBAIVO = MAX( 0 , MIN( NBAIVO ,  7000 ) )
      NBSBVO = MAX( 0 , MIN( NBSBVO ,  7000 ) )
      NBDRVO = MAX( 0 , MIN( NBDRVO ,  2000 ) )
      NBTPVO = MAX( 0 , MIN( NBTPVO ,  1000 ) )
      NBPLVO = MAX( 0 , MIN( NBPLVO ,  1000 ) )
      NBSTVO = MAX( 0 , MIN( NBSTVO , 20000 ) )

      IF ( NINDVO.NE.0 .AND. NINDVO.NE.1 ) NINDVO = 1
      IF ( NBCLVO.NE.80 .AND. NBCLVO.NE.132 ) NBCLVO = 132

      WRITE (NULOUT,809) LAVOLO,LAVORO,LAVOCQ,LAVOAN,LAVISO
      WRITE (NULOUT,810) NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,
     &                   NBPLVO,NBSTVO,NINDVO,NBCLVO

!-----------------------------------------------------------------------
!  - 6 -  Initialisation et impression de NAMCOK et de NADOCK.
!         Initialisation de QAMCOK et de QADOCK.
!         ---------------------------------------------------

!  - 6.1 -  initialisation de NAMCOK

      RCZSY  = 6.5 
      RCZDR  = 6.5 
      RCZTP  = 3.5 
      RCZST  = 1.0 

      RCTSY  =  5. 
      RCTDR  =  5. 
      RCTTP  =  3. 

      RCVSY  =  4.1 
      RCVAI  =  2.7 
      RCVSB  =  1.3 
      RCVDR  =  4.1 
      RCVTP  =  3.0 
      RCVPL  =  3.0 

      RCHSY  =  2.5 
      RCHTP  =  2.2 
      RCHST  =  1.1 

      RCSTSY = 1.9 
      RCSTDR = 1.9 

      RCSNSY = 2.5 

!  - 6.2 -  lecture de NAMCOK

      CALL POSNAM(NULNAM,'NAMCOK')
      READ (NULNAM,NAMCOK,ERR=711,END=723)

!  - 6.3 -  impression de NAMCOK

      WRITE (NULOUT,812) RCZSY,RCZDR,RCZTP,RCZST,
     &                   RCTSY,RCTDR,RCTTP,
     &                   RCVSY,RCVAI,RCVSB,RCVDR,RCVTP,RCVPL,
     &                   RCHSY,RCHTP,RCHST,
     &                   RCSTSY,RCSTDR,
     &                   RCSNSY

!  - 6.4 -  initialisation de QAMCOK

      RCOEFK = 4.

      RCOEFK(NSYNOP, JPPXZ)  = RCZSY
      RCOEFK(NDRIBU, JPPXZ)  = RCZDR
      RCOEFK(NTEMP , JPPXZ)  = RCZTP
      RCOEFK(NSATEM, JPPXDZ) = RCZST

      RCOEFK(NSYNOP, JPPXT)  = RCTSY
      RCOEFK(NDRIBU, JPPXT)  = RCTDR
      RCOEFK(NTEMP , JPPXT)  = RCTTP

      RCOEFK(NSYNOP, JPPXU)  = RCVSY
      RCOEFK(NAIREP, JPPXU)  = RCVAI
      RCOEFK(NSATOB, JPPXU)  = RCVSB
      RCOEFK(NDRIBU, JPPXU)  = RCVDR
      RCOEFK(NTEMP , JPPXU)  = RCVTP
      RCOEFK(NPILOT, JPPXU)  = RCVPL

      RCOEFK(NSYNOP, JPPXV)  = RCVSY
      RCOEFK(NAIREP, JPPXV)  = RCVAI
      RCOEFK(NSATOB, JPPXV)  = RCVSB
      RCOEFK(NDRIBU, JPPXV)  = RCVDR
      RCOEFK(NTEMP , JPPXV)  = RCVTP
      RCOEFK(NPILOT, JPPXV)  = RCVPL

      RCOEFK(NSYNOP, JPPXHU) = RCHSY
      RCOEFK(NTEMP , JPPXHU) = RCHTP
      RCOEFK(NSATEM, JPPXHU) = RCHST

      RCOEFK(NSYNOP, JPPXST) = RCSTSY
      RCOEFK(NDRIBU, JPPXST) = RCSTDR

      RCOEFK(NSYNOP, JPPXSN) = RCSNSY

!  - 6.5 -  initialisation of QADOCK

      NMXGBA(1)=950
      NMXGBA(2)=1000
      NMXGBA(3)=800
      NMXGBA(4)=800
      NMXGBA(5)=800
      NMXGBA(6)=800
      NMXGBA(7)=800
      NMXGBA(8)=0
      NMXGBA(9)=0
      NMXGBA(10)=0

      NMXGQA(1)=10
      NMXGQA(2)=30
      NMXGQA(3)=10
      NMXGQA(4)=10
      NMXGQA(5)=6
      NMXGQA(6)=6
      NMXGQA(7)=5
      NMXGQA(8)=0
      NMXGQA(9)=0
      NMXGQA(10)=0

      QDSTRA(1)=1000000.
      QDSTRA(2)=1000000.
      QDSTRA(3)=1000000.
      QDSTRA(4)=1000000.
      QDSTRA(5)=1200000.
      QDSTRA(6)=1200000.
      QDSTRA(7)=1000000.
      QDSTRA(8)=0.
      QDSTRA(9)=0.
      QDSTRA(10)=0.

      QDSTVA(1)=10000.
      QDSTVA(2)=10000.
      QDSTVA(3)=10000.
      QDSTVA(4)=10000.
      QDSTVA(5)=10000.
      QDSTVA(6)=10000.
      QDSTVA(7)=10000.
      QDSTVA(8)=0.
      QDSTVA(9)=0.
      QDSTVA(10)=0.

!  initialisation of numbering of predictors (originally in CANAMI,
!  but the values must be already known at this place => "trick")

      NAPS = 1
      NATT = 2
      NAUV = 3
      NAHU = 4
      NAT2 = 5
      NAH2 = 6
      NAV1 = 7
      NASN = 8
      NAST = 9

      MINMA(NAPS) = 30
      MINMA(NATT) =  5
      MINMA(NAUV) =  5
      MINMA(NAHU) = 15
      MINMA(NAT2) = 15
      MINMA(NAH2) = 15
      MINMA(NAV1) = 15
      MINMA(NASN) = 15
      MINMA(NAST) = 40

!  - 6.5 -  lecture namelist NADOCK

      CALL POSNAM(NULNAM,'NADOCK')
      READ (NULNAM,NADOCK,ERR=729,END=731)

!  - 6.5 -  control printout of variables possibly changed

      WRITE(NULOUT,*)
      WRITE(NULOUT,*)
     &  'Horizontal radius of influence (array QDSTRA from CD QADOCK)'
      WRITE(NULOUT,'(10F9.0)') (QDSTRA(JJ),JJ=1,JPNOTP)
      WRITE(NULOUT,*)
     &  'Size of linear system for each predictant '//
     &  '(array MINMA from CD QADOCK)'
      WRITE(NULOUT,'(9I3)') (MINMA(JJ),JJ=1,JPANAL)

      GOTO 800

!---------------------------------------------------------------------
!  - 7 -  Erreur de lecture des NAMELIST.
!         ------------------------------

 701  WRITE (NULOUT,702)
 702  FORMAT(/,' ** Pb dans CANALI erreur de lecture NALORI ** ',/)
      CALL ABOR1(' ** Pb dans CANALI erreur de lecture NALORI ** ')

 703  WRITE (NULOUT,704)
 704  FORMAT(/,' ** Pb dans CANALI erreur de lecture NACTEX ** ',/)
      CALL ABOR1(' ** Pb dans CANALI erreur de lecture NACTEX ** ')

 705  WRITE (NULOUT,706)
 706  FORMAT(/,' ** Pb dans CANALI erreur de lecture NACTDO ** ',/)
      CALL ABOR1(' ** Pb dans CANALI erreur de lecture NACTDO ** ')

 709  WRITE (NULOUT,710)
 710  FORMAT(/,' ** Pb dans CANALI erreur de lecture NAIMPO ** ',/)
      CALL ABOR1(' ** Pb dans CANALI erreur de lecture NAIMPO ** ')

 711  WRITE (NULOUT,712)
 712  FORMAT(/,' ** Pb dans CANALI erreur de lecture NAMCOK ** ',/)
      CALL ABOR1(' ** Pb dans CANALI erreur de lecture NAMCOK ** ')

 713  WRITE (NULOUT,714)
 714  FORMAT(/,' ** Pb dans CANALI - fin du fich. sans NAMELIST ',
     &      'NALORI ** ',/)
      CALL ABOR1(' ** Pb dans CANALI - fin fich. sans NALORI **')

 715  WRITE (NULOUT,716)
 716  FORMAT(/,' ** Pb dans CANALI - fin du fich. sans NAMELIST ',
     &       'NACTEX ** ',/)
      CALL ABOR1(' ** Pb dans CANALI - fin fich. sans NACTEX **')

 717  WRITE (NULOUT,718)
 718  FORMAT(/,' ** Pb dans CANALI - fin du fich. sans NAMELIST ',
     &       'NACTDO ** ',/)
      CALL ABOR1(' ** Pb dans CANALI - fin fich. sans NACTDO **')

 721  WRITE (NULOUT,722)
 722  FORMAT(/,' ** Pb dans CANALI - fin du fich. sans NAMELIST ',
     &       'NAIMPO ** ',/)
      CALL ABOR1(' ** Pb dans CANALI - fin fich. sans NAIMPO **')

 723  WRITE (NULOUT,724)
 724  FORMAT(/,' ** Pb dans CANALI - fin du fich. sans NAMELIST ',
     &       'NAMCOK ** ',/)
      CALL ABOR1(' ** Pb dans CANALI - fin fich. sans NAMCOK **')

 729  WRITE (NULOUT,730)
 730  FORMAT(/,' ** Pb dans CANALI erreur de lecture NADOCK ** ',/)
      CALL ABOR1(' ** Pb dans CANALI erreur de lecture NADOCK ** ')

 731  WRITE (NULOUT,732)
 732  FORMAT(/,' ** Pb dans CANALI - fin du fich. sans NAMELIST ',
     &         'NADOCK ** ',/)
      CALL ABOR1(' ** Pb dans CANALI - fin fich. sans NADOCK ** ')

!--------------------------------------------------------------------
!  - 8 -  Formats.
!         -------

 800  CONTINUE

 801  FORMAT(//,'  ************************************',
     &       '******************',/,'  *  Impression des diverses',
     &       ' NAMELIST  ( s/p CANALI )  *',/,'  ******',
     &       '************************************************')
 802  FORMAT(/,' Impression de NACTEX ',/,
     &         ' -------------------- ',/,
     &' LAEINC  = lecture 3 fichiers modele (incremental): .',L1,'.',/,
     &' LAEOBS  = lecture du fichier observations      :   .',L1,'.',/,
     &' LAERH2Q = conv. hum. rel. en hum. specifique   :   .',L1,'.',/,
     &' LAEOMF  = calcul des residus NCMFGE            :   .',L1,'.',/,
     &' LAEOMN  = calcul des residus NCMOMN            :   .',L1,'.',/,
     &' LAECHK  = controle qualite des observations    :   .',L1,'.',/,
     &' LAEPDS  = analyse pression de surface          :   .',L1,'.',/,
     &' LAEUVT  = analyse vent/temperature             :   .',L1,'.',/,
     &' LAEHUM  = analyse humidite                     :   .',L1,'.',/,
     &' LAET2M  = analyse temperature a 2 metres       :   .',L1,'.',/,
     &' LAEH2M  = analyse humidite a 2 metres          :   .',L1,'.',/,
     &' LAEV1M  = analyse vent a 10 metres             :   .',L1,'.',/,
     &' LAESNM  = analyse hauteur de neige             :   .',L1,'.')
 803  FORMAT(
     &' LAESST  = analyse temperature surface mer      :   .',L1,'.',/,
     &' LAEICS  = initialisation champs de surface     :   .',L1,'.',/,
     &' LAECDS  = calcul champs diagnostics surface    :   .',L1,'.',/,
     &' LAESTU  = utilisation de stat. assimilees      :   .',L1,'.',/,
     &' LAESTA  = assimilation des statistiques        :   .',L1,'.',/,
     &' LAEKAL  = ecriture des statistiques pour C351  :   .',L1,'.',/,
     &' LAEWIO  = ecriture du fichier resultat         :   .',L1,'.',/,
     &' LAERFO  = recopie du fichier CMAFOC            :   .',L1,'.',/,
     &' LAEOCH  = recopie des obs. retenues            :   .',L1,'.',/,
     &' LAEFCQ  = creation fichier pour codes qualite  :   .',L1,'.',/,
     &' LCAPACH = util. APACHE pour operateurs d''obs.  :   .',L1,'.',/,
     &' LSONLY =  assimilation de surface uniquement   :   .',L1,'.',/,
     &' NAEINC  = 0-->OMF, 1-->OMF+FC1, 2-->OMN        :   ',I1,/,
     &' RCLIMCA = rappel clim. champs de surface       :   ',F10.5,/,
     &' RCLISST = rappel clim. pour la SST             :   ',F10.5,/,
     &' RLISWS  = coeff. lissage pour rappel diurne Ws :   ',F10.5)
 804  FORMAT(/,' LADxxy',//,10X,'-----------------------------------',
     & '----',/,'      y  |   1   |   2   |   3   |   4   |   5',
     & '   |',/,'   xx    |-------|-------|-------|--',
     & '-----|-------|',/,
     & '   SY    |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  |',
     & '       |',/,
     & '   AI    |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  |       |    ',
     & '   |',/,
     & '   SB    |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  ',
     & '|  .',L1,'.  |',/,
     & '   DR    |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  ',
     & '|       |')
 805  FORMAT(
     & '   TP    |  .',L1,'.  |  .',L1,'.  |       |       |    ',
     & '   |',/,
     & '   PL    |  .',L1,'.  |  .',L1,'.  |       |       |    ',
     & '   |',/,
     & '   ST    |  .',L1,'.  |  .',L1,'.  |  .',L1,'.  |       ',
     & '|       |',/,
     & '   PB    |  .',L1,'.  |       |       |       |       |',/,
     & '   SC    |  .',L1,'.  |       |       |       |       |',/,
     & '   RA    |  .',L1,'.  |       |       |       |       |',/,
     & '          ---------------------------------------')
 806  FORMAT(//,' Impression de NACTDO ',/,' ------------',
     & '-------- ',//,' LADxxy',//,'   ------------------------------',
     & '------------------------------------------',/,'  |        xx ',
     & '|  SY    AI    SB    DR    TP    PL    ST    PB    SC    RA  |',
     & /,'   ---------------------------------------------------------',
     & '---------------',/,'  | LADxx     |',10('  .',L1,'. '),'|',/,
     & '   -----------------------------------------------------------',
     & '-------------')
 807  FORMAT(/,'   Latitude nord de l''hemisphere nord             : ',
     &  F8.2,/,'   Latitude sud de l''hemisphere nord              : ',
     &  F8.2,/,'   Longitude ouest de l''hemisphere nord           : ',
     &  F8.2,/,'   Longitude est de l''hemisphere nord             : ',
     &  F8.2,/,'   Latitude nord de la zone tropicale             : ',
     &  F8.2,/,'   Latitude sud de la zone tropicale              : ',
     &  F8.2,/,'   Longitude ouest de la zone tropicale           : ',
     &  F8.2,/,'   Longitude est de la zone tropicale             : ',
     &  F8.2,/,'   Latitude nord de l''hemisphere sud              : ',
     &  F8.2,/,'   Latitude sud de l''hemisphere sud               : ',
     &  F8.2,/,'   Longitude ouest de l''hemisphere sud            : ',
     &  F8.2,/,'   Longitude est de l''hemisphere sud              : ',
     &  F8.2)
 809  FORMAT(/,' Contenu de QAIMPO apres controle ',/,
     &         ' -------------------------------- ',/,
     &' LAVOLO = visualisation apres la lecture des obs.    :   .',
     & L1,'.',/,
     &' LAVORO = visualisation apres les residus observes   :   .',
     & L1,'.',/,
     &' LAVOCQ = visualisation apres le controle de qualite :   .',
     & L1,'.',/,
     &' LAVOAN = visualisation apres analyses principales   :   .',
     & L1,'.',/,
     &' LAVISO = visualisation a la fin de CANARI           :   .',
     & L1,'.')
 810  FORMAT(
     &' NBSYVO = nombre de SYNOP a visualiser               :  ',I4,/,
     &' NBAIVO = nombre d''AIREP a visualiser                :  ',I4,/,
     &' NBSBVO = nombre de SATOB a visualiser               :  ',I4,/,
     &' NBDRVO = nombre de DRIBU a visualiser               :  ',I4,/,
     &' NBTPVO = nombre de TEMP a visualiser                :  ',I4,/,
     &' NBPLVO = nombre de PILOT a visualiser               :  ',I4,/,
     &' NBSTVO = nombre de SATEM a visualiser               :  ',I4,/,
     &' NINDVO = indicatif pour les changements d''unites    :  ',I4,/,
     &' NBCLVO = nombre de colonnes pour les impressions    :  ',I4)
 811  FORMAT(/,' Impression de NALORI ',/,
     &         ' -------------------- ',/,
     &' RCALPH = alpha                                      : ',F6.2,/,
     &' RCAUTE = haut. car. pour le doub. du coef. d''ageos. : ',F6.2)
 812  FORMAT(/,' Impression de NAMCOK ',/,
     &         ' -------------------- ',/,
     &       ' geopotentiel SY ',F6.2,/,' geopotentiel DR ',F6.2,/,
     &       ' geopotentiel TP ',F6.2,/,' epaisseur    ST ',F6.2,//,
     &       ' temperature  SY ',F6.2,/,' temperature  DR ',F6.2,/,
     &       ' temperature  TP ',F6.2,//,' vent         SY ',F6.2,/,
     &       ' vent         AI ',F6.2,/,' vent         SB ',F6.2,/,
     &       ' vent         DR ',F6.2,/,' vent         TP ',F6.2,/,
     &       ' vent         PL ',F6.2,//,' humidite     SY ',F6.2,/,
     &       ' humidite     TP ',F6.2,/,' humidite     ST ',F6.2,//,
     &       ' SST          SY ',F6.2,/,' SST          DR ',F6.2,//,
     &       ' neige        SY ',F6.2)
 813  FORMAT(//,' Impression de YOMANA ',/,
     &          ' -------------------- ',/,
     & ' latitude nord du domaine d''analyse              :',6X,F8.2,/,
     & ' latitude sud du domaine d''analyse               :',6X,F8.2,/,
     & ' longitude ouest du domaine d''analyse            :',6X,F8.2,/,
     & ' longitude est du domaine d''analyse              :',6X,F8.2,/,
     & ' niveau de pression inf. du domaine d''analyse    :',6X,F8.2,/,
     & ' niveau de pression sup. du domaine d''analyse    :',6X,F8.2)
 808  FORMAT(/,' Impression de QACTAN ',/,
     &         ' -------------------- ',/,
     &' NCANLI = indice niv. de pression sup. du domaine    :  ',I3,/,
     &' NCANLS = indice niv. de pression inf. du domaine    :  ',I3)
 814  FORMAT(/,' Impression de QACOBS ',/,
     &         ' -------------------- ',/,
     & ' latitude nord du domaine de charg. des obs.     :',6X,F8.2,/,
     & ' latitude sud du domaine de charg. des obs.      :',6X,F8.2,/,
     & ' longitude ouest du domaine de charg. des obs.   :',6X,F8.2,/,
     & ' longitude est du domaine de charg. des obs.     :',6X,F8.2,/,
     & ' nombre de fichiers d''obs. lus                   :',6X,I8,/,
     & ' type de l''interpolation des obs.                :',6X,I8,/,
     & ' choix des ecarts-types d''erreur d''obs.          :',6X,I8)

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANALI
