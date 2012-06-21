      SUBROUTINE BATOR_TICOLI

!===================================================================
!  Modifications
!     10/06/1999 : passage new cma  modif CMA_open et CMA_write
!                  modif test retour sur open
!     21/06/1999 : PC : conversion alt en pr +IF IOCDM.NE.NWPPCD
!     29/07/1999 : NCD1IS -> NCD1NIS   init NCD1SOH pour TOVS
!     04/08/1999 : init NCD1SOH, NCD1NAT pour ATOVS
!         elimination initialisation NCMOER, NCMFOE pour tovs
!         introduction LATPASS, LAT1DVA, LAT1DSL, LAT1DUL, LATBICO
!     20/10/1999 : Ph.C. codage specifique pour u/v des PROFILER
!                  + nettoyage cosmetique + suppression bator_yomctpm.h
!     06/12/1999 : verif des rabsi restant -> RABSO
!===================================================================

!-------------------------------------------------------------------

!  - 0 -  Declaration et initialisations des variables
!         --------------------------------------------

      IMPLICIT LOGICAL(L)

#include "bator_pardimo.h"
#include "bator_yomddrp.h"
#include "bator_yomlwp.h"
#include "bator_yompin.h"
#include "bator_yomtomv.h"
#include "bator_yomcsts.h"
#include "bator_yomatms.h"
#include "bator_yomdirs.h"
#include "bator_yomdate.h"

      CHARACTER CLADAT*8,CLHEUR*10,CLNMS(JPNXBDM)*10,CLNOEC(34)*6
      CHARACTER CLPSID*8
      INTEGER   INBOTP(JPNOTP),IPROTP(JPNOTP),INPROTP(JPNOTP)
      INTEGER   IVNM(500),IFLG(500),ICQ(5),INFO(4)
      INTEGER   ICDFLCV(0:3),ICDFLPA(0:3),IPOPAR(0:3)
      INTEGER   INBSAT(JPXSAT),ITYPSAT(JPXSAT)
      INTEGER   INBMAID(4,5),INBMAIF(4,5),INBMAIS(4,5)
      REAL      ZPPP(500),ZPRL(500),ZVAR(500)
      REAL      ZDDR1(NLENCD1),ZDDR2(NLENCD2),ZDDRS(NLENCD1+NLENCD2)

      INTEGER       , ALLOCATABLE ::  IOBIN  (:)
      REAL          , ALLOCATABLE ::  ZOBIN  (:)

      INTEGER       , ALLOCATABLE ::  ISUITE (:)
      INTEGER       , ALLOCATABLE ::  IWORK  (:)
      INTEGER       , ALLOCATABLE ::  INDEX  (:)

      INTEGER       , ALLOCATABLE ::  IOADRO (:)
      INTEGER       , ALLOCATABLE ::  IADRO  (:)
      INTEGER       , ALLOCATABLE ::  INADRO (:)
      INTEGER       , ALLOCATABLE ::  IPWNT  (:)
      INTEGER       , ALLOCATABLE ::  IADWNT (:)
      REAL          , ALLOCATABLE ::  ZOBS   (:)
      CHARACTER (8) , ALLOCATABLE ::  CLSID  (:)
      CHARACTER (8) , ALLOCATABLE ::  CLNSID (:)

!  codes parametres actifs ou passifs
!  ----------------------------------

      INTEGER   IPACTIF(200),IPPASSIF(200)

!  declaration specifiques aux messages d'aeronefs
!  -----------------------------------------------

      CHARACTER , DIMENSION(:) ,  ALLOCATABLE ::  CLSIDM
      INTEGER   , DIMENSION(:) ,  ALLOCATABLE ::  INADM
      INTEGER   , DIMENSION(:) ,  ALLOCATABLE ::  IOBMOD
      REAL      , DIMENSION(:) ,  ALLOCATABLE ::  ZOBMOD

!  declaration specifiques aux satellites
!  --------------------------------------

      CHARACTER CLNOSAT(JPXSAT,3)*3
      INTEGER   INTCV(JPXSAT,3,0:3)

!  declaration des variables propre a la liste noire
!  -------------------------------------------------

      LOGICAL   LLLINO,LLOBLN,LLVNMLN(200)
      CHARACTER CLONE(JPNOTP,1000)*8
      CHARACTER CLTPMS(JPNOTP,1000)*10,CLBDM*10
      INTEGER   INSTLN(JPNOTP),ICODLN(JPNOTP,1000)

!  declaration des "function"
!  --------------------------

#include "bator_yombitu.h"

!  initialisations par defaut
!  --------------------------

      ZDDR1(1:NLEND1I)                                 = FLOAT(NABSO)
      ZDDR2(1:NLEND1I)                                 = FLOAT(NABSO)
      ZDDR1(NLEND1I+1:NLEND1I+NLEND1R)                 = RABSO
      ZDDR2(NLEND1I+1:NLEND1I+NLEND1R)                 = RABSO
      ZDDR1(NLEND1I+NLEND1R+1:NLEND1I+NLEND1R+NLEND1C) = FLOAT(NABSO)
      ZDDR2(NLEND1I+NLEND1R+1:NLEND1I+NLEND1R+NLEND1C) = FLOAT(NABSO)

      IOADRO  = 0
      IADRO   = 0
      INADTOV = 0
      IOADTOV = 0
      IPWNT   = 0
      ITYPSAT = -1
      INBSAT  = 0

      ICDFLCV(0)    =    0
      ICDFLCV(1)    =    0
      ICDFLCV(2)    =    3
      ICDFLCV(3)    =    0

      ICDFLPA(0)    =    0
      ICDFLPA(1)    =    0
      ICDFLPA(2)    =    3
      ICDFLPA(3)    =    0

      IPOPAR(0)     =    6
      IPOPAR(1)     =    5
      IPOPAR(2)     =    4
      IPOPAR(3)     =    3

      IUN           =    1

      INBOCOP       = 0
      INBSYNOP      = 0
      INBSHIP       = 0 
      INBSYNOR      = 0
      INBAIREP      = 0
      INBAMDAR      = 0
      INBACAR       = 0
      INBSATOB      = 0
      INBSATGEO     = 0
      INBBUOY       = 0
      INBBATHY      = 0
      INBTESAC      = 0
      INBTEMP       = 0
      INBTEMPSHIP   = 0
      INBTEMPDROP   = 0
      INBTEMPMOBIL  = 0
      INBTEMPSIMUL  = 0
      INBPILOT      = 0
      INBPILOTSHIP  = 0
      INBPILOTMOBIL = 0
      INBEUROPROFIL = 0
      INBPROFILER   = 0
      INBSATEM      = 0
      INBTOVS120    = 0
      INBATOVS      = 0
      INBERS1UWI    = 0

      CLNOEC        = '      '

      IPACTIF       = 0
      IPPASSIF      = 0

      IPACTIF( NVNUMB( 6)) = 0
      IPPASSIF(NVNUMB( 6)) = 1
      IPACTIF( NVNUMB(34)) = 0
      IPPASSIF(NVNUMB(34)) = 1
      IPACTIF( NVNUMB(45)) = 0
      IPPASSIF(NVNUMB(45)) = 1
      IPACTIF( NVNUMB(46)) = 0
      IPPASSIF(NVNUMB(46)) = 1

      DO J=1,JPNXBDM
        CLNMS(J) = '          '
      ENDDO

!     CLNMS( 11) = 'SYNOP     '      SYNOP
!     CLNMS( 14) = 'SYNOP     '      SYNOP automatique
!     CLNMS( 15) = 'SYNOR     '      SYNOR
!     CLNMS( 21) = 'SHIP      '      SHIP
!     CLNMS( 24) = 'SHIP      '      SHIP automatique
!     CLNMS( 32) = 'PILOT     '      PILOT
!     CLNMS( 33) = 'PILOTSHIP '      PILOT SHIP
!     CLNMS( 34) = 'PROFILER  '      PROFILER
!     CLNMS(134) = 'EUROPROFIL'      EUROPROFIL
!     CLNMS( 35) = 'TEMP      '      TEMP
!     CLNMS( 36) = 'TEMPSHIP  '      TEMP SHIP
!     CLNMS( 37) = 'TEMPMOBIL '      TEMP mobile
!     CLNMS( 63) = 'BATHY     '      BATHY
!     CLNMS( 64) = 'TESAC     '      TESAC
!     CLNMS( 86) = 'SATEM     '      SATEM 500 km
!     CLNMS( 88) = 'SATOB     '      SATOB
!     CLNMS(135) = 'TEMPDROP  '      TEMP DROP
!     CLNMS(141) = 'AIREP     '      AIREP
!     CLNMS(144) = 'AMDAR     '      AMDAR
!     CLNMS(145) = 'ACAR      '      ACAR
!     CLNMS(165) = 'BUOY      '      BUOY
!     CLNMS(186) = 'TOVS120   '      TOVS
!     CLNMS(213) = 'RADIANCE  '      RADIANCE

      CLNMS( 11) = 'SYNOP     '
      CLNMS( 14) = 'SYNOP     '
      CLNMS( 15) = 'SYNOR     '
      CLNMS( 21) = 'SHIP      '
      CLNMS( 24) = 'SHIP      '
      CLNMS( 32) = 'PILOT     '
      CLNMS( 33) = 'PILOTSHIP '
      CLNMS( 34) = 'PROFILER  '
      CLNMS(134) = 'EUROPROFIL'
      CLNMS( 35) = 'TEMP      '
      CLNMS( 36) = 'TEMPSHIP  '
      CLNMS( 37) = 'TEMPMOBIL '
      CLNMS( 63) = 'BATHY     '
      CLNMS( 64) = 'TESAC     '
      CLNMS( 86) = 'SATEM     '
      CLNMS( 88) = 'SATOB     '
      CLNMS(135) = 'TEMPDROP  '
      CLNMS(141) = 'AIREP     '
      CLNMS(144) = 'AMDAR     '
      CLNMS(145) = 'ACAR      '
      CLNMS(165) = 'BUOY      '
      CLNMS(186) = 'TOVS120   '
      CLNMS(213) = 'RADIANCE  '

!  Lecture de la liste des observations a ne pas utiliser
!  ------------------------------------------------------

      LLLINO = .FALSE.

      OPEN (UNIT=NULFLN,FILE='PATOUCH',STATUS='OLD',FORM='FORMATTED',
     &      IOSTAT=IVG)

      IF ( IVG.NE.0 ) THEN
        WRITE (NULOUT,001) IVG
 001    FORMAT(//,' Ouverture fichier contenant la liste des '
     &         'observations a ne pas utiliser impossible   '
     &         'Code reponse : ',I13,//)
        GOTO 100
      ENDIF

      INSTLN = 1

 002  READ (NULFLN,003,ERR=004,END=005) ITYPST,
     &                                  CLTPMS(ITYPST,INSTLN(ITYPST)),
     &                                  ICODLN(ITYPST,INSTLN(ITYPST)),
     &                                  CLONE(ITYPST,INSTLN(ITYPST))
 003  FORMAT(I2,1X,A10,1X,I3,1X,A8)
      INSTLN(ITYPST) = INSTLN(ITYPST) + 1
 004  GOTO 002

 005  CLOSE (NULFLN)

      DO J=1,JPNOTP
        INSTLN(J) = INSTLN(J) - 1
        IF ( INSTLN(J).NE.0 ) LLLINO = .TRUE.
      ENDDO

      INTCV   = 0
      CLNOSAT = '   '

      CLSID  = '        '
      CLNSID = '        '

!  Lecture preliminaire pour initialisation de parametres de dimensionnement
!  -------------------------------------------------------------------------

      OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='UNKNOWN',
     &      IOSTAT=IGOR)

      IF ( IGOR.NE.0 ) THEN
        WRITE (NULOUT,006)
 006    FORMAT(//,' Probleme lors de l''ouverture du fichier OBSOUL ',
     &         'pour la lecture preliminaire',//,' Fin de Bator sur ',
     &         'erreur ',//)
        STOP
      ENDIF

      IRLNTOT = 0
      INMXOBS = 0
      READ (NULOBI,*) NDATE,NRESO

 007  READ (NULOBI,*,ERR=008,END=009) IPRLN,IPOTP,IPOCH,ZPLAT,ZPLON,
     &  CLPSID,IPDAT,IPETM,ZPALT,IPNLV,IPRFL,IPSTD,
     &     (IVNM(J),ZPPP(J),ZPRL(J),ZVAR(J),IFLG(J),J=1,IPNLV)
      IRLNTOT = IRLNTOT + IPRLN
      INMXOBS = INMXOBS + 1
      GOTO 007
 008  WRITE (NULOUT,010)
      STOP
 009  CLOSE (NULOBI)

 010  FORMAT(//,' Probleme lors de la lecture preliminaire du fichier ',
     &       'OBSOUL.',//,' Fin de Bator sur erreur ',//) 

!  Allocation dynamique des tableaux de travail
!  --------------------------------------------

      WRITE (NULOUT,531)
      ALLOCATE ( ISUITE   (INMXOBS) )
      ALLOCATE ( IWORK    (INMXOBS) )
      ALLOCATE ( INDEX    (INMXOBS) )
      ALLOCATE ( IOADRO   (INMXOBS) )
      ALLOCATE ( IADRO    (INMXOBS) )
      ALLOCATE ( INADRO   (INMXOBS) )
      ALLOCATE ( IPWNT    (INMXOBS) )
      ALLOCATE ( CLSID    (INMXOBS) )
      ALLOCATE ( CLNSID   (INMXOBS) )
      ALLOCATE ( IOBIN    (IRLNTOT) )
      ALLOCATE ( ZOBIN    (IRLNTOT) )

      WRITE (NULOUT,532) ' ISUITE   ',SIZE(ISUITE),SHAPE(ISUITE)
      WRITE (NULOUT,532) ' IWORK    ',SIZE(IWORK ),SHAPE(IWORK )
      WRITE (NULOUT,532) ' INDEX    ',SIZE(INDEX ),SHAPE(INDEX )
      WRITE (NULOUT,532) ' IOADRO   ',SIZE(IOADRO),SHAPE(IOADRO)
      WRITE (NULOUT,532) ' IADRO    ',SIZE(IADRO ),SHAPE(IADRO )
      WRITE (NULOUT,532) ' INADRO   ',SIZE(INADRO),SHAPE(INADRO)
      WRITE (NULOUT,532) ' IPWNT    ',SIZE(IPWNT ),SHAPE(IPWNT )
      WRITE (NULOUT,532) ' CLSID    ',SIZE(CLSID ),SHAPE(CLSID )
      WRITE (NULOUT,532) ' CLNSID   ',SIZE(CLNSID),SHAPE(CLNSID)
      WRITE (NULOUT,532) ' IOBIN    ',SIZE(IOBIN ),SHAPE(IOBIN )
      WRITE (NULOUT,532) ' ZOBIN    ',SIZE(ZOBIN ),SHAPE(ZOBIN )

!-------------------------------------------------------------------

!   - 1 -  Chargement des observations
!          ---------------------------

!  Ouverture du fichier issu de l'extraction
!  -----------------------------------------

 100  OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='UNKNOWN')

      READ (NULOBI,*) NDATE,NRESO
      WRITE (NULOUT,101) NDATE,NRESO,LMODAI,LINCRE,NRESUPD,NODEPT
 101  FORMAT(/,' Date du fichier           : ',I10,/,
     &         ' Reseau traite             : ',I10,///,
     &         ' contenu de NADIRS : ',/,1X,17('-'),//,
     &         '   LMODAI      .',L1,'.',/,
     &         '   LINCRE      .',L1,'.',/,
     &         '   NRESUPD     ',I3,/,
     &         '   NODEPT      ',I3,///)

      IHEURE = NRESO * 10000

      IFIN   = 0
      INBOBS = 0

      DO JOBS=1,INMXOBS
        IOADRO(JOBS) = IFIN
        READ (NULOBI,*,END=102) 
     &     IOBIN(IFIN+NCIRLN),IOBIN(IFIN+NCIOTP),IOBIN(IFIN+NCIOCH),
     &     ZOBIN(IFIN+NCILAT),ZOBIN(IFIN+NCILON),CLNSID(JOBS),
     &     IOBIN(IFIN+NCIDAT),IOBIN(IFIN+NCIETM),ZOBIN(IFIN+NCIALT),
     &     IOBIN(IFIN+NCINLV),IOBIN(IFIN+NCIRFL),IOBIN(IFIN+NCISTD),
     &     (IVNM(J),ZPPP(J),ZPRL(J),ZVAR(J),IFLG(J),
     &     J=1,IOBIN(IFIN+NCINLV))

        DO JW=1,IOBIN(IFIN+NCINLV)
          ID = IFIN + NCILET + (JW-1)*NCILBO
          IOBIN(ID+NCIVNM) = IVNM(JW)
          ZOBIN(ID+NCIPPP) = ZPPP(JW)
          ZOBIN(ID+NCIPRL) = ZPRL(JW)
          ZOBIN(ID+NCIVAR) = ZVAR(JW)
          IOBIN(ID+NCIFLG) = IFLG(JW)
        ENDDO

        IFIN   = IFIN + IOBIN(IFIN+1)
        INBOBS = INBOBS + 1
      ENDDO

 102  CLOSE(NULOBI)

      IFININ = IFIN

!-------------------------------------------------------------------

!   - 2 -  Tri par type d'observation
!          --------------------------

      DO JO=1,INBOBS
        IADO = IOADRO(JO)
        IOTP = IOBIN(IADO+NCIOTP)
        ISUITE(JO) = JO + IOTP*1000000
      ENDDO

      IMODE   = 0

      CALL BATOR_TRI(IMODE,IWORK,ISUITE,INDEX,INBOBS)

      DO JO=1,INBOBS
        IADRO(JO) = IOADRO( MOD( ISUITE(INDEX(JO)) , 1000000 ) )
        CLSID(JO) = CLNSID( MOD( ISUITE(INDEX(JO)) , 1000000 ) )
      ENDDO

!  pour chaque categorie d'obs. positionnement premiere obs.
!  ---------------------------------------------------------

      INBOTP = 0
      ITYPO  = 0

      DO JO=1,INBOBS
        IADO         = IADRO(JO)
        IOTP         = IOBIN(IADO+NCIOTP)
        INBOTP(IOTP) = INBOTP(IOTP) + 1

        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          IPROTP(ITYPO) = JO - 1
        ENDIF
      ENDDO

!-------------------------------------------------------------------

!   - 3 -  Traitements specifiques
!          -----------------------

!--------------------------------------------------------------------

!   - 3.1 -  Recherche dans les categories NDRIBU, NPILOT, NSYNOP et
!            et NTEMP  des messages  ayant meme origine et heures de 
!            production  differentes;  parmi ceux  trouves,  seul le
!            message  dont l'heure  est la  plus proche  de celle du
!            reseau est retenu
!            -------------------------------------------------------

!     CALL BATOR_SELECT(ZOBIN(1),IOBIN(1),IFIN,IADRO(1),INBOBS,CLSID)

!--------------------------------------------------------------------

!   - 3.2 -  Traitement des messages d'aeronefs
!            ----------------------------------

        INBMAID = 0
        INBMAIF = 0
        INBMAIS = 0

        DO JO=1,INBOTP(NAIREP)
          IADO = IADRO(IPROTP(NAIREP)+JO)
          IOTP = IOBIN(IADO+NCIOTP)
          ITPM = MOD( IOBIN(IADO+NCIOCH) , 1000 )
          IPHV = MOD( IOBIN(IADO+NCIOCH)/10000 , 10 )
          IF ( ITPM.EQ.141 ) THEN
            IMES = 1
          ELSE IF ( ITPM.EQ.144 ) THEN
            IMES   = 2
          ELSE IF ( ITPM.EQ.145 ) THEN
            IMES = 3
          ELSE 
            IMES = 4
          ENDIF
          IF ( IPHV.EQ.3 .OR. IPHV.EQ.4 ) THEN
            IFV = 1
          ELSE IF ( IPHV.EQ.5 ) THEN
            IFV = 2
          ELSE IF ( IPHV.EQ.6 ) THEN
            IFV = 3
          ELSE
            IFV = 4
          ENDIF
          INBMAID(IMES,IFV) = INBMAID(IMES,IFV) + 1
          INBMAID(IMES,  5) = INBMAID(IMES,  5) + 1
        ENDDO

!       CALL BATOR_AERO(IOBIN,ZOBIN,IFIN,INBOBS,IADRO,CLSID,
!    &                  INBOTP(NAIREP),IPROTP(NAIREP))

        DO JO=1,INBOTP(NAIREP)
          IADO = IADRO(IPROTP(NAIREP)+JO)
          IOTP = IOBIN(IADO+NCIOTP)
          ITPM = MOD( IOBIN(IADO+NCIOCH) , 1000 )
          IPHV = MOD( IOBIN(IADO+NCIOCH)/10000 , 10 )
          ISUPAC = MOD( IOBIN(IADO+NCISTD)/1000000 , 10 )
          IF ( ITPM.EQ.141 ) THEN
            IMES = 1
          ELSE IF ( ITPM.EQ.144 ) THEN
            IMES   = 2
          ELSE IF ( ITPM.EQ.145 ) THEN
            IMES = 3
          ELSE 
            IMES = 4
          ENDIF
          IF ( IPHV.EQ.3 .OR. IPHV.EQ.4 ) THEN
            IFV = 1
          ELSE IF ( IPHV.EQ.5 ) THEN
            IFV = 2
          ELSE IF ( IPHV.EQ.6 ) THEN
            IFV = 3
          ELSE
            IFV = 4
          ENDIF
          IF ( ISUPAC.EQ.1 ) THEN
            INBMAIS(IMES,IFV) = INBMAIS(IMES,IFV) + 1
            INBMAIS(IMES,  5) = INBMAIS(IMES,  5) + 1
          ELSE
            INBMAIF(IMES,IFV) = INBMAIF(IMES,IFV) + 1
            INBMAIF(IMES,  5) = INBMAIF(IMES,  5) + 1
          ENDIF
        ENDDO
        WRITE (NULOUT,301) (INBMAID(1,J),J=1,5)
        WRITE (NULOUT,302) (INBMAID(2,J),J=1,5)
        WRITE (NULOUT,303) (INBMAID(3,J),J=1,5)
        WRITE (NULOUT,304) (INBMAID(4,J),J=1,5)
        WRITE (NULOUT,305) (INBMAIS(1,J),J=1,5)
        WRITE (NULOUT,302) (INBMAIS(2,J),J=1,5)
        WRITE (NULOUT,303) (INBMAIS(3,J),J=1,5)
        WRITE (NULOUT,304) (INBMAIS(4,J),J=1,5)
        WRITE (NULOUT,306) (INBMAIF(1,J),J=1,5)
        WRITE (NULOUT,302) (INBMAIF(2,J),J=1,5)
        WRITE (NULOUT,303) (INBMAIF(3,J),J=1,5)
        WRITE (NULOUT,304) (INBMAIF(4,J),J=1,5)
 301    FORMAT(//,10X,'dans le fichier OBSOUL, issu de la BDM ',//,
     &         ,12X,49('-'),/,11X,'|   vol      montee  descente  ',
     &         '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |',
     &         5(I7,'  |'),/,2X,59('-'))
 302    FORMAT(' |  AMDAR  |',5(I7,'  |'),/,2X,59('-'))
 303    FORMAT(' |   ACAR  |',5(I7,'  |'),/,2X,59('-'))
 304    FORMAT(' |  autre  |',5(I7,'  |'),/,2X,59('-'),/)
 305    FORMAT(10X,'Observations supprimees ',//,
     &         ,12X,49('-'),/,11X,'|   vol      montee  descente  ',
     &         '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |',
     &         5(I7,'  |'),/,2X,59('-'))
 306    FORMAT(10X,'Observations retenues ',//,
     &         12X,49('-'),/,11X,'|   vol      montee  descente  ',
     &         '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |',
     &         5(I7,'  |'),/,2X,59('-'))

!--------------------------------------------------------------------

!  - 4 -  Transformation des SATEM 14+3 couches en SATEM 7+3 couches
!         ----------------------------------------------------------

      CALL BATOR_SATEM_7C(ZOBIN,IOBIN,IFIN,IADRO,INBOBS,
     &                    INBOTP(NSATEM),IPROTP(NSATEM))

!--------------------------------------------------------------------

!  - 5 -  Reformatage des observations
!         ----------------------------

!  - 5.1 -  Suppression des SYNOP, DRIBU, TEMP et PILOT dupliques
!           saisie des messages d'aeronefs modifies
!           -----------------------------------------------------

      INEWNB = 0

      DO JO=1,INBOBS
        ILPREND = 0
        IOAD    = IADRO(JO)
        IOTP    = IOBIN(IOAD+NCIOTP)
        IF ( ( IOTP.EQ.NDRIBU .OR. IOTP.EQ.NPILOT .OR.
     &         IOTP.EQ.NSYNOP .OR. IOTP.EQ.NTEMP  .OR. 
     &         IOTP.EQ.NAIREP ) .AND.
     &         IOBIN(IOAD+NCISTD)/1000000.EQ.1         ) THEN
          ILPREND = 0
        ELSE
          ILPREND = 1
        ENDIF
        IF ( ILPREND.EQ.1 ) THEN
          INEWNB         = INEWNB + 1
          IOADRO(INEWNB) = IADRO(JO)
          CLNSID(INEWNB) = CLSID(JO)
        ENDIF
      ENDDO

      INBOBS = INEWNB

!--------------------------------------------------------------------

!  - 5.2 -  Tri par categories de messages
!           ------------------------------

      DO JO=1,INBOBS
        IADO = IOADRO(JO)
        IOTP = IOBIN(IADO+NCIOTP)
        ISUITE(JO) = JO + IOTP*1000000
      ENDDO

      IMODE   = 0

      CALL BATOR_TRI(IMODE,IWORK,ISUITE,INDEX,INBOBS)

      DO JO=1,INBOBS
        IADRO(JO) = IOADRO( MOD( ISUITE(INDEX(JO)) , 1000000 ) )
        CLSID(JO) = CLNSID( MOD( ISUITE(INDEX(JO)) , 1000000 ) )
      ENDDO

!  Pour chaque categorie d'obs. positionnement premiere obs.
!  ---------------------------------------------------------

      INBOTP = 0
      IPROTP = -1
      ITYPO  = 0

      DO JO=1,INBOBS
        IADO         = IADRO(JO)
        IOTP         = IOBIN(IADO+NCIOTP)
        INBOTP(IOTP) = INBOTP(IOTP) + 1

        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          IPROTP(ITYPO) = JO - 1
        ENDIF
      ENDDO

!--------------------------------------------------------------------

!  - 5.3 -  Positionnement des obs. dans ZOBS
!           ---------------------------------

!  allocation de IADWNT

      INLVT = 0
      DO JO=1,INBOBS
        IADO       = IADRO(JO)
        INLV       = IOBIN(IADO+NCINLV)
        ITPM       = MOD( IOBIN(IADO+NCIOCH) , 1000 )
        INWS       = 0
        IF ( ITPM.NE.NGTHR1 .AND. ITPM.NE.NGTHR2 .AND. 
     &	ITPM.NE.NGTHRB ) THEN
          DO JW=1,INLV
            IADW  = IADO + NCILET + (JW-1)*NCILBO
            IOVNM = IOBIN(IADW+NCIVNM)
            IF ( IOVNM.EQ.NVNUMB( 1) .OR. IOVNM.EQ.NVNUMB( 2) .OR. 
     &           IOVNM.EQ.NVNUMB(56) .OR. IOVNM.EQ.NVNUMB(62)      )
     &        INWS = INWS + 1
          ENDDO
        ELSE
          INLV = INLV - 3
        ENDIF
        INLVT = INLVT + INLV + INWS
      ENDDO

      ALLOCATE ( IADWNT(INLVT) )
      IADWNT = 0
      WRITE (NULOUT,531)
      WRITE (NULOUT,532) ' IADWNT   ',SIZE(IADWNT),SHAPE(IADWNT)
 531  FORMAT(/'   Allocation de tableaux ',/,3X,22('-'),/)
 532  FORMAT(' tableau ',A10,' alloue ',2I11)

      IFIN   = 0
      IPW    = 0

      DO JO=1,INBOBS
        IADO       = IADRO(JO)
        INLV       = IOBIN(IADO+NCINLV)
        IOTP       = IOBIN(IADO+NCIOTP)
        ITPM       = MOD( IOBIN(IADO+NCIOCH) , 1000 )
        INWS       = 0
        IPWNT(JO)  = IPW
        IPWP       = 0
        INADRO(JO) = IFIN

        IF( ITPM == NGTHR1 .OR. ITPM == NGTHR2 ) THEN  ! tovs
          DO JW=4,INLV
            IPW   = IPW + 1
            IPWP  = IPWP + 1
            IADWNT(IPWNT(JO)+JW-3) = IPWP
          ENDDO
          INLV   = INLV - 3
          ICMLET = NCMLET(IOTP) + NLNOHTOV
	ELSE IF ( ITPM == NGTHRB ) THEN  ! Atovs
          DO JW=4,INLV
            IPW   = IPW + 1
            IPWP  = IPWP + 1
            IADWNT(IPWNT(JO)+JW-3) = IPWP
          ENDDO
          INLV   = INLV - 3
          ICMLET = NCMLET(IOTP) + NLNOHTOVA
        ELSE  ! autres obs
          DO JW=1,INLV
            IADW  = IADO + NCILET + (JW-1)*NCILBO
            IPW   = IPW + 1
            IPWP  = IPWP + 1
            IADWNT(IPWNT(JO)+JW) = IPWP
            IOVNM = IOBIN(IADW+NCIVNM)
            IF ( IOVNM.EQ.NVNUMB( 1) .OR. IOVNM.EQ.NVNUMB( 2) .OR. 
     &           IOVNM.EQ.NVNUMB(56) .OR. IOVNM.EQ.NVNUMB(62)     ) THEN
              IPW  = IPW + 1
              IPWP = IPWP + 1
              INWS = INWS + 1
            ENDIF
          ENDDO
          ICMLET = NCMLET(IOTP)
        ENDIF
        IFIN = IFIN + ICMLET + (INLV+INWS)*NCMLBO(IOTP)
      ENDDO

      ALLOCATE ( ZOBS(IFIN) )
      WRITE (NULOUT,532) ' ZOBS     ',SIZE(ZOBS),SHAPE(ZOBS)

      ZOBS = RABSO

!--------------------------------------------------------------------

!  - 5.4 -  Saisie des valeurs constantes dans la locomotive
!           ------------------------------------------------

      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        IOTP = IOBIN(IOAD+NCIOTP)
        ZOBS(IADO+NCMIRLN)  = FLOAT(NABSO)
        ZOBS(IADO+NCMHLN)   = FLOAT(NCMFHL+NCMOHL(IOTP))
        ZOBS(IADO+NCMIHLN)  = FLOAT(NLNFHI+NLNOHI(IOTP))
        ZOBS(IADO+NCMHFLN)  = FLOAT(NCMFHL)
        ZOBS(IADO+NCMFHILN) = FLOAT(NLNFHI)
        ZOBS(IADO+NCMFHCLN) = FLOAT(NLNFHC)
        ZOBS(IADO+NCMOHILN) = FLOAT(NLNOHI(IOTP))
        ZOBS(IADO+NCMBLN)   = FLOAT(NCMLBO(IOTP))
        ZOBS(IADO+NCMBILN)  = FLOAT(NLNFBI+NLNRBI+NLNOBI(IOTP))
        ZOBS(IADO+NCMBFL)   = FLOAT(NCMFBL)
        ZOBS(IADO+NCMBFIL)  = FLOAT(NLNFBI)
        ZOBS(IADO+NCMBRL)   = FLOAT(NCMRBL)
        ZOBS(IADO+NCMBRIL)  = FLOAT(NLNRBI)
        ZOBS(IADO+NCMBTL)   = FLOAT(NCMOBL(IOTP))
        ZOBS(IADO+NCMBTIL)  = FLOAT(NLNOBI(IOTP))
        ZOBS(IADO+NCMONM)   = FLOAT(NABSO)
        ZOBS(IADO+NCMOTP)   = FLOAT(IOBIN(IOAD+NCIOTP))
        ZOBS(IADO+NCMDAT)   = FLOAT(IOBIN(IOAD+NCIDAT))
        ZOBS(IADO+NCMETM)   = FLOAT(IOBIN(IOAD+NCIETM))
        ZOBS(IADO+NCMNLV)   = FLOAT(IOBIN(IOAD+NCINLV))
        ZOBS(IADO+NCMRST)   = FLOAT(0)
        ZOBS(IADO+NCMREV1)  = FLOAT(0)
        ZOBS(IADO+NCMRBLE)  = FLOAT(0)
        ZOBS(IADO+NCMBOX)   = FLOAT(NABSO)

        ZOBS(IADO+NCMSID )  = ICHAR(CLSID(JO)(1:1))
        ZOBS(IADO+NCMSID2)  = ICHAR(CLSID(JO)(2:2))
        ZOBS(IADO+NCMSID3)  = ICHAR(CLSID(JO)(3:3))
        ZOBS(IADO+NCMSID4)  = ICHAR(CLSID(JO)(4:4))
        ZOBS(IADO+NCMSID5)  = ICHAR(CLSID(JO)(5:5))
        ZOBS(IADO+NCMSID6)  = ICHAR(CLSID(JO)(6:6))
        ZOBS(IADO+NCMSID7)  = ICHAR(CLSID(JO)(7:7))
        ZOBS(IADO+NCMSID8)  = ICHAR(CLSID(JO)(8:8))
         
        ZOBS(IADO+NCMLAT)   = ZOBIN(IOAD+NCILAT) * RDERAD
        ZOBS(IADO+NCMLON)   = ZOBIN(IOAD+NCILON) * RDERAD
        ZOBS(IADO+NCMALT)   = ZOBIN(IOAD+NCIALT)
      ENDDO

!  donnees manquantes

      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        IF ( ZOBIN(IOAD+NCIALT).EQ.RABSI ) ZOBS(IADO+NCMALT) = RABSO
      ENDDO

!--------------------------------------------------------------------

!  - 5.5 -  Saisie des valeurs complexes de la locomotive
!           ---------------------------------------------

!  caracteristiques de l'observation (NCMOCH)
!  ------------------------------------------

      DO JO=1,INBOBS
        IADO    = INADRO(JO)
        IOAD    = IADRO(JO)
        IOTP    = IOBIN(IOAD+NCIOTP)
        IOCH    = 0
        ICODMES = MOD( IOBIN(IOAD+NCIOCH) , 1000 )
        ITYPINS = MOD( IOBIN(IOAD+NCIOCH)/1000 , 100 )
        ITECINV = MOD( IOBIN(IOAD+NCIOCH)/100000 , 100 )
        IZONGEO = MOD( IOBIN(IOAD+NCIOCH)/10000000 , 10 )
        ITERMER = MOD( IOBIN(IOAD+NCIOCH)/100000000 , 10 )

        IBITPOS = 1
        IOCH    = KBITEC(IOCH,ICODMES,IBITPOS)

        IBITPOS = 11

        IF ( IOTP.EQ.NSYNOP .OR. IOTP.EQ.NSATOB .OR.
     S       IOTP.EQ.NDRIBU .OR. IOTP.EQ.NTEMP  .OR.
     S       IOTP.EQ.NPILOT .OR. IOTP.EQ.NSATEM      ) THEN
          IOCH    = KBITEC(IOCH,ITYPINS,IBITPOS)
        ELSE IF ( IOTP.EQ.NAIREP ) THEN
          ISYSNAV = MOD( ITYPINS , 10 )
          IPHVOL  = ITYPINS / 10 
          IOCH    = KBITEC(IOCH,ISYSNAV,IBITPOS)
          IBITPOS = 16
          IOCH    = KBITEC(IOCH,IPHVOL,IBITPOS)
        ENDIF

        IBITPOS = 21

        IF ( IOTP.EQ.NSATOB ) THEN
          IOCH     = KBITEC(IOCH,ITECINV,IBITPOS)
        ELSE IF ( IOTP.EQ.NSATEM ) THEN
          INUACOUV = MOD( ITECINV , 10 )
          IOCH     = KBITEC(IOCH,INUACOUV,IBITPOS)
        ENDIF

        IBITPOS = 27

        IF ( IOTP.EQ.NSATEM ) THEN
          IOCH = KBITEC(IOCH,ITERMER,IBITPOS)
        ELSE
          IOCH = KBITEC(IOCH,IZONGEO,IBITPOS)
        ENDIF

        ZOBS(IADO+NCMOCH) = FLOAT(IOCH)
      ENDDO

!  codes qualite (NCMRFL)
!  ----------------------

      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        IRFL   = 0
        ICQ(1) = MOD( IOBIN(IOAD+NCIRFL) , 10 )
        ICQ(2) = MOD( IOBIN(IOAD+NCIRFL)/10 , 10 )
        ICQ(3) = MOD( IOBIN(IOAD+NCIRFL)/100 , 10 )
        ICQ(4) = MOD( IOBIN(IOAD+NCIRFL)/1000 , 10 )
        ICQ(5) = MOD( IOBIN(IOAD+NCIRFL)/10000 , 10 )

        DO JCQ=1,5
          ID    = (JCQ-1)*6
          IZERO = 0
          IRFL  = KBITEC(IRFL,IZERO,ID+1)
          IRFL  = KBITEC(IRFL,IZERO,ID+2)
          IRFL  = KBITEC(IRFL,IZERO,ID+3)
          IRFL  = KBITEC(IRFL,ICQ(JCQ),ID+4)          
          IRFL  = KBITEC(IRFL,IZERO,ID+6)
        ENDDO

        ZOBS(IADO+NCMRFL) = FLOAT(IRFL)
      ENDDO

!  code propre au site de production (NCMSTD)
!  ------------------------------------------

      DO JO=1,INBOBS
        IADO    = INADRO(JO)
        IOAD    = IADRO(JO)
        ISTD    = 0
        IAMEND  = MOD( IOBIN(IOAD+NCISTD) , 1000 )
        ITYPCOL = MOD( IOBIN(IOAD+NCISTD)/1000 , 100 )
        ISTD    = KBITEC(ISTD,IAMEND,1)
        ISTD    = KBITEC(ISTD,ITYPCOL,5)

        ZOBS(IADO+NCMSTD) = FLOAT(ISTD)
      ENDDO

!--------------------------------------------------------------------

!  - 5.6 -  Saisie de la partie optionnelle de la loco.
!           -------------------------------------------

      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        IOTP = IOBIN(IOAD+NCIOTP)
        ITPM = MOD( IOBIN(IOAD+NCIOCH) , 1000 )

        IF ( ITPM.EQ.NGTHR1 .OR. ITPM.EQ.NGTHR2 ) THEN

!  - 5.6.1 -  pour les TOVS
!             -------------

          IONLV = IOBIN(IOAD+NCINLV)
          ZOBS(IADO+NCMHLN)   = FLOAT(NCMFHL+NLNOHTOV)
          ZOBS(IADO+NCMIHLN)  = FLOAT(NLNFHI+NLNOHITOV)
          ZOBS(IADO+NCMOHILN) = FLOAT(NLNOHITOV)
          IFHLN = INT( ZOBS(IADO+NCMHFLN) )
          IADW  = IADO + IFHLN
          DO JW=1,NLNOHITOV
            ZOBS(IADW+JW) = FLOAT(NABSO)
          ENDDO
          DO JW=NLNOHITOV+1,NLNOHTOV
            ZOBS(IADW+JW) = RABSO
          ENDDO
          IOADW = IOAD + NCILET 
          ZOBS(IADW+NCMSOE) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMCHU) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMDPT) = ZOBIN(IOADW+NCIVAR)
          ZOBS(IADW+NCMSLC) = FLOAT(IOBIN(IOADW+NCIFLG))
          IOADW = IOAD + NCILET + NCILBO
          ZOBS(IADW+NCMOZO) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMPP1) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMCLC) = ZOBIN(IOADW+NCIVAR)
          ZOBS(IADW+NCMLSQ) = FLOAT(IOBIN(IOADW+NCIFLG))
          IOADW = IOAD + NCILET + 2*NCILBO
	  IF (CLSID(JO)(6:8) /= '206') THEN
            ZOBS(IADW+NCMHLS) = ZOBIN(IOADW+NCIPPP)
	  ELSE
	    ZOBS(IADW+NCMVS4) = ZOBIN(IOADW+NCIPPP) ! atovs zenith
          ENDIF
          ZOBS(IADW+NCMSKT) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMPP2) = ZOBIN(IOADW+NCIVAR)

!  suppression des 3 premiers wagons d'information auxiliaire

          DO JW=4,IONLV
            IOADWB = IOAD + NCILET + (JW-4)*NCILBO
            IOADW  = IOADWB + 3*NCILBO
            IOBIN(IOADWB+NCIVNM) = IOBIN(IOADW+NCIVNM)
            ZOBIN(IOADWB+NCIPPP) = ZOBIN(IOADW+NCIPPP)
            ZOBIN(IOADWB+NCIPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBIN(IOADWB+NCIVAR) = ZOBIN(IOADW+NCIVAR)
            IOBIN(IOADWB+NCIFLG) = IOBIN(IOADW+NCIFLG)
          ENDDO
          IOBIN(IOAD+NCINLV) = IONLV - 3
        ELSE IF ( ITPM.EQ.NGTHRB ) THEN

!  - 5.6.2 -  pour les ATOVS
!             -------------

          IONLV = IOBIN(IOAD+NCINLV)
          ZOBS(IADO+NCMHLN)   = FLOAT(NCMFHL+NLNOHTOVA)
          ZOBS(IADO+NCMIHLN)  = FLOAT(NLNFHI+NLNOHITOVA)
          ZOBS(IADO+NCMOHILN) = FLOAT(NLNOHITOVA)
          IFHLN = INT( ZOBS(IADO+NCMHFLN) )
          IADW  = IADO + IFHLN
          DO JW=1,NLNOHITOVA
            ZOBS(IADW+JW) = FLOAT(NABSO)
          ENDDO
          DO JW=NLNOHITOVA+1,NLNOHTOVA
            ZOBS(IADW+JW) = RABSO
          ENDDO
          IOADW = IOAD + NCILET 
          ZOBS(IADW+NCMSSIA) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMSTHA) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMSAZA) = ZOBIN(IOADW+NCIVAR)
          ZOBS(IADW+NCMFOVA) = FLOAT(IOBIN(IOADW+NCIFLG))
          IOADW = IOAD + NCILET + NCILBO
          ZOBS(IADW+NCMSABA) = ZOBIN(IOADW+NCIPPP)
          ZOBS(IADW+NCMSOZA) = ZOBIN(IOADW+NCIPRL)
          ZOBS(IADW+NCMSOBA) = ZOBIN(IOADW+NCIVAR)
          ZOBS(IADW+NCMCLCA) = FLOAT(IOBIN(IOADW+NCIFLG))
          IOADW = IOAD + NCILET + 2*NCILBO
          ZOBS(IADW+NCMLSQA) = ZOBIN(IOADW+NCIPPP)
	  ZOBS(IADW+NCMSCLA) = ZOBIN(IOADW+NCIPRL)

!  suppression des 3 premiers wagons d'information auxiliaire

          DO JW=4,IONLV
            IOADWB = IOAD + NCILET + (JW-4)*NCILBO
            IOADW  = IOADWB + 3*NCILBO
            IOBIN(IOADWB+NCIVNM) = IOBIN(IOADW+NCIVNM)
            ZOBIN(IOADWB+NCIPPP) = ZOBIN(IOADW+NCIPPP)
            ZOBIN(IOADWB+NCIPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBIN(IOADWB+NCIVAR) = ZOBIN(IOADW+NCIVAR)
            IOBIN(IOADWB+NCIFLG) = IOBIN(IOADW+NCIFLG)
          ENDDO
          IOBIN(IOAD+NCINLV) = IONLV - 3
        ELSE

!  - 5.6.3 -  pour les donnees conventionnelles
!             ---------------------------------

          ZOBS(IADO+NCMHLN)   = FLOAT(NCMFHL+NCMOHL(IOTP))
          ZOBS(IADO+NCMIHLN)  = FLOAT(NLNFHI+NLNOHI(IOTP))
          ZOBS(IADO+NCMOHILN) = FLOAT(NLNOHI(IOTP))
          IFHLN = INT( ZOBS(IADO+NCMHFLN) )
          IADW  = IADO + IFHLN
          DO JW=1,NLNOHI(IOTP)
            ZOBS(IADW+JW) = FLOAT(NABSO)
          ENDDO
          DO JW=NLNOHI(IOTP)+1,NCMOHL(IOTP)
            ZOBS(IADW+JW) = RABSO
          ENDDO
        ENDIF
      ENDDO

!--------------------------------------------------------------------

!  - 5.7 -  Saisie des parametres "simples" des wagons et
!           de la partie dependante du type de l'obs.
!           ---------------------------------------------

      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IOOTP  = IOBIN(IOAD+NCIOTP)
        IONLV  = IOBIN(IOAD+NCINLV)
        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          INADWRDR = INADWRDI + NLNRBI
          INADWTOI = INADW + NCMFBL + NCMRBL
          INADWTOR = INADWTOI + NLNOBI(IOOTP)
          ZOBS(INADW+NCMVNM)      = FLOAT(IOBIN(IOADW+NCIVNM))
          ZOBS(INADW+NCMVCO)      = FLOAT(NPRESVC)
          ZOBS(INADW+NCMDEV1)     = FLOAT(0)
          ZOBS(INADW+NCMDBLE)     = FLOAT(0)
          ZOBS(INADW+NCMESQN)     = FLOAT(NABSO)
          ZOBS(INADW+NCMRER)      = 0.
          ZOBS(INADW+NCMPER)      = 0.
          ZOBS(INADW+NCMPRL)      = ABS( ZOBIN(IOADW+NCIPPP) )
          ZOBS(INADW+NCMPPP)      = ZOBS(INADW+NCMPRL)
          ZOBS(INADWRDI+NCMRBVC)  = FLOAT(NPRESVC)
!         ZOBS(INADWRDR+NCMRBPIO) = ZOBS(INADW+NCMPPP)
          DO JWTO=1,NLNOBI(IOOTP)
            ZOBS(INADWTOI+JWTO) = FLOAT(0)
          ENDDO
          IF ( IOOTP.EQ.NTEMP .OR. IOOTP.EQ.NPILOT ) THEN
            IBFLG = IOBIN(IOADW+NCIFLG)
            IBNSV = KBITLU(IBFLG, 5,1)
            IBNST = KBITLU(IBFLG, 6,1)
            IBNVX = KBITLU(IBFLG, 7,1)
            IBTRO = KBITLU(IBFLG, 8,1)
            IBSUR = KBITLU(IBFLG,10,1)
            IBPAR = KBITLU(IBFLG,14,2)
            IIDNV = 0
            IIDNV = KBITEC(IIDNV,IBNVX,1)
            IIDNV = KBITEC(IIDNV,IBTRO,2)
            IIDNV = KBITEC(IIDNV,IUN,IPOPAR(IBPAR))
            IIDNV = KBITEC(IIDNV,IBSUR,7)
            IIDNV = KBITEC(IIDNV,IBNSV,8)
            IIDNV = KBITEC(IIDNV,IBNST,9)
            ZOBS(INADWTOI+2) = FLOAT(IIDNV)
          ENDIF
          DO JWTO=NLNOBI(IOOTP)+1,NLNOBI(IOOTP)+NLNOBR(IOOTP)
            ZOBS(INADWTOI+JWTO) = RABSO
          ENDDO
        ENDDO
      ENDDO

!  donnees manquantes

      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)
        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          INADWRDR = INADWRDI + NLNRBI
          IF ( ZOBIN(IOADW+NCIPPP).EQ.RABSI ) THEN
            ZOBS(INADW+NCMPRL)      = RABSO
            ZOBS(INADW+NCMPPP)      = RABSO
            ZOBS(INADWRDI+NCMRBVC)  = FLOAT(NABSO)
!           ZOBS(INADWRDR+NCMRBPIO) = RABSO
          ENDIF
        ENDDO
      ENDDO

!--------------------------------------------------------------------

!  - 5.8 -  Saisie des parametres "complexes" des wagons
!           --------------------------------------------

!  codes qualite base de donnees (NCMRDFL)
!  ---------------------------------------

      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IONLV  = IOBIN(IOAD+NCINLV)

        DO JW=1,IONLV
          IOADW  = IOAD + NCILET + (JW-1)*NCILBO
          INADW  = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          IRDFL  = 0
          IPCV   = 4
          IPPA   = 19
          IVCV   = 0
          IVPA   = 0

          IF ( IOBIN(IOADW+NCIFLG).NE.NABSI ) THEN
            IFLGCV = KBITLU(IOBIN(IOADW+NCIFLG),1,2)
            IFLGPA = KBITLU(IOBIN(IOADW+NCIFLG),3,2)
            IVCV   = ICDFLCV(IFLGCV)
            IVPA   = ICDFLPA(IFLGPA)
          ENDIF

          IRDFL = KBITEC(IRDFL,IVCV,IPCV)
          IRDFL = KBITEC(IRDFL,IVPA,IPPA)

          ZOBS(INADW+NCMRDFL) = FLOAT(IRDFL)
        ENDDO

      ENDDO
                      
!  codes liste noire (NCMFLG et NCMDSTA)
!  -------------------------------------

      DO JO=1,INBOBS
        IADO    = INADRO(JO)
        IOAD    = IADRO(JO)
        ICMLET  = INT(ZOBS(IADO+NCMHLN))
        ICMLBO  = INT(ZOBS(IADO+NCMBLN))
        IOTP    = IOBIN(IOAD+NCIOTP)
        IONLV   = IOBIN(IOAD+NCINLV)
        ICODM   = MOD( IOBIN(IOAD+NCIOCH) , 1000 )
        IPHV    = MOD( IOBIN(IOAD+NCIOCH)/10000 , 10 )
        ZALTSTA = ZOBS(IADO+NCMALT)
        CLBDM   = CLNMS(ICODM)
        LLOBLN  = .FALSE.
        ISIDOR  = 0

        DO J=1,200
          LLVNMLN(J) = .FALSE.
        ENDDO

! bornage geographique des SATOB et suppression de INDSAT

!                            positions   identifiants
!  satellites    Meteosat 7      0
!                Meteosat 5     63
!                Himawari      140 
!                GOES 10       -135
!                GOES 7        -75

        IF ( IOTP.EQ.NSATOB ) THEN
          ITYPSB = MOD( IOBIN(IOAD+NCIOCH)/1000 , 100 )
          ICLNSB = 0
          IF ( ITYPSB.EQ.72 ) ICLNSB = 1
          ZLAT   = ZOBIN(IOAD+NCILAT)
          ZLON   = ZOBIN(IOAD+NCILON)

! suppression "noir-listage" des SATGEO

          IF ( ICODM.EQ.NSTB86 ) THEN
!           ISIDOR = 1
!           LLOBLN = .TRUE.
          ELSE IF ( ITYPSB.EQ.63 .OR. ITYPSB.EQ.64 .OR. 
     &              ITYPSB.EQ.69                        ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ELSE IF ( ZLAT.GT.50. .OR. ZLAT.LT.-50.
     &              .OR. ( CLSID(JO)(6:8).EQ.'052' .AND.
     &                     ( ZLON.LT.13. .OR. ZLON.GT.113.   ) ) 
     &              .OR. ( CLSID(JO)(6:8).EQ.'054' .AND.
     &                     ( ZLON.LT.-50. .OR. ZLON.GT.50.   ) ) 
     &              .OR. ( ITYPSB.EQ.60 .AND.
     &                     ( ZLON.LT.-180.                  .OR. 
     &                       (ZLON.GT.-25..AND.ZLON.LT.175.).OR.
     &                       ZLON.GT.180.                    ) ) 
     &              .OR. ( ITYPSB.EQ.68 .AND.
     &                     ( ZLON.LT.-180.                  .OR. 
     &                       (ZLON.GT.-170..AND.ZLON.LT.90.).OR.
     &                       ZLON.GT.180.                    ) ) 
     &            ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ENDIF

! "noir-listage" des SATEM issu du CMS Lannion
! "noir-listage" des donnees du 206

        ELSE IF ( IOTP.EQ.NSATEM ) THEN

          IF ( CLSID(JO)(6:6).EQ.'0' ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ENDIF

          IF ( CLSID(JO)(6:8).EQ.'206' ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.
          ENDIF

! "noir-listage" des donnees ERS1

        ELSE IF ( ICODM.EQ.NSCAT1 ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.

! "noir-listage" des EUROPROFIL et des PROFILER

        ELSE IF ( CLBDM.EQ.'EUROPROFIL' .OR.
     &            CLBDM.EQ.'PROFILER  '      ) THEN
            ISIDOR = 1
            LLOBLN = .TRUE.

! "noir-listage" des humidites des AIREP, des AMDAR et des ACAR

        ELSE IF ( CLBDM.EQ.'AIREP     ' .OR.
     &            CLBDM.EQ.'AMDAR     ' .OR.
     &            CLBDM.EQ.'ACAR      '      ) THEN
          ISIDOR  = 1
          LLVNMLN( NVNUMB(5) ) = .TRUE.

! "noir-listage" des geopotentiels des TEMP DROP

        ELSE IF ( CLBDM.EQ.'TEMPDROP  ' ) THEN
          ISIDOR = 1
          LLVNMLN( NVNUMB(3) ) = .TRUE.
        ENDIF

! autres messages si presence de liste noire

        IF ( LLLINO ) THEN

          IF ( INSTLN(IOTP).GT.0 ) THEN
            DO JST=1,INSTLN(IOTP)
              IF ( CLSID(JO).EQ.CLONE(IOTP,JST) .AND.
     &             CLBDM.EQ.CLTPMS(IOTP,JST)          ) THEN
                ISIDOR = 1
                LLVNMLN( ICODLN(IOTP,JST) ) = .TRUE.
                IF ( IOTP.EQ.NSYNOP ) THEN
                  IF ( ICODLN(IOTP,JST).EQ.NVNUMB(10) ) THEN
                    LLVNMLN( NVNUMB( 7) ) = .TRUE.
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ELSE IF ( ICODLN(IOTP,JST).EQ.NVNUMB(7) ) THEN
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ENDIF
                ELSE IF ( IOTP.EQ.NTEMP ) THEN
                  IF ( ICODLN(IOTP,JST).EQ.NVNUMB(3) ) THEN
                    LLVNMLN( NVNUMB( 5) ) = .TRUE.
                    LLVNMLN( NVNUMB( 8) ) = .TRUE.
                    LLVNMLN( NVNUMB( 9) ) = .TRUE.
                    LLVNMLN( NVNUMB(58) ) = .TRUE.
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ELSE IF ( ICODLN(IOTP,JST).EQ.NVNUMB(8) ) THEN
                    LLVNMLN( NVNUMB( 5) ) = .TRUE.
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ELSE IF ( ICODLN(IOTP,JST).EQ.NVNUMB(5) ) THEN
                    LLVNMLN( NVNUMB(63) ) = .TRUE.
                  ENDIF
                ENDIF
              ENDIF
            ENDDO
          ENDIF

        ENDIF

        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          INADWRDR = INADWRDI + NLNRBI
          IOVNM    = IOBIN(IOADW+NCIVNM)
          IOFLG    = 0
          IODSTA   = 0
          IODSTA = KBITEC(IODSTA,IPACTIF(IOVNM),1)
          IODSTA = KBITEC(IODSTA,IPPASSIF(IOVNM),2)

          IF ( LLVNMLN(IOVNM) .OR. LLOBLN ) THEN
            IOFLG  = KBITEC(IOFLG,1,20)
            IODSTA = KBITEC(IODSTA,1,4)
          ELSE
            IOFLG = KBITEC(IOFLG,1,17)
          ENDIF

          ZOBS(INADW+NCMFLG)  = FLOAT(IOFLG)
          ZOBS(INADW+NCMDSTA) = FLOAT(IODSTA)

!  conversion altitude en pression si necessaire
!  ---------------------------------------------

          IFLGZ = 0
          IF ( IOBIN(IOADW+NCIFLG).NE.NABSI ) 
     &       IFLGZ = KBITLU(IOBIN(IOADW+NCIFLG),13,1)

          IF ( IFLGZ.EQ.1 ) THEN
            ZOBS(INADWRDI+NCMRBVC) = FLOAT(NHEIGVC)
            IF ( ICODM.EQ.NWPPCD )
     &        ZOBS(INADW+NCMPRL) = ZOBS(INADW+NCMPRL) + ZALTSTA
            ZALT = ZOBS(INADW+NCMPRL)
            IF ( IOTP.EQ.NPILOT .AND. ICODM.NE.NWPPCD .AND. 
     &        ICODM.NE.NEWPCD ) ZALT = ZALT / RG

            IF ( ZALT.LE.RATMSZ(2) ) THEN
              INIV = 1
            ELSE IF ( ZALT.LE.RATMSZ(3) ) THEN
              INIV = 2
            ELSE IF ( ZALT.LE.RATMSZ(4) ) THEN
              INIV = 3
            ELSE IF ( ZALT.LE.RATMSZ(5) ) THEN
              INIV = 4
            ELSE IF ( ZALT.LE.RATMSZ(6) ) THEN
              INIV = 5
            ELSE IF ( ZALT.LE.RATMSZ(7) ) THEN
              INIV = 6
            ELSE IF ( ZALT.LE.RATMSZ(8) ) THEN
              INIV = 7
            ELSE IF ( ZALT.LE.RATMSZ(9) ) THEN
              INIV = 8
            ELSE
              INIV = 9
            ENDIF

            ZZDT = RDTDZ(INIV)
            ZZDZ = ZALT - RATMSZ(INIV)

            IF ( ZZDT.NE.0. ) THEN
              ZPRES = RATMSP(INIV) *
     &                (1.+ZZDT*ZZDZ/RATMST(INIV))**(-RG/RD/ZZDT)
            ELSE
              ZPRES = RATMSP(INIV)
     &                * EXP(-RG/RD/RATMST(INIV)*ZZDZ)
            ENDIF

            ZOBS(INADW+NCMPPP)      = ZPRES
!           ZOBS(INADWRDR+NCMRBPIO) = ZOBS(INADW+NCMPPP)
          ENDIF
        ENDDO
      ENDDO

!--------------------------------------------------------------------

!  - 5.9 -  Saisie des valeurs obervees ou mesurees
!           ---------------------------------------

      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        IOAD   = IADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        IOOTP  = IOBIN(IOAD+NCIOTP)
        IONLV  = IOBIN(IOAD+NCINLV)
        INWS   = 0

        DO JW=1,IONLV
          IOADW    = IOAD + NCILET + (JW-1)*NCILBO
          INADW    = IADO + ICMLET + (IADWNT(IPWNT(JO)+JW)-1)*ICMLBO
          INADWRDI = INADW + NCMFBL
          IOVNM    = IOBIN(IOADW+NCIVNM)

!  Saisie d'un vent (conversion de DD et FF en u et v)

          IF ( IOVNM.EQ.NVNUMB( 1) .OR. IOVNM.EQ.NVNUMB(56) .OR.
     &         IOVNM.EQ.NVNUMB(62)      ) THEN
            ZOBS(INADW+NCMVAR) = - ZOBIN(IOADW+NCIPRL) *
     &                           SIN(ZOBIN(IOADW+NCIVAR)*RDERAD)

            INADWB   = INADW
            INADW    = INADW + ICMLBO
            INADWRDI = INADW + NCMFBL
            INADWRDR = INADWRDI + NLNRBI
            INADWTOI = INADW + NCMFBL + NCMRBL
            INADWTOR = INADWTOI + NLNOBI(IOOTP)
            INWS     = INWS + 1
            IF ( IOVNM.EQ.NVNUMB(62) ) THEN
              ZOBS(INADW+NCMVNM)    = FLOAT(NVNUMB(61))
            ELSE
              ZOBS(INADW+NCMVNM)    = FLOAT(IOBIN(IOADW+NCIVNM)+1)
            ENDIF
            ZOBS(INADW+NCMVCO)    = ZOBS(INADWB+NCMVCO)
            ZOBS(INADW+NCMRDFL)   = ZOBS(INADWB+NCMRDFL)
            ZOBS(INADW+NCMFLG)    = ZOBS(INADWB+NCMFLG)
            ZOBS(INADW+NCMDSTA)   = ZOBS(INADWB+NCMDSTA)
            ZOBS(INADW+NCMDEV1)   = ZOBS(INADWB+NCMDEV1)
            ZOBS(INADW+NCMDBLE)   = ZOBS(INADWB+NCMDBLE)
            ZOBS(INADW+NCMESQN)   = ZOBS(INADWB+NCMESQN)
            ZOBS(INADW+NCMDBLE)   = ZOBS(INADWB+NCMDBLE)
            ZOBS(INADW+NCMPPP)    = ZOBS(INADWB+NCMPPP)
            ZOBS(INADW+NCMPRL)    = ZOBS(INADWB+NCMPRL)
            ZOBS(INADW+NCMVAR)    = - ZOBIN(IOADW+NCIPRL) *
     &                              COS(ZOBIN(IOADW+NCIVAR)*RDERAD)
            IFLGP = 0
            IFLGZ = 0
            IF ( IOBIN(IOADW+NCIFLG).NE.NABSI ) THEN
              IFLGP =KBITLU(IOBIN(IOADW+NCIFLG),12,1)
              IFLGZ =KBITLU(IOBIN(IOADW+NCIFLG),13,1)
            ENDIF
            IF ( IFLGP.EQ.1 ) THEN
              ZOBS(INADWRDI+NCMRBVC) = FLOAT(NPRESVC)
            ELSE IF ( IFLGZ.EQ.1 ) THEN
              ZOBS(INADWRDI+NCMRBVC) = FLOAT(NHEIGVC)
            ENDIF
!           ZOBS(INADWRDR+NCMRBPIO) = ZOBS(INADW+NCMPPP)
            DO JWTO=1,NLNOBI(IOOTP)
              ZOBS(INADWTOI+JWTO) = FLOAT(0)
            ENDDO
            IF ( IOOTP.EQ.NTEMP .OR. IOOTP.EQ.NPILOT )
     &        ZOBS(INADWTOI+2) = ZOBS(INADWTOI+2-ICMLBO)
            DO JWTO=NLNOBI(IOOTP)+1,NLNOBI(IOOTP)+NLNOBR(IOOTP)
              ZOBS(INADWTOI+JWTO) = RABSO
            ENDDO

!  Saisie des composantes u et v des PROFILER

          ELSE IF ( IOVNM.EQ.NVNUMB(2) ) THEN
            ZOBS(INADW+NCMVNM) = FLOAT(NVNUMB(1))
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

            INADWB   = INADW
            INADW    = INADW + ICMLBO
            INADWRDI = INADW + NCMFBL
            INADWRDR = INADWRDI + NLNRBI
            INADWTOI = INADW + NCMFBL + NCMRBL
            INADWTOR = INADWTOI + NLNOBI(IOOTP)
            INWS     = INWS + 1
            ZOBS(INADW+NCMVNM)    = FLOAT(NVNUMB(2))
            ZOBS(INADW+NCMVCO)    = ZOBS(INADWB+NCMVCO)
            ZOBS(INADW+NCMRDFL)   = ZOBS(INADWB+NCMRDFL)
            ZOBS(INADW+NCMFLG)    = ZOBS(INADWB+NCMFLG)
            ZOBS(INADW+NCMDSTA)   = ZOBS(INADWB+NCMDSTA)
            ZOBS(INADW+NCMDEV1)   = ZOBS(INADWB+NCMDEV1)
            ZOBS(INADW+NCMDBLE)   = ZOBS(INADWB+NCMDBLE)
            ZOBS(INADW+NCMESQN)   = ZOBS(INADWB+NCMESQN)
            ZOBS(INADW+NCMDBLE)   = ZOBS(INADWB+NCMDBLE)
            ZOBS(INADW+NCMPPP)    = ZOBS(INADWB+NCMPPP)
            ZOBS(INADW+NCMPRL)    = ZOBS(INADWB+NCMPRL)
            ZOBS(INADW+NCMVAR)    = ZOBIN(IOADW+NCIPRL)
            DO JWTO=NLNOBI(IOOTP)+1,NLNOBI(IOOTP)+NLNOBR(IOOTP)
              ZOBS(INADWTOI+JWTO) = RABSO
            ENDDO

!  Saisie d'un geopotentiel

          ELSE IF ( IOVNM.EQ.NVNUMB( 3) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Saisie d'une humidite (passage de pourcents a l'intervalle 0,1)

          ELSE IF ( IOVNM.EQ.NVNUMB( 5) .OR. IOVNM.EQ.NVNUMB( 7) .OR.
     &              IOVNM.EQ.NVNUMB(58)      ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR) * 0.01

!  Saisie d'une humidite specifique

          ELSE IF ( IOVNM.EQ.NVNUMB(63) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
            ZOBS(INADW+NCMOER) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMFOE) = ZOBS(INADW+NCMOER)

!  Saisie de temperature

          ELSE IF ( IOVNM.EQ.NVNUMB( 8) .OR. IOVNM.EQ.NVNUMB( 9) .OR.
     &              IOVNM.EQ.NVNUMB(10) .OR. IOVNM.EQ.NVNUMB(11) .OR.
     &              IOVNM.EQ.NVNUMB(12)      ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Saisie de temperature de brillance

          ELSE IF ( IOVNM.EQ.NVNUMB(50) ) THEN
            ZOBS(INADW+NCMVAR)     = ZOBIN(IOADW+NCIVAR)
            ZOBS(INADW+NCMVCO)     = FLOAT(NTOVCVC)
            ZOBS(INADWRDI+NCMRBVC) = FLOAT(NTOVCVC)

!  Saisie d'epaisseur de couche (pour les SATEM)

          ELSE IF ( IOVNM.EQ.NVNUMB(4) ) THEN
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Saisie de temperature virtuelle (conversion en epaisseur)

          ELSE IF ( IOVNM.EQ.NVNUMB(67) ) THEN
            ZOBS(INADW+NCMVNM) = FLOAT(NVNUMB(4))
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = RCOEF * ZOBIN(IOADW+NCIVAR) *
     &         ALOG10(ZOBS(INADW+NCMPRL)/ZOBS(INADW+NCMPPP)) * RG

!  Saisie des precipitations (passage de mm en kg/m2/s)
!  (duree stockee dans NCMPRL)

          ELSE IF ( IOVNM.EQ.NVNUMB(34) ) THEN
            ZPLUIE = ZOBIN(IOADW+NCIVAR)
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZPLUIE / ZOBS(INADW+NCMPRL)

!  Saisie de la neige (passage de cm en m)

          ELSE IF ( IOVNM.EQ.NVNUMB(46) ) THEN
            IF ( ZOBIN(IOADW+NCIPRL).NE.RABSI ) 
     &         ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Saisie des contenus en eau precipitable

          ELSE IF ( IOVNM.EQ.NVNUMB(6) ) THEN
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Saisie des nebulosites

          ELSE IF ( IOVNM.EQ.NVNUMB(45) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Saisie de l'ozone

          ELSE IF ( IOVNM.EQ.NVNUMB(68) ) THEN
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)

!  Autre parametre

          ELSE
            ZOBS(INADW+NCMPRL) = ZOBIN(IOADW+NCIPRL)
            ZOBS(INADW+NCMVAR) = ZOBIN(IOADW+NCIVAR)
            WRITE (NULOUT,591) IOBIN(IOAD+NCIOTP),JO,IOVNM
 591        FORMAT(' Type d''obs. : ',I2,'   obs. numero ',I5,
     &             '   code parametre : ',I3)
          ENDIF

        ENDDO

!  correction, si necessaire, du nombre de wagons

        INNLV = IONLV + INWS
        ZOBS(IADO+NCMNLV) = FLOAT(INNLV)

!  saisie de la longueur du train

        ZOBS(IADO+NCMRLN) = ICMLET + INNLV*ICMLBO
      ENDDO

!--------------------------------------------------------------------

!  - 5.10 -  Ecart-type d'erreur d'obs.
!            --------------------------

      CALL BATOR_SIGMAO(ZOBS,IFIN,INBOBS,INADRO)

!--------------------------------------------------------------------

!  - 5.11 -  Initialisation de NCMONM et NCMESQN
!            -----------------------------------

      IPTO = 0
      IPTW = 0
      DO JO=1,INBOBS
        IADO   = INADRO(JO)
        ICMLET = INT(ZOBS(IADO+NCMHLN))
        ICMLBO = INT(ZOBS(IADO+NCMBLN))
        INLV   = INT(ZOBS(IADO+NCMNLV))
        IPTO   = IPTO + 1
        ZOBS(IADO+NCMONM) = FLOAT(IPTO)
        DO JW=1,INLV
          IADW = IADO + ICMLET + (JW-1)*ICMLBO
          IPTW = IPTW + 1
          ZOBS(IADW+NCMESQN) = FLOAT(IPTW)
        ENDDO
      ENDDO

! verif valeurs manquantes du fichier

      DO J=1,IFIN
	IF(ZOBS(J)==RABSI) ZOBS(J)=RABSO
      ENDDO

!--------------------------------------------------------------------

!  - 6 -  calcul de variables descriptives et impressions
!         -----------------------------------------------

      INCD1DR   = 0
      INCD1MR   = 0
      INCD1RM   = 0
      INCD1TO   = 0
      INCD1NSY  = 0
      INCD1NAI  = 0
      INCD1NSA  = 0
      INCD1NDB  = 0
      INCD1NTE  = 0
      INCD1NPI  = 0
      INCD1NSM  = 0
      INCD1NT   = 0
      INCD1NPA  = 0
      INCD1NSC  = 0
      INCD1NRR  = 0
      INCD1NSSM = 0
      INCD1NAT  = 0
      INCD1AL   = 0

      DO JO=1,INBOBS
        IADO = INADRO(JO)
        IOAD = IADRO(JO)
        IRLN = INT(ZOBS(IADO+NCMRLN))
        IOTP = INT(ZOBS(IADO+NCMOTP))
        ZLON = ZOBS(IADO+NCMLON) * RADDEG
        ICDM = KBITLU(INT(ZOBS(IADO+NCMOCH)),1,10)

        INCD1DR = INCD1DR + 1
        INCD1AL = INCD1AL + IRLN
        INCD1RM = MAX0( IRLN , INCD1RM )
        INCD1TO = INCD1TO + 1

        IF ( IOTP.EQ.NSYNOP ) THEN
          INCD1NSY = INCD1NSY + 1
          IF ( ICDM.EQ.NSRSCD .OR. ICDM.EQ.NATSCD ) THEN
            INBSYNOP = INBSYNOP + 1
          ELSE IF ( ICDM.EQ.NSHSCD .OR. ICDM.EQ.NABSCD .OR.
     &              ICDM.EQ.NSHRED .OR. ICDM.EQ.NATSHS      ) THEN
            INBSHIP = INBSHIP + 1
          ELSE IF ( ICDM.EQ.NSYNOR ) THEN
            INBSYNOR = INBSYNOR + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NAIREP ) THEN
          INCD1NAI = INCD1NAI + 1
          IF ( ICDM.EQ.NAIRCD ) THEN
            INBAIREP = INBAIREP + 1
          ELSE IF ( ICDM.EQ.NAMDAR ) THEN
            INBAMDAR = INBAMDAR + 1
          ELSE IF ( ICDM.EQ.NACARS ) THEN
            INBACAR = INBACAR + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NSATOB ) THEN
          INCD1NSA = INCD1NSA + 1
          IF ( ICDM.EQ.NSTBCD ) THEN
            INBSATOB = INBSATOB + 1
          ELSE IF ( ICDM.EQ.NSTB86 ) THEN
            INBSATGEO = INBSATGEO + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NDRIBU ) THEN
          INCD1NDB = INCD1NDB + 1
          IF ( ICDM.EQ.NDRBCD ) THEN
            INBBUOY = INBBUOY + 1
          ELSE IF ( ICDM.EQ.NBATHY ) THEN
            INBBATHY = INBBATHY + 1
          ELSE IF ( ICDM.EQ.NTESAC ) THEN
            INBTESAC = INBTESAC + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NTEMP ) THEN
          INCD1NTE = INCD1NTE + 1
          IF ( ICDM.EQ.NLDTCD ) THEN
            INBTEMP = INBTEMP + 1
          ELSE IF ( ICDM.EQ.NSHTCD ) THEN
            INBTEMPSHIP = INBTEMPSHIP + 1
          ELSE IF ( ICDM.EQ.NMBTMP ) THEN
            INBTEMPMOBIL = INBTEMPMOBIL + 1
          ELSE IF ( ICDM.EQ.NTDROP ) THEN
            INBTEMPDROP = INBTEMPDROP + 1
          ELSE IF ( ICDM.EQ.NSIMTE ) THEN
            INBTEMPSIMUL = INBTEMPSIMUL + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NPILOT ) THEN
          INCD1NPI = INCD1NPI + 1
          IF ( ICDM.EQ.NLDPCD ) THEN
            INBPILOT = INBPILOT + 1
          ELSE IF ( ICDM.EQ.NSHPCD ) THEN
            INBPILOTSHIP = INBPILOTSHIP + 1
          ELSE IF ( ICDM.EQ.NWPPCD ) THEN
            INBPROFILER   = INBPROFILER + 1
          ELSE IF ( ICDM.EQ.NEWPCD ) THEN
            INBEUROPROFIL = INBEUROPROFIL + 1
          ELSE IF ( ICDM.EQ.NMBPLT ) THEN
            INBPILOTMOBIL = INBPILOTMOBIL + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NSATEM ) THEN
          IF ( ICDM.EQ.NSTMCD ) THEN                  
            INCD1NSM = INCD1NSM + 1
            INBSATEM = INBSATEM + 1
          ELSE IF ( ICDM.EQ.NSTOVS .OR. 
     &              ICDM.EQ.NGTHR1 .OR. ICDM.EQ.NGTHR2 ) THEN
            INCD1NT    = INCD1NT + 1
            INBTOVS120 = INBTOVS120 + 1
	  ELSE IF ( ICDM == NGTHRB ) THEN
            INCD1NAT    = INCD1NAT + 1
	    INBATOVS = INBATOVS + 1
          ENDIF
        ELSE IF ( IOTP.EQ.NPAOB ) THEN
          INCD1NPA = INCD1NPA + 1
        ELSE IF ( IOTP.EQ.NSCATT ) THEN
          INCD1NSC   = INCD1NSC + 1
          INBERS1UWI = INBERS1UWI + 1
        ELSE IF ( IOTP.EQ.NRAWRA ) THEN
          INCD1NRR = INCD1NRR + 1
        ENDIF

      ENDDO

!  impressions
!  -----------

      INOSAT = 0
      ILYAST = 0
      ILYATO = 0
      ILYAAU = 0

      DO JO=1,INBOTP(NSATEM)
        I1     = (ICHAR(CLSID(IPROTP(NSATEM)+JO)(6:6))-48)*100
        I2     = (ICHAR(CLSID(IPROTP(NSATEM)+JO)(7:7))-48)*10
        I3     = ICHAR(CLSID(IPROTP(NSATEM)+JO)(8:8))-48
        IINDIC = I1 + I2 + I3
        IADO   = IADRO(IPROTP(NSATEM)+JO)
        ICODM  = MOD( IOBIN(IADO+NCIOCH) , 1000 )
        ITRMR  = MOD( IOBIN(IADO+NCIOCH)/100000000 , 10 )
        IF ( ICODM.EQ.NSTMCD ) THEN
          IMT    = 1
          ILYAST = 1
        ELSE IF ( ICODM.EQ.NGTHR1 .OR. ICODM.EQ.NGTHR2 .OR.
     &	    ICODM.EQ.NGTHRB ) THEN
          IMT    = 2
          ILYATO = 1
        ELSE
          IMT    = 3
          ILYAAU = 1
        ENDIF
        ISIDOR = 0

        DO JST=1,JPXSAT
          IF ( IINDIC.EQ.ITYPSAT(JST) ) ISIDOR = JST
        ENDDO

        IF ( ISIDOR.NE.0 ) THEN
          INBSAT(ISIDOR)          = INBSAT(ISIDOR) + 1
          INTCV(ISIDOR,IMT,ITRMR) = INTCV(ISIDOR,IMT,ITRMR) + 1
        ELSE
          INOSAT = INOSAT + 1
          IF ( INOSAT.LE.JPXSAT ) THEN
            ITYPSAT(INOSAT)          = IINDIC
            INBSAT(INOSAT)           = INBSAT(INOSAT) + 1
            CLNOSAT(INOSAT,IMT)(1:1) = CLSID(IPROTP(NSATEM)+JO)(6:6)
            CLNOSAT(INOSAT,IMT)(2:2) = CLSID(IPROTP(NSATEM)+JO)(7:7)
            CLNOSAT(INOSAT,IMT)(3:3) = CLSID(IPROTP(NSATEM)+JO)(8:8)
            INTCV(INOSAT,IMT,ITRMR)  = INTCV(INOSAT,IMT,ITRMR) + 1
          ENDIF
        ENDIF
      ENDDO

      IF ( ILYAST.EQ.1 ) THEN
        WRITE (NULOUT,603)
        IMT  = 1
        INB0 = 0
        INB1 = 0
        INB2 = 0
        INB3 = 0
        DO JST=1,JPXSAT
          ITOT = INTCV(JST,IMT,0) + INTCV(JST,IMT,1) +
     &           INTCV(JST,IMT,2) + INTCV(JST,IMT,3)
          IF ( ITOT.GT.0 ) WRITE (NULOUT,606) CLNOSAT(JST,IMT),
     &       INTCV(JST,IMT,0),INTCV(JST,IMT,1),INTCV(JST,IMT,2),
     &       INTCV(JST,IMT,3),ITOT
          INB0 = INB0 + INTCV(JST,IMT,0)
          INB1 = INB1 + INTCV(JST,IMT,1)
          INB2 = INB2 + INTCV(JST,IMT,2)
          INB3 = INB3 + INTCV(JST,IMT,3)
        ENDDO
        WRITE (NULOUT,607) INB0,INB1,INB2,INB3,INB0+INB1+INB2+INB3
      ENDIF
      IF ( ILYATO.EQ.1 ) THEN
        WRITE (NULOUT,604)
        IMT  = 2
        INB0 = 0
        INB1 = 0
        INB2 = 0
        INB3 = 0
        DO JST=1,JPXSAT
          ITOT = INTCV(JST,IMT,0) + INTCV(JST,IMT,1) +
     &           INTCV(JST,IMT,2) + INTCV(JST,IMT,3)
          IF ( ITOT.GT.0 ) WRITE (NULOUT,606) CLNOSAT(JST,IMT),
     &       INTCV(JST,IMT,0),INTCV(JST,IMT,1),INTCV(JST,IMT,2),
     &       INTCV(JST,IMT,3),ITOT
          INB0 = INB0 + INTCV(JST,IMT,0)
          INB1 = INB1 + INTCV(JST,IMT,1)
          INB2 = INB2 + INTCV(JST,IMT,2)
          INB3 = INB3 + INTCV(JST,IMT,3)
        ENDDO
        WRITE (NULOUT,607) INB0,INB1,INB2,INB3,INB0+INB1+INB2+INB3
      ENDIF
      IF ( ILYAAU.EQ.1 ) THEN
        WRITE (NULOUT,605)
        IMT  = 3
        INB0 = 0
        INB1 = 0
        INB2 = 0
        INB3 = 0
        DO JST=1,JPXSAT
          ITOT = INTCV(JST,IMT,0) + INTCV(JST,IMT,1) +
     &           INTCV(JST,IMT,2) + INTCV(JST,IMT,3)
          IF ( ITOT.GT.0 ) WRITE (NULOUT,606) CLNOSAT(JST,IMT),
     &       INTCV(JST,IMT,0),INTCV(JST,IMT,1),INTCV(JST,IMT,2),
     &       INTCV(JST,IMT,3),ITOT
          INB0 = INB0 + INTCV(JST,IMT,0)
          INB1 = INB1 + INTCV(JST,IMT,1)
          INB2 = INB2 + INTCV(JST,IMT,2)
          INB3 = INB3 + INTCV(JST,IMT,3)
        ENDDO
        WRITE (NULOUT,607) INB0,INB1,INB2,INB3,INB0+INB1+INB2+INB3
      ENDIF

      INBOCOP = INBSYNOP      + INBSHIP       + INBSYNOR      +
     &          INBAIREP      + INBAMDAR      + INBACAR       +
     &          INBSATOB      + INBSATGEO     + 
     &          INBBUOY       + INBBATHY      + INBTESAC      +
     &          INBTEMP       + INBTEMPSHIP   + INBTEMPMOBIL  +
     &          INBPILOT      + INBPILOTSHIP  + INBPILOTMOBIL +
     &          INBEUROPROFIL + INBPROFILER   +
     &          INBSATEM      + INBTOVS120    + INBATOVS      +
     &          INBERS1UWI

      IF ( INBSYNOP.GT.0      ) WRITE (CLNOEC( 1),'(I6)') INBSYNOP
      IF ( INBSHIP.GT.0       ) WRITE (CLNOEC( 2),'(I6)') INBSHIP 
      IF ( INBSYNOR.GT.0      ) WRITE (CLNOEC( 3),'(I6)') INBSYNOR
      IF ( INBSYNOP+INBSHIP+INBSYNOR.GT.0 ) 
     &   WRITE (CLNOEC( 4),'(I6)') INBSYNOP + INBSHIP + INBSYNOR
      IF ( INBAIREP.GT.0      ) WRITE (CLNOEC( 5),'(I6)') INBAIREP
      IF ( INBAMDAR.GT.0      ) WRITE (CLNOEC( 6),'(I6)') INBAMDAR
      IF ( INBACAR.GT.0       ) WRITE (CLNOEC( 7),'(I6)') INBACAR 
      IF ( INBAIREP+INBAMDAR+INBACAR.GT.0 )
     &   WRITE (CLNOEC( 8),'(I6)') INBAIREP + INBAMDAR + INBACAR
      IF ( INBSATOB.GT.0      ) WRITE (CLNOEC( 9),'(I6)') INBSATOB
      IF ( INBSATGEO.GT.0     ) WRITE (CLNOEC(10),'(I6)') INBSATGEO
      IF ( INBSATOB+INBSATGEO.GT.0 )
     &   WRITE (CLNOEC(11),'(I6)') INBSATOB + INBSATGEO
      IF ( INBBUOY.GT.0       ) WRITE (CLNOEC(12),'(I6)') INBBUOY 
      IF ( INBBATHY.GT.0      ) WRITE (CLNOEC(13),'(I6)') INBBATHY
      IF ( INBTESAC.GT.0      ) WRITE (CLNOEC(14),'(I6)') INBTESAC
      IF ( INBBUOY+INBBATHY+INBTESAC.GT.0 )
     &   WRITE (CLNOEC(15),'(I6)') INBBUOY + INBBATHY + INBTESAC
      IF ( INBTEMP.GT.0       ) WRITE (CLNOEC(16),'(I6)') INBTEMP 
      IF ( INBTEMPSHIP.GT.0   ) WRITE (CLNOEC(17),'(I6)') INBTEMPSHIP
      IF ( INBTEMPDROP.GT.0   ) WRITE (CLNOEC(18),'(I6)') INBTEMPDROP
      IF ( INBTEMPMOBIL.GT.0  ) WRITE (CLNOEC(19),'(I6)') INBTEMPMOBIL
      IF ( INBTEMP+INBTEMPSHIP+INBTEMPDROP+INBTEMPMOBIL.GT.0 )
     &   WRITE (CLNOEC(20),'(I6)') INBTEMP + INBTEMPSHIP +
     &                             INBTEMPSIMUL + INBTEMPDROP
      IF ( INBPILOT.GT.0      ) WRITE (CLNOEC(21),'(I6)') INBPILOT
      IF ( INBPILOTSHIP.GT.0  ) WRITE (CLNOEC(22),'(I6)') INBPILOTSHIP
      IF ( INBPILOTMOBIL.GT.0 ) WRITE (CLNOEC(23),'(I6)') INBPILOTMOBIL
      IF ( INBEUROPROFIL.GT.0 ) WRITE (CLNOEC(24),'(I6)') INBEUROPROFIL
      IF ( INBPROFILER.GT.0   ) WRITE (CLNOEC(25),'(I6)') INBPROFILER
      IF ( INBPILOT+INBPILOTSHIP+INBPILOTMOBIL+
     &     INBEUROPROFIL+INBPROFILER.GT.0 )
     &  WRITE (CLNOEC(26),'(I6)') 
     &    INBPILOT+INBPILOTSHIP+INBPILOTMOBIL+INBEUROPROFIL+INBPROFILER
      IF ( INBSATEM.GT.0      ) WRITE (CLNOEC(27),'(I6)') INBSATEM   
      IF ( INBTOVS120.GT.0    ) WRITE (CLNOEC(28),'(I6)') INBTOVS120 
      IF ( INBATOVS > 0       ) WRITE (CLNOEC(29),'(I6)') INBATOVS
      IF ( INBERS1UWI.GT.0    ) WRITE (CLNOEC(30),'(I6)') INBERS1UWI
      IF ( INBERS1UWI.GT.0    ) CLNOEC(31) = CLNOEC(30)

      IF ( INBOCOP.GT.0       ) WRITE (CLNOEC(32),'(I6)') INBOCOP

      WRITE (NULOUT,601) (CLNOEC(J),J=1,32)

 601  FORMAT(/,5X,'Nombres de messages copies',50X,'total cat.',//,
     &       ' SYNOP      :',A6,'  SHIP',8X,':',A6,'  SYNOR      :',
     &       A6,23X,A6,/,' AIREP      :',A6,'  AMDAR       :',A6,
     &       '  ACAR       :',A6,23X,A6,/,' SATOB      :',A6,'  SAT',
     &       'GEO      :',A6,43X,A6,/,' BUOY',7X,':',A6,'  BATHY   ',
     &       '    :',A6,'  TESAC      :',A6,23X,A6,/,' TEMP       :',
     &       A6,'  TEMPSHIP    :',A6,'  TEMPDROP   :',A6,'  TEMPMOB',
     &       'IL  :',A6,3X,A6,/,' PILOT      :',A6,'  PILOTSHIP   :',
     &       A6,'  PILOTMOBIL :',A6,/,' EUROPROFIL :',A6,'  PROFILE',
     &       'R    :',A6,43X,A6,/,' SATEM      :',A6,'  TOVS_nesdis',
     &       ' :',A6,'  TOVS_brut  :',A6,/,' ERS1UWI    :',A6,,64X,A6
     &       ,//,' nombre total d''observations copiees  : ',A6,//)

 603  FORMAT(/,'  observations SATEM de la categorie NSATEM ',/,1X,
     &       70('-'),//,4X,'indicatif',14X,'indicateur terre/mer',/,4X,
     &       'satellite        terre      mer       cote   non defini',
     &       '    total',/)
 604  FORMAT(/,'  observations TOVS de la categorie NSATEM ',/,1X,
     &       70('-'),//,4X,'indicatif',14X,'indicateur terre/mer',/,4X,
     &       'satellite        terre      mer       cote   non defini',
     &       '    total',/)
 605  FORMAT(/,'  autres observations de la categorie NSATEM ',/,1X,
     &       70('-'),//,4X,'indicatif',14X,'indicateur terre/mer',/,4X,
     &       'satellite        terre      mer       cote   non defini',
     &       '    total',/)
 606  FORMAT(7X,A3,5X,4I10,I12)
 607  FORMAT(/,15X,4I10,I12,//)

!--------------------------------------------------------------------

!  - 7 -  Ecriture du fichier d'observations final
!         ----------------------------------------

!--------------------------------------------------------------------

!  - 7.1 -  ouverture du fichier d'obs. sortie
!           ----------------------------------

      IUNIT = NULOBO
      CALL CMA_OPEN(IUNIT,'OBSARP','W',IRET)

        IF ( IRET.LT.0 ) THEN
        WRITE (NULOUT,711) IRET
 711    FORMAT(//,' Ouverture du nouveau fichier d''obs. impossi',
     &         'ble.    Code reponse : ',I13,//)
        CALL BATOR_ERREUR('CMA_OPEN       ')
      ENDIF

!--------------------------------------------------------------------

!  - 7.2 -  initialisation des articles d'informations generales
!           ----------------------------------------------------

      ILADATE = 0
      ILHEURE = 0

      CALL DATE_AND_TIME(CLADAT,CLHEUR)
      READ (CLADAT(1:8),'(I8)') ILADATE
      READ (CLHEUR(1:6),'(I6)') ILHEURE

      ZDDR1(NCD1LN)   = FLOAT(NLENCD1)
      ZDDR1(NCD1NIS)  = FLOAT(2)
      ZDDR1(NCD1TF)   = FLOAT(NREALSC)
      ZDDR1(NCD1TS)   = FLOAT(NCHARSC)
      ZDDR1(NCD1IL)   = FLOAT(NLEND1I)
      ZDDR1(NCD1LFS)  = FLOAT(NLEND1R)
      ZDDR1(NCD1LSS)  = FLOAT(NLEND1C)
      ZDDR1(NCD1NL)   = FLOAT(NLENCD2)
      ZDDR1(NCD1CT)   = FLOAT(ILHEURE)
      ZDDR1(NCD1CD)   = FLOAT(ILADATE)
      ZDDR1(NCD1OT)   = FLOAT(IHEURE)
      ZDDR1(NCD1OD)   = FLOAT(NDATE)
      ZDDR1(NCD1NS)   = FLOAT(60)
      ZDDR1(NCD1OP)   = FLOAT(359)
      ZDDR1(NCD1NPU)  = FLOAT(NRESUPD)
      ZDDR1(NCD1NUP)  = FLOAT(-1)
      ZDDR1(NCD1AD)   = FLOAT(NODEPT)
      ZDDR1(NCD1ND)   = FLOAT(2)
      ZDDR1(NCD1DR)   = FLOAT(INCD1DR)
      ZDDR1(NCD1LD)   = FLOAT(MAX0( NLENCD1 , NLENCD2 ))
      ZDDR1(NCD1MR)   = FLOAT(INCD1RM)
      ZDDR1(NCD1RM)   = FLOAT(INCD1RM)
      ZDDR1(NCD1NF)   = FLOAT(1)
      ZDDR1(NCD1SQ)   = FLOAT(1)
      ZDDR1(NCD1TM)   = FLOAT(1)
      ZDDR1(NCD1MOT)  = FLOAT(JPNOTP)
      ZDDR1(NCD1TO)   = FLOAT(INCD1TO)
      ZDDR1(NCD1NSY)  = FLOAT(INCD1NSY)
      ZDDR1(NCD1NAI)  = FLOAT(INCD1NAI)
      ZDDR1(NCD1NSA)  = FLOAT(INCD1NSA)
      ZDDR1(NCD1NDB)  = FLOAT(INCD1NDB)
      ZDDR1(NCD1NTE)  = FLOAT(INCD1NTE)
      ZDDR1(NCD1NPI)  = FLOAT(INCD1NPI)
      ZDDR1(NCD1NSM)  = FLOAT(INCD1NSM)
      ZDDR1(NCD1NT)   = FLOAT(INCD1NT)
      ZDDR1(NCD1NPA)  = FLOAT(INCD1NPA)
      ZDDR1(NCD1NSC)  = FLOAT(INCD1NSC)
      ZDDR1(NCD1NRR)  = FLOAT(INCD1NRR)
      ZDDR1(NCD1NSSM) = FLOAT(INCD1NSSM)
      ZDDR1(NCD1NAT) = FLOAT(INCD1NAT)
      ZDDR1(NCD1AL)   = FLOAT(INCD1AL)
      ZDDR1(NCD1TVA)  = FLOAT(4)
      ZDDR1(NCD1NC)   = FLOAT(NCMLET_OLD)
      ZDDR1(NCD1BLB)  = FLOAT(NCMLBO_OLD)
      ZDDR1(NCD11DL)  = NO1DVLV
      ZDDR1(NCD11DV)  = NO1DVVA
      ZDDR1(NCD11DS)  = NO1DVSLV
      ZDDR1(NCD1NBS)  = 1
      ZDDR1(NCD11BSD) = ZDDR1(NCD1OD)
      ZDDR1(NCD11BST) = ZDDR1(NCD1OT)
      ZDDR1(NCD11DLA)  = NO1DVLVA
      ZDDR1(NCD11DVA)  = NO1DVVAA
      ZDDR1(NCD11DSA)  = NO1DVSLVA
      ZDDR1(NCD1SOH) = 0.
      DO JBIT=0,5   !TOVS
        ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),JBIT)
      ENDDO
!      DO JBIT=20,25   !ATOVS
!        ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),JBIT) 
!      ENDDO
      ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),20)
      IF(LATPASS) ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),21) 
      IF(LAT1DVA) ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),22) 
      IF(LAT1DSL) ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),23) 
      IF(LAT1DUL) ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),24) 
      IF(LATBICO) ZDDR1(NCD1SOH)=IBSET(INT(ZDDR1(NCD1SOH)),25) 

      ZDDR1(NLEND1I+NLEND1R+NCD1PV1) = ICHAR('O')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV2) = ICHAR('U')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV3) = ICHAR('L')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV4) = ICHAR('B')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV5) = ICHAR('A')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV6) = ICHAR('T')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV7) = ICHAR('0')
      ZDDR1(NLEND1I+NLEND1R+NCD1PV8) = ICHAR('1')

      ZDDR2(NCD2LN)   = FLOAT(NLENCD2)
      ZDDR2(NCD2NI)   = FLOAT(2)
      ZDDR2(NCD2T1)   = FLOAT(NREALSC)
      ZDDR2(NCD2T2)   = FLOAT(NCHARSC)
      ZDDR2(NCD2IL)   = FLOAT(NLEND2I)
      ZDDR2(NCD2LFS)  = FLOAT(NLEND2R)
      ZDDR2(NCD2LSS)  = FLOAT(NLEND2C)
      ZDDR2(NCD2LND)  = FLOAT(0)
      ZDDR2(NCD2TL)   = FLOAT(7)
      ZDDR2(NCD2TY)   = FLOAT(7)
      ZDDR2(NCD2TM)   = FLOAT(7)

      IF ( INBSAT(1).NE.0 ) THEN
        ZDDR2(NCD2SAI1) = FLOAT(ITYPSAT(1))
        ZDDR2(NCD2SAT1) = FLOAT(INBSAT(1))
      ELSE
        ZDDR2(NCD2SAT1) = FLOAT(0)
      ENDIF

      IF ( INBSAT(2).NE.0 ) THEN
        ZDDR2(NCD2SAI2) = FLOAT(ITYPSAT(2))
        ZDDR2(NCD2SAT2) = FLOAT(INBSAT(2))
      ELSE
        ZDDR2(NCD2SAT2) = FLOAT(0)
      ENDIF

      IF ( INBSAT(3).NE.0 ) THEN
        ZDDR2(NCD2SAI3) = FLOAT(ITYPSAT(3))
        ZDDR2(NCD2SAT3) = FLOAT(INBSAT(3))
      ELSE
        ZDDR2(NCD2SAT3) = FLOAT(0)
      ENDIF

      IF ( INBSAT(4).NE.0 ) THEN
        ZDDR2(NCD2SAI4) = FLOAT(ITYPSAT(4))
        ZDDR2(NCD2SAT4) = FLOAT(INBSAT(4))
      ELSE
        ZDDR2(NCD2SAT4) = FLOAT(0)
      ENDIF

      IF ( INBSAT(5).NE.0 ) THEN
        ZDDR2(NCD2SAI5) = FLOAT(ITYPSAT(5))
        ZDDR2(NCD2SAT5) = FLOAT(INBSAT(5))
      ELSE
        ZDDR2(NCD2SAT5) = FLOAT(0)
      ENDIF

      IF ( INBSAT(6).NE.0 ) THEN
        ZDDR2(NCD2SAI6) = FLOAT(ITYPSAT(6))
        ZDDR2(NCD2SAT6) = FLOAT(INBSAT(6))
      ELSE
        ZDDR2(NCD2SAT6) = FLOAT(0)
      ENDIF

!--------------------------------------------------------------------

!  - 7.3 -  ecriture des articles d'informations generales
!           ----------------------------------------------

      DO J=1,NLENCD1
        ZDDRS(J) = ZDDR1(J)
      ENDDO

      DO J=1,NLENCD2
        ZDDRS(NLENCD1+J) = ZDDR2(J)
      ENDDO

      IWHAT   = 0
      ILNDDRS = NLENCD1 + NLENCD2 
      CALL CMA_WRITE(IUNIT,ZDDRS,ILNDDRS,IRET)

      IF ( IRET.NE.ILNDDRS ) THEN
        WRITE (NULOUT,731) ILNDDRS,IRET
        CALL BATOR_ERREUR('CMA_WRITE  DDRs')
      ENDIF          

 731  FORMAT(//,' Probleme lors de l''ecriture du 1er article d''inf',
     &       'ormations generales ',//,'   longueur du DDR = ',I8,/,
     &       '   mots ecrits       = ',I8,//)

!--------------------------------------------------------------------

!  - 7.4 -  ecriture des articles de donnees
!           --------------------------------

      IWHAT  = -1
      ILONAO = INCD1AL

      CALL CMA_WRITE(IUNIT,ZOBS,ILONAO,IRET)

      IF ( IRET.LT.0 ) THEN
        WRITE (NULOUT,741) 
 741    FORMAT(//,' Probleme lors de l''ecriture des articles d''ob',
     S         'servations ',//)
        CALL BATOR_ERREUR('CMA_WRITE  obs.')
      ENDIF          

!--------------------------------------------------------------------

!  - 7.5 -  fermeture du fichier d'obs. cree
!           --------------------------------

      CALL CMA_CLOSE(IUNIT,IRET)

      IF ( IRET.NE.0 ) THEN
        WRITE (NULOUT,751) IRET
 751    FORMAT(//,' Fermeture du nouveau fichier d''obs. impossi',
     S          'ble.    Code reponse : ',I13,//)
        CALL BATOR_ERREUR('CMA_CLOSE      ')
      ENDIF

!--------------------------------------------------------------------

      RETURN
      END
