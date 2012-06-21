      SUBROUTINE OULAN_EXTRACT
!-----------------------------------------------------------------------
!  SP OULAN_EXTRACT : extractions successives, par types de messages
!  ----------------
!  Auteur        : Ph. Caille                                    11/94
!  Modifications :
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
      PARAMETER ( JP_MAX_MES = 45   , JP_MAX_NB_SAT = 4  )

#include "oulan_pardimo.h"
#include "oulan_yomdirs.h"
#include "oulan_yomtomv.h"
#include "oulan_yomdate.h"
#include "oulan_yomnbob.h"
#include "oulan_yomcsts.h"

      CHARACTER   CLABORT*15,CLTYPM*10,CL_CODPRO*3
      CHARACTER   CLNOEC(JP_MAX_MES)*6,CLNBSAT(JP_MAX_NB_SAT)*8
      INTEGER     IPLEIN(JP_MAX_MES),INBSATEL(JP_MAX_NB_SAT)

      CLABORT = 'OULAN_EXTRACT  '

      INBOBS        = 0
      INBSYNOP      = 0
      INBSYNOPA     = 0
      INBSHIP       = 0
      INBSYNOR      = 0
      INBRADOMEH    = 0
      INBAIREP      = 0
      INBAMDAR      = 0
      INBACAR       = 0
      INBSATOB      = 0
      INBSATGEO     = 0
      INBGEOWIND    = 0
      INBBUOY       = 0
      INBBATHY      = 0
      INBTESAC      = 0
      INBTEMP       = 0
      INBTEMPSHIP   = 0
      INBTEMPDROP   = 0
      INBTEMPMOBIL  = 0
      INBPILOT      = 0
      INBPILOTSHIP  = 0
      INBPILOTMOBIL = 0
      INBEUROPROFIL = 0
      INBPROFILER   = 0
      INBSATEM      = 0
      INBTOVS120    = 0
      INBATOVS      = 0
      INBSSMI       = 0
      INBSSMICE     = 0
      INBERS1UWI    = 0
      INBQUIKSCAT   = 0
      INBCYCLONE    = 0
      INBTHIRS      = 0
      INBTMSU       = 0
      INBTAMSUA     = 0
      INBAIRSBT     = 0

      INBWAG        = 0

      INEWACAR      = -1

      ZLATNAUS      = -50.
      ZLATSAUS      = -10.
      ZLONOAUS      = 110.
      ZLONEAUS      = 160.

      CLNOEC        = '      '
      IPLEIN        = 0
      INBSATEL      = 0

!-----------------------------------------------------------------------

!  Extractions, zone par zone
!  --------------------------

      IF ( NINIT.EQ.0 ) THEN
        OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='UNKNOWN')
        WRITE (NULOBI,*) NDATE,NRESO
        CLOSE (NULOBI)
      ENDIF

      BOUCLE_ZONE_GEO: DO JZ=1,3

        IF ( JZ.EQ.1 .AND. LZONEA ) THEN
          ZLATN = ALANZA
          ZLATS = ALASZA
          ZLONO = ALOOZA
          ZLONE = ALOEZA
        ELSE IF ( JZ.EQ.2 .AND. LZONEB ) THEN
          ZLATN = ALANZB
          ZLATS = ALASZB
          ZLONO = ALOOZB
          ZLONE = ALOEZB
        ELSE IF ( JZ.EQ.3 .AND. LZONEC ) THEN
          ZLATN = ALANZC
          ZLATS = ALASZC
          ZLONO = ALOOZC
          ZLONE = ALOEZC
        ELSE
          CYCLE BOUCLE_ZONE_GEO
        ENDIF

        IF ( ZLATN.GT.90. .OR. ZLATS.LT.-90. .OR.
     &       ZLONO.GT.ZLONE                       ) THEN
          WRITE (NULOUT,101) ZLATN,ZLONO,ZLATS,ZLONE
 101      FORMAT(//,' A T T E N T I O N :  les latitudes doivent',
     &           ' etre comprises entre -90. et +90. ',/,' -----',
     &           '------------    les longitudes doivent etre co',
     &           'mprises entre -180. et 180. ',//,' vous avez d',
     &           'emande :  latitude nord : ',F7.2,'       longi',
     &           'tude ouest : ',F7.2,/,'                      l',
     &           'atitude sud  : ',F7.2,'       longitude est   ',
     &           ': ',F7.2,//,' veuillez corriger ces valeurs er',
     &           'ronees ',//)
          STOP
        ENDIF

        ISY1 = 0
        ISY2 = 0

        IF ( LFTSYSUP ) THEN
          IF ( ZLATN.GT.ZLATNAUS ) THEN
            ISY1 = 1
            IF ( ZLATS.GT.ZLATNAUS .OR.
     &           ( ZLONE.LT.ZLONOAUS.OR.ZLONO.GT.ZLONEAUS ) ) THEN
              ISY2 = 0
            ELSE
              ISY2 = 1
            ENDIF
          ELSE IF ( ZLATN.LT.ZLATSAUS ) THEN
            ISY1 = 1
            ISY2 = 0
          ELSE
            IF ( ZLONO.LT.ZLONOAUS .OR. ZLONE.GT.ZLONEAUS ) THEN
              ISY1 = 1
              IF ( ZLONE.LT.ZLONOAUS .OR. ZLONO.GT.ZLONEAUS ) THEN
                ISY2 = 0
              ELSE
                ISY2 = 1
              ENDIF
            ELSE
              ISY1 = 0
              ISY2 = 1
            ENDIF
          ENDIF
        ELSE
          ISY1 = 1
          ISY2 = 0
        ENDIF

!  Extraction des SYNOP

          IF ( LSYNOP .AND. NBSYNOP.GT.0 ) THEN
            CLTYPM = 'SYNOP     '

            IF ( ISY1.EQ.1 ) THEN
              IF ( NINIT.EQ.0 )
     &          OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                ACCESS='APPEND',STATUS='UNKNOWN')
              IAUST = 0
              CALL EXT_SYNOP(NBSYNOP,INBSYNOP,CLTYPM,INBWAG,
     &          IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SYNOP))
              IF ( INBSYNOP.GT.0 ) INBOBS = INBOBS + INBSYNOP
              IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF
            IF ( ISY2.EQ.1 ) THEN
              IF ( NINIT.EQ.0 )
     &          OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                ACCESS='APPEND',STATUS='UNKNOWN')
              IAUST = 1
              CALL EXT_SYNOP(NBSYNOP,INBSYNOPA,CLTYPM,INBWAG,
     &          IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SYNOP))
              IF ( INBSYNOPA.GT.0 ) THEN
                INBOBS = INBOBS + INBSYNOPA
                         INBSYNOP = INBSYNOP + INBSYNOPA
              ENDIF
              IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF
          ENDIF

!  Extraction des SHIP

            IF ( LSHIP .AND. NBSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SHIP      '
               IAUST = 0
               CALL EXT_SYNOP(NBSHIP,INBSHIP,CLTYPM,INBWAG,
     &            IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SHIP))
               IF ( INBSHIP.GT.0 ) INBOBS = INBOBS + INBSHIP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMP

            IF ( LTEMP .AND. NBTEMP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMP      '
               CALL EXT_TEMP(NBTEMP,INBTEMP,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TEMP))
               IF ( INBTEMP.GT.0 ) INBOBS = INBOBS + INBTEMP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMPSHIP

            IF ( LTEMPSHIP .AND. NBTEMPSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPSHIP  '
               CALL EXT_TEMP(NBTEMPSHIP,INBTEMPSHIP,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TEMPSHIP))
               IF ( INBTEMPSHIP.GT.0 ) INBOBS = INBOBS + INBTEMPSHIP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PILOT

            IF ( LPILOT .AND. NBPILOT.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOT     '
               CALL EXT_PILOT(NBPILOT,INBPILOT,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_PILOT))
               IF ( INBPILOT.GT.0 ) INBOBS = INBOBS + INBPILOT
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des AIREP

            IF ( LAIREP .AND. NBAIREP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AIREP     '
               CALL EXT_AIREP(NBAIREP,INBAIREP,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_AIREP))
               IF ( INBAIREP.GT.0 ) INBOBS = INBOBS + INBAIREP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des AMDAR

            IF ( LAMDAR .AND. NBAMDAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AMDAR     '
               CALL EXT_AIREP(NBAMDAR,INBAMDAR,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_AMDAR))
               IF ( INBAMDAR.GT.0 ) INBOBS = INBOBS + INBAMDAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des BUOY

            IF ( LBUOY .AND. NBBUOY.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'BUOY      '
               CALL EXT_BUOY(NBBUOY,INBBUOY,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_BUOY))
               IF ( INBBUOY.GT.0 ) INBOBS = INBOBS + INBBUOY
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SATOB

            IF ( LSATOB .AND. NBSATOB.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATOB     '
               CALL EXT_SATOB(NBSATOB,INBSATOB,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SATOB))
               IF ( INBSATOB.GT.0 ) INBOBS = INBOBS + INBSATOB
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SATGEO

            IF ( LSATGEO .AND. NBSATGEO.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATGEO    '
               CALL EXT_SATGEO(NBSATGEO,INBSATGEO,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SATGEO))
               IF ( INBSATGEO.GT.0 ) INBOBS = INBOBS + INBSATGEO
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des GEOWIND

            IF ( LGEOWIND .AND. NBGEOWIND.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'GEOWIND   '
               CALL EXT_GEOWIND(NBGEOWIND,INBGEOWIND,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_GEOWIND))
               IF ( INBGEOWIND.GT.0 ) INBOBS = INBOBS + INBGEOWIND
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SATEM

            IF ( LSATEM .AND. NBSATEM.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATEM     '
               CALL EXT_SATEM(NBSATEM,INBSATEM,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SATEM))
               IF ( INBSATEM.GT.0 ) INBOBS = INBOBS + INBSATEM
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SYNOR

            IF ( LSYNOR .AND. NBSYNOR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SYNOR     '
               CALL EXT_SYNOR(NBSYNOR,INBSYNOR,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SYNOR))
               IF ( INBSYNOR.GT.0 ) INBOBS = INBOBS + INBSYNOR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des ACAR

            IF ( LACAR .AND. NBACAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'ACAR      '
               CALL EXT_ACAR(NBACAR,INBACAR,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_ACAR))
               IF ( INBACAR.GT.0 ) INBOBS = INBOBS + INBACAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMPDROP

            IF ( LTEMPDROP .AND. NBTEMPDROP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPDROP  '
               CALL EXT_TEMP(NBTEMPDROP,INBTEMPDROP,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TEMPDROP))
               IF ( INBTEMPDROP.GT.0 ) INBOBS = INBOBS + INBTEMPDROP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMPMOBIL

            IF ( LTEMPMOBIL .AND. NBTEMPMOBIL.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPMOBIL '
               CALL EXT_TEMP(NBTEMPMOBIL,INBTEMPMOBIL,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TEMPMOBIL))
               IF ( INBTEMPMOBIL.GT.0 ) INBOBS = INBOBS + INBTEMPMOBIL
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PILOTMOBIL

            IF ( LPILOTMOBIL .AND. NBPILOTMOBIL.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOTMOBIL'
               CALL EXT_PILOT(NBPILOTMOBIL,INBPILOTMOBIL,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_PILOTMOBIL))
               IF ( INBPILOTMOBIL.GT.0 ) INBOBS = INBOBS + INBPILOTMOBIL
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PILOTSHIP

            IF ( LPILOTSHIP .AND. NBPILOTSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOTSHIP '
               CALL EXT_PILOT(NBPILOTSHIP,INBPILOTSHIP,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_PILOTSHIP))
               IF ( INBPILOTSHIP.GT.0 ) INBOBS = INBOBS + INBPILOTSHIP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TOVS

            IF ( LTOVS120 .AND. NBTOVS120.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TOVS120   '
               CALL EXT_TOVS(NBTOVS120,INBTOVS120,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TOVS120))
               IF ( INBTOVS120.GT.0 ) INBOBS = INBOBS + INBTOVS120
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des ATOVS

            IF ( LATOVS .AND. NBATOVS.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'ATOVS     '
               CALL EXT_ATOVS(NBATOVS,INBATOVS,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_ATOVS))
               IF ( INBATOVS.GT.0 ) INBOBS = INBOBS + INBATOVS
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees diffusiometriques

            IF ( LERS1UWI .AND. NBERS1UWI.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'ERS1UWI   '
               CALL EXT_ERS1(NBERS1UWI,INBERS1UWI,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_ERS1UWI))
               IF ( INBERS1UWI.GT.0 ) INBOBS = INBOBS + INBERS1UWI
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees RADOMEH

            IF ( LRADOMEH .AND. NBRADOMEH.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM     = 'RADOMEH   '
               CALL EXT_RADOMEH(NBRADOMEH,INBRADOMEH,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_RADOMEH))
               IF ( INBRADOMEH.GT.0 ) INBOBS = INBOBS + INBRADOMEH
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees CYCLONE

            IF ( LCYCLONE .AND. NBCYCLONE.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'CYCLONE   '
               CALL EXT_CYCLONE(NBCYCLONE,INBCYCLONE,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_CYCLONE))
               IF ( INBCYCLONE.GT.0 ) INBOBS = INBOBS + INBCYCLONE
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees TOVSHIRS

            IF ( LTOVSHIRS .AND. NBTOVSHIRS.GT.0 ) THEN
              CLTYPM    = 'TOVSHIRS  '
              INBT      = ( ZLATN - ZLATS ) / 20 + 1
              INBTHIRSE = MIN( NBTOVSHIRS , 100000 )
              DO JHIRS=1,INBT
                IF ( INBTHIRS.GE.NBTOVSHIRS ) CYCLE
                ZLATNP  = ZLATN - (JHIRS-1)*20.
                ZLATSP  = ZLATNP - 19.999999
                IF ( ZLATNP.LE.-90. .OR. ZLATSP.GE.90. ) CYCLE
                IF ( NINIT.EQ.0 )
     &            OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                  ACCESS='APPEND',STATUS='UNKNOWN')
                CALL EXT_TOVSHIRS(INBTHIRSE,INBTHIRSP,CLTYPM,
     &            INBWAG,ZLATNP,ZLATSP,ZLONO,ZLONE,IPLEIN(N_TOVSHIRS))
                IF ( INBTHIRSP.GT.0 ) THEN
                  INBTHIRS = INBTHIRS + INBTHIRSP
                  INBOBS   = INBOBS + INBTHIRSP
                ENDIF
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              ENDDO
            ENDIF

!  Extraction des donnees TOVSMSU

            IF ( LTOVSMSU .AND. NBTOVSMSU.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM     = 'TOVSMSU   '
               CALL EXT_TOVSMSU(NBTOVSMSU,INBTMSU,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TOVSMSU))
               IF ( INBTMSU.GT.0 ) INBOBS = INBOBS + INBTMSU
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees TOVSAMSUA

            IF ( LTOVSAMSUA .AND. NBTOVSAMSUA.GT.0 ) THEN
              IF ( NINIT.EQ.0 )
     &          OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                ACCESS='APPEND',STATUS='UNKNOWN')
              CLTYPM     = 'TOVSAMSUA '
              IF ( L_TAMSUA_LANNION ) THEN
                CL_CODPRO  = '211'
                CALL EXT_TOVSAMSUA(CL_CODPRO,NBTOVSAMSUA,INBTAMSUA,
     &            CLTYPM,INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,
     &            IPLEIN(N_TOVSAMSUA))
                IF ( INBTAMSUA.GT.0 ) INBOBS = INBOBS + INBTAMSUA
              ENDIF
              IF ( L_TAMSUA_BRACK ) THEN
                CL_CODPRO  = ' 74'
                CALL EXT_TOVSAMSUA(CL_CODPRO,NBTOVSAMSUA,INBTAMSUA,
     &            CLTYPM,INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,
     &            IPLEIN(N_TOVSAMSUA))
                IF ( INBTAMSUA.GT.0 ) INBOBS = INBOBS + INBTAMSUA
              ENDIF
              IF ( L_TAMSUA_CEP ) THEN
                CL_CODPRO  = ' 98'
                CALL EXT_TOVSAMSUA(CL_CODPRO,NBTOVSAMSUA,INBTAMSUA,
     &            CLTYPM,INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,
     &            IPLEIN(N_TOVSAMSUA))
                IF ( INBTAMSUA.GT.0 ) INBOBS = INBOBS + INBTAMSUA
              ENDIF
              IF ( L_TAMSUA_EUMETSAT ) THEN
                CL_CODPRO  = '254'
                CALL EXT_TOVSAMSUA(CL_CODPRO,NBTOVSAMSUA,INBTAMSUA,
     &            CLTYPM,INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,
     &            IPLEIN(N_TOVSAMSUA))
                IF ( INBTAMSUA.GT.0 ) INBOBS = INBOBS + INBTAMSUA
              ENDIF
              IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees SSMI

            IF ( LSSMI .AND. NBSSMI.GT.0 ) THEN
              CLTYPM   = 'SSMI      '
              INBT     = ( ZLATN - ZLATS ) / 5 + 1
              INBSSMIE = MIN( NBSSMI , 50000 )
              INBSSMIP = 0
              DO JSSMI=1,INBT
                IF ( INBSSMI.GE.NBSSMI ) CYCLE
                ZLATNP = ZLATN - (JSSMI-1)*5.
                ZLATSP = ZLATNP - 4.999999
                IF ( ZLATNP.LE.-90. .OR. ZLATSP.GE.90. ) CYCLE
                IF ( NINIT.EQ.0 )
     &            OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                  ACCESS='APPEND',STATUS='UNKNOWN')
                CALL EXT_SSMI(INBSSMIE,INBSSMIP,CLTYPM,INBWAG,
     &            ZLATNP,ZLATSP,ZLONO,ZLONE,INBSATEL,IPLEIN(N_SSMI))
                IF ( INBSSMIP.GT.0 ) THEN
                  INBSSMI = INBSSMI + INBSSMIP
                  INBOBS  = INBOBS + INBSSMIP
                ENDIF
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              ENDDO
              DO J=1,JP_MAX_NB_SAT
                CLNBSAT(J) = '        '
                IF ( INBSATEL(J).NE.0 )
     &            WRITE (CLNBSAT(J),'(I8.0)') INBSATEL(J)
              ENDDO
              WRITE (NULOUT,102) CLNBSAT
 102          FORMAT(//,' extraction des donnees SSMI ',/,1X,27('-'),
     &               //,'   numeros des satellites  :',9X,'F13/246 ',
     &               '   F14/247    F15/247    autres',//,'   nombr',
     &               'es de messages extraits  : ',4(A8,3X),/)
            ENDIF

!  Extraction des donnees SSMICE

            IF ( LSSMICE.AND. NBSSMICE.GT.0 ) THEN
              CLTYPM     = 'SSMICE    '
              INBT       = ( ZLATN - ZLATS ) / 10 + 1
              INBSSMICEE = MIN( NBSSMICE , 200000 )
              INBSSMICEP = 0
              DO JSSMICE=1,INBT
                IF ( INBSSMICE.GE.NBSSMICE ) CYCLE
                ZLATNP = ZLATN - (JSSMICE-1)*10.
                ZLATSP = ZLATNP - 9.999999
                IF ( ZLATNP.LE.-90. .OR.  ZLATSP.GE. 90. ) CYCLE
                IF ( NINIT.EQ.0 )
     &            OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                  ACCESS='APPEND',STATUS='UNKNOWN')
                CALL EXT_SSMICE(INBSSMICEE,INBSSMICEP,CLTYPM,INBWAG,
     &            ZLATNP,ZLATSP,ZLONO,ZLONE,INBSATEL,IPLEIN(N_SSMICE))
                IF ( INBSSMICEP.GT.0 ) THEN
                  INBSSMICE = INBSSMICE + INBSSMICEP
                  INBOBS    = INBOBS + INBSSMICEP
                ENDIF
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              ENDDO
              DO J=1,JP_MAX_NB_SAT
                CLNBSAT(J) = '        '
                IF ( INBSATEL(J).NE.0 )
     &            WRITE (CLNBSAT(J),'(I8.0)') INBSATEL(J)
              ENDDO
              WRITE (NULOUT,103) CLNBSAT
 103          FORMAT(//,' extraction des donnees SSMICE ',/,1X,27('-'),
     &               //,'   numeros des satellites  :',9X,'F13/246   ',
     &               ' F14/247    F15/247    autres',//,'   nombres ',
     &               'de messages extraits  : ',4(A8,3X),/)
            ENDIF

!  Extraction des BATHY

            IF ( LBATHY .AND. NBBATHY.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'BATHY     '
               ILON   = 350
               CALL EXT_BATHY(ILON,NBBATHY,INBBATHY,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_BATHY))
               IF ( INBBATHY.GT.0 ) INBOBS = INBOBS + INBBATHY
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TESAC

            IF ( LTESAC .AND. NBTESAC.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TESAC     '
               ILON   = 3650
               CALL EXT_BATHY(ILON,NBTESAC,INBTESAC,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_TESAC))
               IF ( INBTESAC.GT.0 ) INBOBS = INBOBS + INBTESAC
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des EUROPROFIL

            IF ( LEUROPROFIL .AND. NBEUROPROFIL.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'EUROPROFIL'
               CALL EXT_EUROPROFIL(NBEUROPROFIL,INBEUROPROFIL,CLTYPM,
     &           INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_EUROPROFIL))
               IF ( INBEUROPROFIL.GT.0 ) INBOBS = INBOBS + INBEUROPROFIL
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PROFILER

            IF ( LPROFILER .AND. NBPROFILER.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PROFILER  '
               CALL EXT_PROFILER(NBPROFILER,INBPROFILER,CLTYPM,
     &           INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_PROFILER))
               IF ( INBPROFILER.GT.0 ) INBOBS = INBOBS + INBPROFILER
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des QUIKSCAT

            IF ( LQUIKSCAT .AND. NBQUIKSCAT.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'QUIKSCAT  '
               CALL EXT_QUIKSCAT(NBQUIKSCAT,INBQUIKSCAT,CLTYPM,
     &           INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_QUIKSCAT))
               IF ( INBQUIKSCAT.GT.0 ) INBOBS = INBOBS + INBQUIKSCAT
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des AIRSBT

            IF ( LAIRSBT .AND. NBAIRSBT.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AIRSBT    '
               CALL EXT_AIRSBT(NBAIRSBT,INBAIRSBT,CLTYPM,INBWAG,
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_AIRSBT))
               IF ( INBAIRSBT.GT.0 ) INBOBS = INBOBS + INBAIRSBT
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

      ENDDO BOUCLE_ZONE_GEO

      IF ( NINIT.EQ.0 ) CLOSE (NULOBI)

!-----------------------------------------------------------------------

!  Impressions
!  -----------

      IF ( LSYNOP      ) WRITE (CLNOEC( 1),'(I6)') INBSYNOP
      IF ( LSHIP       ) WRITE (CLNOEC( 2),'(I6)') INBSHIP
      IF ( LSYNOR      ) WRITE (CLNOEC( 3),'(I6)') INBSYNOR
      IF ( LRADOMEH    ) WRITE (CLNOEC( 4),'(I6)') INBRADOMEH
      IF ( LSYNOP.OR.LSHIP.OR.LSYNOR.OR.LRADOMEH )
     &   WRITE (CLNOEC( 5),'(I6)') INBSYNOP + INBSHIP + INBSYNOR +
     &                             INBRADOMEH
      IF ( LAIREP      ) WRITE (CLNOEC( 6),'(I6)') INBAIREP
      IF ( LAMDAR      ) WRITE (CLNOEC( 7),'(I6)') INBAMDAR
      IF ( LACAR       ) WRITE (CLNOEC( 8),'(I6)') INBACAR
      IF ( LAIREP.OR.LAMDAR.OR.LACAR )
     &   WRITE (CLNOEC( 9),'(I6)') INBAIREP + INBAMDAR + INBACAR
      IF ( LSATOB      ) WRITE (CLNOEC(10),'(I6)') INBSATOB
      IF ( LSATGEO     ) WRITE (CLNOEC(11),'(I6)') INBSATGEO
      IF ( LGEOWIND    ) WRITE (CLNOEC(41),'(I6)') INBGEOWIND
      IF ( LSATOB.OR.LSATGEO.OR.LGEOWIND )
     &   WRITE (CLNOEC(12),'(I6)') INBSATOB + INBSATGEO + INBGEOWIND
      IF ( LBUOY       ) WRITE (CLNOEC(13),'(I6)') INBBUOY
      IF ( LBATHY      ) WRITE (CLNOEC(14),'(I6)') INBBATHY
      IF ( LTESAC      ) WRITE (CLNOEC(15),'(I6)') INBTESAC
      IF ( LBUOY.OR.LBATHY.OR.LTESAC )
     &   WRITE (CLNOEC(16),'(I6)') INBBUOY + INBBATHY + INBTESAC
      IF ( LTEMP       ) WRITE (CLNOEC(17),'(I6)') INBTEMP
      IF ( LTEMPSHIP   ) WRITE (CLNOEC(18),'(I6)') INBTEMPSHIP
      IF ( LTEMPMOBIL  ) WRITE (CLNOEC(19),'(I6)') INBTEMPMOBIL
      IF ( LTEMPDROP   ) WRITE (CLNOEC(20),'(I6)') INBTEMPDROP
      IF ( LTEMP.OR.LTEMPSHIP.OR.LTEMPMOBIL.OR.LTEMPDROP )
     &   WRITE (CLNOEC(21),'(I6)') INBTEMP + INBTEMPSHIP +
     &                             INBTEMPMOBIL + INBTEMPDROP
      IF ( LPILOT      ) WRITE (CLNOEC(22),'(I6)') INBPILOT
      IF ( LPILOTSHIP  ) WRITE (CLNOEC(23),'(I6)') INBPILOTSHIP
      IF ( LPILOTMOBIL ) WRITE (CLNOEC(24),'(I6)') INBPILOTMOBIL
      IF ( LEUROPROFIL ) WRITE (CLNOEC(25),'(I6)') INBEUROPROFIL
      IF ( LPROFILER   ) WRITE (CLNOEC(26),'(I6)') INBPROFILER
      IF ( LPILOT .OR. LPILOTSHIP .OR. LPILOTMOBIL .OR. 
     &     LEUROPROFIL .OR. LPROFILER )
     &   WRITE (CLNOEC(27),'(I6)') INBPILOT+INBPILOTSHIP+INBPILOTMOBIL+
     &                             INBEUROPROFIL+INBPROFILER
      IF ( LSATEM      ) WRITE (CLNOEC(28),'(I6)') INBSATEM
      IF ( LTOVS120    ) WRITE (CLNOEC(29),'(I6)') INBTOVS120
      IF ( LATOVS      ) WRITE (CLNOEC(30),'(I6)') INBATOVS
      IF ( LSSMI       ) WRITE (CLNOEC(31),'(I6)') INBSSMI
      IF ( LSSMICE     ) WRITE (CLNOEC(32),'(I6)') INBSSMICE
      IF ( LTOVSHIRS   ) WRITE (CLNOEC(33),'(I6)') INBTHIRS
      IF ( LTOVSMSU    ) WRITE (CLNOEC(34),'(I6)') INBTMSU
      IF ( LTOVSAMSUA  ) WRITE (CLNOEC(35),'(I6)') INBTAMSUA
      IF ( LSATEM.OR.LTOVS120.OR.LATOVS.OR.LSSMI.OR.LSSMICE.OR.
     &     LTOVSHIRS.OR.LTOVSMSU.OR.LTOVSAMSUA ) 
     &   WRITE (CLNOEC(36),'(I6)') INBSATEM + INBTOVS120 + INBATOVS +
     &   INBSSMI + INBSSMICE + INBTHIRS + INBTMSU  + INBTAMSUA
      IF ( LCYCLONE ) THEN
        WRITE (CLNOEC(37),'(I6)') INBCYCLONE
        CLNOEC(38) = CLNOEC(37)
      ENDIF
      IF ( LERS1UWI ) WRITE (CLNOEC(39),'(I6)') INBERS1UWI
      IF ( LQUIKSCAT ) WRITE (CLNOEC(40),'(I6)') INBQUIKSCAT
      IF ( LERS1UWI .OR. LQUIKSCAT ) 
     &  WRITE (CLNOEC(42),'(I6)') INBERS1UWI + INBQUIKSCAT
      IF ( LAIRSBT ) WRITE (CLNOEC(43),'(I6)') INBAIRSBT
      IF ( INBOBS.GE.0 ) WRITE (CLNOEC(44),'(I6)') INBOBS

      WRITE (NULOUT,302)
      DO J=1,JP_MAX_MES
        IF ( IPLEIN(J).NE.0 ) WRITE (NULOUT,303) IPLEIN(J),CDTPMBDM(J)
      ENDDO
      WRITE (NULOUT,302)
      WRITE (NULOUT,301) (CLNOEC(J),J=1,11),CLNOEC(41),
     &                   (CLNOEC(J),J=12,40),(CLNOEC(J),J=42,44)

!-----------------------------------------------------------------------

!  Formats
!  -------

 300  CONTINUE

 301  FORMAT(/,5X,'Nombres de messages extraits',48X,'total cat.',//,
     &  ' SYNOP      : ',A6,'  SHIP',7X,': ',A6,'  SYNOR      : ',A6,
     &  '  RADOMEH    : ',A6,3X,A6,/,' AIREP      : ',A6,'  AMDAR   ',
     &  '   : ',A6,'  ACAR       : ',A6,24X,A6,/,' SATOB      : ',A6,
     &  '  SATGEO     : ',A6,'  GEOWIND    : ',A6,
     &  24X,A6,/,' BUOY',7X,': ',A6,'  BATHY      : ',A6,'  TESAC   ',
     &  '   : ',A6,24X,A6,/,' TEMP       : ',A6,'  TEMPSHIP   : ',A6,
     &  '  TEMPMOBIL  : ',A6,'  TEMPDROP   : ',A6,3X,A6,/,' PILOT    ',
     &  '  : ',A6,'  PILOTSHIP  : ',A6,'  PILOTMOBIL : ',A6,/,' EUROP',
     &  'ROFIL : ',A6,'  PROFILER   : ',A6,45X,A6,/,' SATEM      : ',
     &  A6,'  TOVS120    : ',A6,'  ATOVS      : ',A6,/,' SSMI',7X,': ',
     &  A6,'  SSMICE     : ',A6,/,' TOVSHIRS   : ',A6,'  TOVSMSU    : '
     &  ,A6,'  TOVSAMSUA  : ',A6,24X,A6,/,' CYCLONE    : ',A6,67X,A6,/,
     &  ' ERS1UWI    : ',A6,'  QUIKSCAT   : ',A6,45X,A6,/,' AIRSBT    ',
     &  ' : ',A6,//,' nombre total d''observations transferees : ',A6,/)
 302  FORMAT(/)
 303  FORMAT(' ATTENTION : le nombre de messages demandes (',I6,') ',
     &       'est atteint pour le type ',A10)

!-----------------------------------------------------------------------

      RETURN
      END
