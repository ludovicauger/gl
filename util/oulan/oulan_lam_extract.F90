       SUBROUTINE OULAN_LAM_EXTRACT  !(file1,file2)
!-----------------------------------------------------------------------
!  SP OULAN_EXTRACT : extractions successives, par types de messages
!  ----------------
!  Auteur        : Ph. Caille                                    11/94
!  Modifications : R.  Randriamampianina                         02/02
!                                        Use of local ATOVS
!                  S.de Haan Mode-S EHS                          01/17
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
      PARAMETER ( JP_MAX_MES = 41 )

#include "oulan_pardimo.h"
#include "oulan_yomdirs.h"
#include "oulan_yomtomv.h"
#include "oulan_yomdate.h"
#include "oulan_yomnbob.h"
#include "oulan_yomcsts.h"

      CHARACTER   CLABORT*15,CLTYPM*10
      CHARACTER   CLNOEC(JP_MAX_MES)*6,CLMES(JP_MAX_MES)*12
      INTEGER     IPLEIN(JP_MAX_MES)

      logical lfile1,lfile2

      CLABORT = 'OULAN_LAM_EXTRACT  '


      INBOBS        = 0
      INBSYNOP      = 0
      INBSYNOPA     = 0
      INBSHIP       = 0
      INBSYNOR      = 0
      INBAIREP      = 0
      INBAMDAR      = 0
      INBACAR       = 0
      INBMODES      = 0
      INBSATOB      = 0
      INBSATGEO     = 0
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
      INBERS1UWI    = 0
      IINBERS1      = 0
      INBCYCLONE    = 0
      INBTOVSHIRS   = 0
      INBTOVSMSU    = 0
      INBTOVSAMSUA  = 0
      INBGPSSOL     = 0

      INBWAG        = 0

      INEWACAR      = -1

      ZLATNAUS      = -50.
      ZLATSAUS      = -10.
      ZLONOAUS      = 110.
      ZLONEAUS      = 160.

      DO J=1,JP_MAX_MES
        CLNOEC(J) = '      '
        IPLEIN(J) = 0
      ENDDO

      CLMES( 1) = ' SYNOP      '
      CLMES( 2) = ' SYNOP aust.'
      CLMES( 3) = ' SHIP       '
      CLMES( 4) = ' TEMP       '
      CLMES( 5) = ' TEMPSHIP   '
      CLMES( 6) = ' PILOT      '
      CLMES( 7) = ' AIREP      '
      CLMES( 8) = ' AMDAR      '
      CLMES( 9) = ' BUOY       '
      CLMES(10) = ' SATOB      '
      CLMES(11) = ' SATEM      '
      CLMES(12) = ' BATHY      '
      CLMES(13) = ' TESAC      '
      CLMES(14) = ' SYNOR      '
      CLMES(15) = ' ACAR       '
      CLMES(16) = ' TEMPDROP   '
      CLMES(17) = ' TEMPMOBIL  '
      CLMES(18) = ' PILOTMOBIL '
      CLMES(19) = ' PILOTSHIP  '
      CLMES(20) = ' EUROPROFIL '
      CLMES(21) = ' TOVS120    '
      CLMES(22) = ' ATOVS      '
      CLMES(23) = ' SATGEO     '
      CLMES(24) = ' ERS1UWI    '
      CLMES(25) = ' PROFILER   '
      CLMES(26) = ' SSMI       '
      CLMES(27) = ' CYCLONE    '
      CLMES(28) = ' TOVSHIRS   '
      CLMES(29) = ' TOVSMSU    '
      CLMES(30) = ' TOVSAMSUA  '
      CLMES(31) = ' TOVSAMSUB  '

!-----------------------------------------------------------------------

!  Extractions, zone par zone
!  --------------------------

 100  CONTINUE

      IF ( NINIT.EQ.0 ) THEN
        OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='UNKNOWN')
        WRITE (NULOBI,*) NDATE,NRESO
        CLOSE (NULOBI)
      ENDIF

      DO 102 JZ=1,3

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
          GOTO 102
        ENDIF

        IF ( ZLATN.GT.90. .OR. ZLATS.LT.-90. .OR.                       &
     &       ZLONO.GT.ZLONE                       ) THEN
          WRITE (NULOUT,101) ZLATN,ZLONO,ZLATS,ZLONE
 101      FORMAT(//,' A T T E N T I O N :  zone latitudes must be',     &
     &           ' between   -90. and  +90.',/,' -----',                &
     &           '------------    zone longitudes must be between',     &
     &           ' -180. and +180. ',//,' You have selected: ',         &
     &           'latitude north : ',F7.2,'    longi',                  &
     &           'tude west : ',F7.2,/,'                    ',          &
     &           'latitude south : ',F7.2,'    longitude east ',        &
     &           ': ',F7.2,//,' Please correct these erroneous  ',      &
     &           'values',//)
          STOP
        ENDIF

        ISY1 = 0
        ISY2 = 0

        IF ( LFTSYSUP ) THEN
          IF ( ZLATN.GT.ZLATNAUS ) THEN
            ISY1 = 1
            IF ( ZLATS.GT.ZLATNAUS .OR.                                 &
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
              IF ( NINIT.EQ.0 )                                         &
     &          OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',            &
     &                POSITION='APPEND',STATUS='UNKNOWN')
              IAUST = 0
              lfile1=.FALSE.
              INQUIRE(FILE='synop',EXIST=lfile1)
              if (lfile1) then
                CALL EXT_LAM_SYNOP(NBSYNOP,INBSYNOP,CLTYPM,INBWAG,      &
     &             IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(1),'synop')
                IF ( INBSYNOP.GT.0 ) INBOBS = INBOBS + INBSYNOP
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('SYNOP','synop')
              end if
          ENDIF

!  Extraction des GPSSOL
          IF ( LGPSSOL .AND. NBGPSSOL.GT.0 ) THEN
            CLTYPM = 'GPSSOL    '
              IF ( NINIT.EQ.0 )                                         &
     &          OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',            &
     &                POSITION='APPEND',STATUS='UNKNOWN')
              IAUST = 0
              lfile1=.FALSE.
              INQUIRE(FILE='gpsso',EXIST=lfile1)
              if (lfile1) then
                CALL EXT_LAM_GPSSOL(NBGPSSOL,INBGPSSOL,CLTYPM,INBWAG,   &
     &             ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(1))
                IF ( INBGPSSOL.GT.0 ) INBOBS = INBOBS + INBGPSSOL
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('GPSSOL','gpsso')
              end if
          ENDIF


!  Extraction des SHIP

              IF ( LSHIP .AND. NBSHIP.GT.0 ) THEN
                 IF ( NINIT.EQ.0 )                                      &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
                CLTYPM = 'SHIP      '
                IAUST = 0
             INQUIRE(FILE='ship',EXIST=lfile1)
             if (lfile1) then
               CALL EXT_LAM_SYNOP(NBSHIP,INBSHIP,CLTYPM,INBWAG,         &
     &            IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(1),'ship')
                IF ( INBSHIP.GT.0 ) INBOBS = INBOBS + INBSHIP
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
             else
                CALL OULANNOBUFR('SHIP','ship')
             end if

             ENDIF

!  Extraction des BUOY

          IF ( LBUOY .AND. NBBUOY .GT.0 ) THEN
            CLTYPM = 'BUOY      '
              IF ( NINIT.EQ.0 )                                         &
     &          OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',            &
     &                POSITION='APPEND',STATUS='UNKNOWN')
              IAUST = 0
              lfile1=.FALSE.
              INQUIRE(FILE='buoy',EXIST=lfile1)
              if (lfile1) then
                CALL EXT_LAM_BUOY(NBBUOY,INBBUOY,CLTYPM,INBWAG,         &
     &             IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(1),'buoy')
                IF ( INBBUOY.GT.0 ) INBOBS = INBOBS + INBBUOY
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('BUOY','buoy')
              end if
          ENDIF

!  Extraction des TEMP

           IF ( LTEMP .AND. NBTEMP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMP      '
               lfile2=.FALSE.
              INQUIRE(FILE='temp',EXIST=lfile2)
              if (lfile2) then
                CALL EXT_LAM_TEMP(NBTEMP,INBTEMP,CLTYPM,INBWAG,         &
     &               ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(4),'temp')
                IF ( INBTEMP.GT.0 ) INBOBS = INBOBS + INBTEMP
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('TEMP','temp')
              end if
           ENDIF

!  Extraction des TEMPDROP

           IF ( LTEMPDROP .AND. NBTEMPDROP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPDROP  '
               lfile2=.FALSE.
              INQUIRE(FILE='tempd',EXIST=lfile2)
              if (lfile2) then
                CALL EXT_LAM_TEMP(NBTEMPDROP,INBTEMPDROP,CLTYPM,INBWAG, &
     &               ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(4),'tempd')
                IF ( INBTEMPDROP.GT.0 ) INBOBS = INBOBS + INBTEMPDROP
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('TEMPDROP','tempd')
              end if
           ENDIF


!  Extraction des TEMPSHIP

           IF ( LTEMPSHIP .AND. NBTEMPSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPSHIP  '
               lfile2=.FALSE.
              INQUIRE(FILE='temps',EXIST=lfile2)
              if (lfile2) then
                WRITE(*,*) 'Calling tempship'
                CALL EXT_LAM_TEMP(NBTEMPSHIP,INBTEMPSHIP,CLTYPM,INBWAG, &
     &               ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(4),'temps')
                IF ( INBTEMPSHIP.GT.0 ) INBOBS = INBOBS + INBTEMPSHIP
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('TEMPSHIP','temps')
              end if
           ENDIF

!  Extraction des PILOT

           IF ( LPILOT .AND. NBPILOT.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOT      '
               lfile2=.FALSE.
              INQUIRE(FILE='pilo',EXIST=lfile2)
              if (lfile2) then
                CALL EXT_LAM_PILOT(NBPILOT,INBPILOT,CLTYPM,INBWAG,      &
     &               ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(4),'pilo')
                IF ( INBPILOT.GT.0 ) INBOBS = INBOBS + INBPILOT
                IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('PILOT','pilo')
              end if
           ENDIF

!  Extraction des EUROPROFIL
!  -------------------------

            IF ( LEUROPROFIL .AND. NBEUROPROFIL.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'EUROPROFIL'
               lfile2=.FALSE.
              INQUIRE(FILE='europ',EXIST=lfile2)
              if (lfile2) then
               CALL EXT_LAM_EUROPROFIL(NBEUROPROFIL,INBEUROPROFIL,      &
     &              CLTYPM,INBWAG,ZLATN,ZLATS,ZLONO,ZLONE,              &
     &              IPLEIN(N_EUROPROFIL),'europ')
               IF ( INBEUROPROFIL.GT.0 ) INBOBS = INBOBS + INBEUROPROFIL
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('EUROPROFILER','europ')
              end if
            ENDIF


!  Extraction of AMDAR

            IF ( LAMDAR .AND. NBAMDAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AMDAR     '
              lfile2=.FALSE.
              INQUIRE(FILE='amdar',EXIST=lfile2)
              if (lfile2) then
               CALL EXT_LAM_AIREP(NBAMDAR,INBAMDAR,CLTYPM,INBWAG,       &
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(8),'amdar')
               IF ( INBAMDAR.GT.0 ) INBOBS = INBOBS + INBAMDAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('AMDAR','amdar')
              end if
           ENDIF

!  Extraction of WIGOS E-AMDAR

            IF ( LAMDAR .AND. NBAMDAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AMDAR     '
              lfile2=.FALSE.
              INQUIRE(FILE='eamda',EXIST=lfile2)
              if (lfile2) then
               CALL EXT_LAM_AIREP(NBAMDAR,INBAMDAR,CLTYPM,INBWAG,       &
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(8),'eamda')
               IF ( INBAMDAR.GT.0 ) INBOBS = INBOBS + INBAMDAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('EAMDAR','eamda')
              end if
           ENDIF

!  Extraction of MODE-S EHS    
           write(0,*) 'sdh ',LMODES,NBMODES
           IF ( LMODES .AND. NBMODES.GT.0 ) THEN
               IF ( NINIT.EQ.0 ) &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED', &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'MODES     '
              lfile2=.FALSE.
              INQUIRE(FILE='modes',EXIST=lfile2)
              if (lfile2) then
               CALL EXT_LAM_AIREP(NBMODES,INBMODES,CLTYPM,INBWAG,       &
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(8),'modes')
               IF ( INBMODES.GT.0 ) INBOBS = INBOBS + INBMODES
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('MODES','modes')
              end if
           ENDIF

!  Extraction des AIREP

            IF ( LAIREP .AND. NBAIREP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AIREP     '
              lfile2=.FALSE.
              INQUIRE(FILE='airep',EXIST=lfile2)
              if (lfile2) then
               CALL EXT_LAM_AIREP(NBAIREP,INBAIREP,CLTYPM,INBWAG,       &
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(8),'airep')
               IF ( INBAIREP.GT.0 ) INBOBS = INBOBS + INBAIREP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('AIREP','airep')
              end if
           ENDIF

!  Extraction des ACAR

            IF ( LACAR .AND. NBACAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'ACAR      '
              lfile2=.FALSE.
              INQUIRE(FILE='acars',EXIST=lfile2)
              if (lfile2) then
               CALL EXT_LAM_AIREP(NBACAR ,INBACAR ,CLTYPM,INBWAG,       &
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(8),'acars')
               IF ( NBACAR.GT.0 ) INBOBS = INBOBS + INBACAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
              else
                CALL OULANNOBUFR('ACAR','acars')
              end if
           ENDIF


!  Extraction des SATOB
!  --------------------
            IF ( LSATOB .AND. NBSATOB.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATOB     '
               CALL EXT_SATOB(NBSATOB,INBSATOB,CLTYPM,INBWAG,           &
     &           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_SATOB))
               IF ( INBSATOB.GT.0 ) INBOBS = INBOBS + INBSATOB
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des GEOWIND
!  ----------------------

            IF ( LGEOWIND .AND. NBGEOWIND.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
                 CLTYPM = 'GEOWIND   '

! recherche de Meteosat-8 (alias MSG)
                 CALL EXT_GEOWIND(NBGEOWIND,INBGEOWIND,CLTYPM,INBWAG,   &
     &             ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(N_GEOWIND))
                 IF ( INBGEOWIND.GT.0 ) INBOBS = INBOBS + INBGEOWIND
                 IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees TOVSAMSUA

            IF ( LTOVSAMSUA .AND. NBTOVSAMSUA.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM     = 'TOVSAMSUA '
               IINBTAMSUA = (NBTOVSAMSUA-1)/30 + 1
               INBTAMSUA  = NBTOVSAMSUA
               CALL EXT_LAM_TOVSAMSUA(IINBTAMSUA,INBTAMSUA,CLTYPM,INBWAG,&
     &                           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(30))
               IF ( INBTAMSUA.GT.0 ) INBOBS = INBOBS + INBTAMSUA
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees TOVSAMSUB

            IF ( LTOVSAMSUB .AND. NBTOVSAMSUB.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM     = 'TOVSAMSUB '
               IINBTAMSUB = (NBTOVSAMSUB-1)/90 + 1
               INBTAMSUB  = NBTOVSAMSUB
               CALL EXT_LAM_TOVSAMSUB(IINBTAMSUB,INBTAMSUB,CLTYPM,INBWAG,&
     &                           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(31))
               IF ( INBTAMSUB.GT.0 ) INBOBS = INBOBS + INBTAMSUB
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees TOVSHIRS

            IF ( LTOVSHIRS .AND. NBTOVSHIRS.GT.0 ) THEN
               IF ( NINIT.EQ.0 )                                        &
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',           &
     &                 POSITION='APPEND',STATUS='UNKNOWN')
               CLTYPM     = 'TOVSHIRS  '
               IINBTHIRS  = (NBTOVSHIRS-1)/56 + 1
               INBTHIRS   = NBTOVSHIRS
               CALL EXT_LAM_TOVSHIRS(IINBTHIRS,INBTHIRS,CLTYPM,INBWAG,  &
     &                           ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(28))
               IF ( INBTHIRS.GT.0 ) INBOBS = INBOBS + INBTHIRS
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

 102     CONTINUE

      IF ( NINIT.EQ.0 ) CLOSE (NULOBI)

!-----------------------------------------------------------------------

!  Impressions
!  -----------

 200  CONTINUE

      IF ( LSYNOP      ) WRITE (CLNOEC( 1),'(I6)') INBSYNOP
      IF ( LSHIP       ) WRITE (CLNOEC( 2),'(I6)') INBSHIP
      IF ( LSYNOR      ) WRITE (CLNOEC( 3),'(I6)') INBSYNOR
      IF ( LSYNOP.OR.LSHIP.OR.LSYNOR )                                  &
     &   WRITE (CLNOEC( 4),'(I6)') INBSYNOP + INBSHIP + INBSYNOR
      IF ( LAIREP      ) WRITE (CLNOEC( 5),'(I6)') INBAIREP
      IF ( LAMDAR      ) WRITE (CLNOEC( 6),'(I6)') INBAMDAR
      IF ( LACAR       ) WRITE (CLNOEC( 7),'(I6)') INBACAR
      IF ( LAIREP.OR.LAMDAR.OR.LACAR )                                  &
     &   WRITE (CLNOEC( 8),'(I6)') INBAIREP + INBAMDAR + INBACAR
      IF ( LSATOB      ) WRITE (CLNOEC( 9),'(I6)') INBSATOB
      IF ( LSATGEO     ) WRITE (CLNOEC(10),'(I6)') INBSATGEO
      IF ( LGEOWIND    ) WRITE (CLNOEC(11),'(I6)') INBGEOWIND
      IF ( LSATOB.OR.LSATGEO.OR.LGEOWIND )                              &
     &   WRITE (CLNOEC(12),'(I6)') INBSATOB + INBSATGEO + INBGEOWIND
      IF ( LBUOY       ) WRITE (CLNOEC(13),'(I6)') INBBUOY
      IF ( LBATHY      ) WRITE (CLNOEC(14),'(I6)') INBBATHY
      IF ( LTESAC      ) WRITE (CLNOEC(15),'(I6)') INBTESAC
      IF ( LBUOY.OR.LBATHY.OR.LTESAC )                                  &
     &   WRITE (CLNOEC(16),'(I6)') INBBUOY + INBBATHY + INBTESAC
      IF ( LTEMP       ) WRITE (CLNOEC(17),'(I6)') INBTEMP
      IF ( LTEMPSHIP   ) WRITE (CLNOEC(18),'(I6)') INBTEMPSHIP
      IF ( LTEMPMOBIL  ) WRITE (CLNOEC(19),'(I6)') INBTEMPMOBIL
      IF ( LTEMPDROP   ) WRITE (CLNOEC(20),'(I6)') INBTEMPDROP
      IF ( LTEMP.OR.LTEMPSHIP.OR.LTEMPMOBIL.OR.LTEMPDROP )              &
     &   WRITE (CLNOEC(21),'(I6)') INBTEMP + INBTEMPSHIP +              &
     &                             INBTEMPMOBIL + INBTEMPDROP
      IF ( LPILOT      ) WRITE (CLNOEC(22),'(I6)') INBPILOT
      IF ( LPILOTSHIP  ) WRITE (CLNOEC(23),'(I6)') INBPILOTSHIP
      IF ( LPILOTMOBIL ) WRITE (CLNOEC(24),'(I6)') INBPILOTMOBIL
      IF ( LEUROPROFIL ) WRITE (CLNOEC(25),'(I6)') INBEUROPROFIL
      IF ( LPROFILER   ) WRITE (CLNOEC(26),'(I6)') INBPROFILER
      IF ( LPILOT .OR. LPILOTSHIP .OR. LPILOTMOBIL .OR.                 &
     &     LEUROPROFIL .OR. LPROFILER )                                 &
     &   WRITE (CLNOEC(27),'(I6)') INBPILOT+INBPILOTSHIP+INBPILOTMOBIL+ &
     &                             INBEUROPROFIL+INBPROFILER
      IF ( LSATEM      ) WRITE (CLNOEC(28),'(I6)') INBSATEM
      IF ( LTOVS120    ) WRITE (CLNOEC(29),'(I6)') INBTOVS120
      IF ( LATOVS      ) WRITE (CLNOEC(30),'(I6)') INBATOVS
      IF ( LSSMI       ) WRITE (CLNOEC(31),'(I6)') INBSSMI
      IF ( LTOVSHIRS   ) WRITE (CLNOEC(32),'(I6)') INBTHIRS
      IF ( LTOVSMSU    ) WRITE (CLNOEC(33),'(I6)') INBTMSU
      IF ( LTOVSAMSUA  ) WRITE (CLNOEC(34),'(I6)') INBTAMSUA
      IF ( LTOVSAMSUB  ) WRITE (CLNOEC(35),'(I6)') INBTAMSUB
      IF ( LSATEM.OR.LTOVS120.OR.LATOVS.OR.LSSMI.OR.LTOVSHIRS.OR.       &
     &     LTOVSMSU.OR.LTOVSAMSUA ) WRITE (CLNOEC(36),'(I6)')           &
     &   INBSATEM + INBTOVS120 + INBATOVS + INBSSMI + INBTHIRS +        &
     &   INBTMSU  + INBAMSUA
      IF ( LCYCLONE ) THEN
        WRITE (CLNOEC(37),'(I6)') INBCYCLONE
        CLNOEC(38) = CLNOEC(37)
      ENDIF
      IF ( LERS1UWI) THEN
        WRITE (CLNOEC(39),'(I6)') INBERS1UWI
        CLNOEC(40) = CLNOEC(39)
      ENDIF
      IF ( INBOBS.GE.0 ) WRITE (CLNOEC(41),'(I6)') INBOBS

      WRITE (NULOUT,302)
      DO J=1,31
         IF ( IPLEIN(J).NE.0 ) WRITE (NULOUT,303) IPLEIN(J),CLMES(J)
      ENDDO
      WRITE (NULOUT,302)
      WRITE (NULOUT,301) (CLNOEC(J),J=1,41)

!-----------------------------------------------------------------------

!  Formats
!  -------

 300  CONTINUE

 301  FORMAT(/,5X,'Number of messages extracted',48X,'total cat.',//,   &
     &  ' SYNOP      : ',A6,'  SHIP',8X,': ',A6,'  SYNOR      : ',A6,   &
     &  24X,A6,/,' AIREP      : ',A6,'  AMDAR       : ',A6,'  ACAR   ', &
     &  '    : ',A6,24X,A6,/,' SATOB      : ',A6,'  SATGEO      : ',A6, &
     &  '  GEOWIND    : ',A6,24X,A6/,' BUOY',7X,': ',A6,                &
     &'  BATHY       : ',A6,'  TESAC   ',                               &
     &  '   : ',A6,24X,A6,/,' TEMP       : ',A6,'  TEMPSHIP    : ',A6,  &
     &  '  TEMPMOBIL  : ',A6,'  TEMPDROP   : ',A6,3X,A6,/,' PILOT    ', &
     &  '  : ',A6,'  PILOTSHIP   : ',A6,'  PILOTMOBIL : ',A6,/,' EUROP',&
     &  'ROFIL : ',A6,'  PROFILER    : ',A6,45X,A6,/,' SATEM      : ',  &
     &  A6,'  TOVS120     : ',A6,'  ATOVS      : ',A6,' SSMI',8X,': ',  &
     &  A6,/,' TOVSHIRS   : ',A6,'  TOVSMSU     : ',A6,'  TOVSAMSUA  : '&
     &  ,A6,'  TOVSAMSUB  : '                                           &
     &  ,A6,4X,A6,/,' CYCLONE    : ',A6,67X,A6,/,' ERS1UWI    : ',A6,   &
     &  67X,A6,//,' Total number of observations written : ',A6,/)
 302  FORMAT(/)
 303  FORMAT(' ATTENTION : the number of messages requested (',I6,') ', &
     &       'has been reached for type',A12)

!-----------------------------------------------------------------------

      RETURN
      END

!-----------------------------------------------------------------------


      SUBROUTINE OULANNOBUFR(CSOBS,CSFILE)

      CHARACTER(LEN=*) CSOBS,CSFILE

      WRITE(6,*) ' '
      WRITE(6,*) '-----  WARNING! -----'
      WRITE(6,*) 'NO BUFR FILE ', trim(CSFILE)
      WRITE(6,*) 'OBSERVATIONS: ', trim(CSOBS)
      WRITE(6,*) ' '

      END

