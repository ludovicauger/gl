      SUBROUTINE OULAN_CAROBS(KTYPO,CDTYPM,KTYPSTA,KSYSNAV,KPHVOL,      &
     &                        KSATSB,KTYPINS,KNUACOUV,KMETINV,PLAT,     &
     &                        KNCMOCH)
!-----------------------------------------------------------------------
!  SP OULAN_CAROBS : initialisation du descripteur du message (NCMOCH)
!  ---------------   en fonction du type de message
!  Auteur        : Ph. Caille                                    11/94
!  Modifications :
!-----------------------------------------------------------------------
!  KTYPSTA :  0  station automatique
!             1  station dotee de personnel
!             2  station mixte, automatique et dotee de personnel
!             3  information manquante
!
!  KSYSNAV :  0  systeme de navigation par inertie
!             1  OMEGA
!             7  donnèe manquante
!
!  KPHVOL  :  3  niveau de vol, observation de routine
!             4  niveau de vol, observation de maximum de vent
!             5  phase ascendante
!             6  phase descendante
!             7  donnee manquante
!-----------------------------------------------------------------------

!  - 0 -  Declaration et initialisations des variables
!         --------------------------------------------

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yomcsts.h"

      CHARACTER   CDTYPM*10,CLABORT*15

      CLABORT = 'OULAN_CAROBS   '
      KNCMOCH = 0

!--------------------------------------------------------------------

!  - 1 -  Initialisation du code de message
!         ---------------------------------

         IF ( CDTYPM.EQ.'SYNOP     ' ) THEN
            IF ( KTYPSTA.EQ.0 ) THEN
               KNCMOCH = NATSCD
            ELSE IF ( KTYPSTA.EQ.1 ) THEN
               KNCMOCH = NSRSCD
            ELSE IF ( KTYPSTA.EQ.2 ) THEN
               KNCMOCH = NSRSCD
            ELSE
               KNCMOCH = NSRSCD
            ENDIF
         ELSE IF ( CDTYPM.EQ.'SHIP      ' ) THEN
            IF ( KTYPSTA.EQ.0 ) THEN
               KNCMOCH = NATSHS
            ELSE IF ( KTYPSTA.EQ.1 ) THEN
               KNCMOCH = NSHSCD
            ELSE IF ( KTYPSTA.EQ.2 ) THEN
               KNCMOCH = NSHSCD
            ELSE
               KNCMOCH = NSHSCD
            ENDIF
         ELSE IF ( CDTYPM.EQ.'SYNOR     ' ) THEN
            KNCMOCH = NSYNOR
         ELSE IF ( CDTYPM.EQ.'SPEMET    ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'AIREP     ' ) THEN
            KNCMOCH = NAIRCD
         ELSE IF ( CDTYPM.EQ.'AMDAR     ' ) THEN
            KNCMOCH = NAMDAR
         ELSE IF ( CDTYPM.EQ.'ACAR      ' ) THEN
            KNCMOCH = NACARS
         ELSE IF ( CDTYPM.EQ.'MODES     ' ) THEN
            KNCMOCH = NMDEHS
         ELSE IF ( CDTYPM.EQ.'SATOB     ' ) THEN
            KNCMOCH = NSTBCD
         ELSE IF ( CDTYPM.EQ.'SATGEO    ' ) THEN
            KNCMOCH = NSTB86
         ELSE IF ( CDTYPM.EQ.'BUOY      ' ) THEN
            KNCMOCH = NDRBCD
         ELSE IF ( CDTYPM.EQ.'BATHY     ' ) THEN
            KNCMOCH = NBATHY
         ELSE IF ( CDTYPM.EQ.'TESAC     ' ) THEN
            KNCMOCH = NTESAC
         ELSE IF ( CDTYPM.EQ.'PSEUTEMP  ' ) THEN
            KNCMOCH = NSIMTE
         ELSE IF ( CDTYPM.EQ.'TEMP      ' ) THEN
            KNCMOCH = NLDTCD
         ELSE IF ( CDTYPM.EQ.'TEMPSHIP  ' ) THEN
            KNCMOCH = NSHTCD
         ELSE IF ( CDTYPM.EQ.'TEMPDROP  ' ) THEN
            KNCMOCH = NTDROP
         ELSE IF ( CDTYPM.EQ.'TEMPMOBIL ' ) THEN
            KNCMOCH = NMBTMP
         ELSE IF ( CDTYPM.EQ.'PILOT     ' ) THEN
            KNCMOCH = NLDPCD
         ELSE IF ( CDTYPM.EQ.'PILOTSHIP ' ) THEN
            KNCMOCH = NSHPCD
         ELSE IF ( CDTYPM.EQ.'PILOTMOBIL' ) THEN
            KNCMOCH = NMBPLT
         ELSE IF ( CDTYPM.EQ.'EUROPROFIL' ) THEN
            KNCMOCH = NEWPCD
         ELSE IF ( CDTYPM.EQ.'PROFILER  ' ) THEN
            KNCMOCH = NWPPCD
         ELSE IF ( CDTYPM.EQ.'SATEM     ' ) THEN
            KNCMOCH = NSTMCD
         ELSE IF ( CDTYPM.EQ.'TOVS120   ' ) THEN
            KNCMOCH = NGTHR1
         ELSE IF ( CDTYPM.EQ.'ATOVS     ' ) THEN
            KNCMOCH = NGTHR1
         ELSE IF ( CDTYPM.EQ.'SSMI      ' ) THEN
            KNCMOCH = NSSMI
         ELSE IF ( CDTYPM.EQ.'RADIANCE  ' ) THEN
            KNCMOCH = NRARA1
         ELSE IF ( CDTYPM.EQ.'WAVEOB    ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'TRACKOB   ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'METAR     ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'TAF       ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'ERS1UWI   ' ) THEN
            KNCMOCH = NSCAT1
         ELSE IF ( CDTYPM.EQ.'CYCLONE   ' ) THEN
            KNCMOCH = NTYPHO
         ELSE IF ( CDTYPM.EQ.'TOVSHIRS  ' ) THEN
            KNCMOCH = NGTHRB
         ELSE IF ( CDTYPM.EQ.'TOVSMSU   ' ) THEN
            KNCMOCH = NGTHRB
         ELSE IF ( CDTYPM.EQ.'TOVSAMSUA ' ) THEN
            KNCMOCH = NGTHRB
         ELSE IF ( CDTYPM.EQ.'TOVSAMSUB ' ) THEN
            KNCMOCH = NGTHRB
         ELSE IF ( CDTYPM.EQ.'GPSSOL    ' ) THEN
            KNCMOCH = NPGPS + KSYSNAV *1000000
         ELSE
            KNCMOCH = NABSI
         ENDIF

!--------------------------------------------------------------------

!  - 2 -  Initialisation du type d'instrument
!         -----------------------------------

         IF ( KTYPO.EQ.NSYNOP .OR. KTYPO.EQ.NDRIBU .OR.                 &
     &        KTYPO.EQ.NTEMP  .OR. KTYPO.EQ.NPILOT      ) THEN
            KNCMOCH = KNCMOCH + KTYPSTA*1000
         ELSE IF ( KTYPO.EQ.NAIREP ) THEN
            KNCMOCH = KNCMOCH + KSYSNAV*1000 + KPHVOL*10000
         ELSE IF ( KTYPO.EQ.NSATOB ) THEN
            KNCMOCH = KNCMOCH + KSATSB*1000
         ELSE IF ( KTYPO.EQ.NSATEM ) THEN
            KNCMOCH = KNCMOCH + KTYPINS*1000
         ENDIF

!--------------------------------------------------------------------

!  - 3 -  Initialisation de la technique d'inversion
!         ------------------------------------------

         IF ( KTYPO.EQ.NSATOB ) THEN
            KNCMOCH = KNCMOCH + KMETINV*100000
         ELSE IF ( KTYPO.EQ.NSATEM ) THEN
            KNCMOCH = KNCMOCH + KNUACOUV*100000 + KMETINV*1000000
         ENDIF

!--------------------------------------------------------------------
!! andrea : comment out geographic initialization
!!          as from cycle 29 onwards
!!
!  - 4 -  Initialisation de la zone geographique
!         --------------------------------------

!!         IF ( PLAT.LE.90. .AND. PLAT.GT.20. ) THEN
!!            KNCMOCH = KNCMOCH + 10000000
!!         ELSE IF ( PLAT.LE.20. .AND. PLAT.GT.-20. ) THEN
!!            KNCMOCH = KNCMOCH + 20000000
!!         ELSE IF ( PLAT.LE.-20. .AND. PLAT.GE.-90. ) THEN
!!            KNCMOCH = KNCMOCH + 30000000
!!         ENDIF

!-----------------------------------------------------------------------

      RETURN
      END
