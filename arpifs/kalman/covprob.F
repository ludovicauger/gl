      SUBROUTINE COVPROB(KNPAC)

!**** *COVPROB*  - Prepare the observations for the analysis

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVPROB(KNPAC:output)

!     Explicit arguments :
!     --------------------
!      output :
!        KNPAC number of packets to process

!     Implicit arguments :
!     --------------------
!        input : observation file
!        output : standard observation arrays in YOMOBA

!     Method.
!     -------
!       the namelist must contain LCANARI=.T.(NAMCT0),
!         LAEOBS=.T.,LAERFO=.F.(NACTEX),
!         LADxxy=.F.(NACTDO) to select obs types(xx=TP and PL true),
!         LAVISO=.T.(NAIMPO) to see the read obs.
!      Use is made of standard CANARI routines, usually called by CAN1.
!      1.1 call CANALI to set up Canari namelists
!      1.2 simulate CAQARI without SUALLT,SUINIF,STEPO,CAGPCI
!         = call CASINO and CARTOI to set up obs parameters
!      1.3 call CAMELO to fill YOMOBA, optionally print some obs.
!      Remark : to build a reduced obs file, run the analysis
!               with configuration NANALY=3 (call to COVSMOB)
!               the selection of useful obs is in COVSELO
!      2. Mark useless obs wagons (user-defined) with NCMFLG=999
!      3. count active/inactive obs and paquets of size NOBPAC(YOMCVA).

!     Externals.
!     ----------
!        CANALI,CASINO,CARTOI,CAMELO,CAVISO

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-11-25 Francois Bouttier
!        Modified : 95-09-20 Heikki Jarvinen (New CMA- file format)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULUSR5
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMCVA   , ONLY : NOBPAC
      USE YOMKAL   , ONLY : NANALY   ,LVERBAN
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMCMA   , ONLY : LECFIO
      USE QAIMPO   , ONLY : LAVISO   ,NBSYVO   ,NBAIVO   ,NBSBVO   ,
     &            NBDRVO   ,NBTPVO   ,NBPLVO   ,NBSTVO   ,NINDVO   ,
     &            NBCLVO
      USE YOMANCS  , ONLY : RADIANS  ,RDEGREES
      USE YOMCOCTP , ONLY : NTEMP
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMOCH   ,
     &            NCMNLV   ,NCMLAT   ,NCMLON   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMVAR

      IMPLICIT LOGICAL(L)


      INTEGER KNPAC
#include "fcobs.h"

!*    1. Initializations
!        ---------------

      WRITE(NULOUT,*) ' *** INITIALIZATION OF THE OBS ARRAYS ***'

!*        1.1.   Canari setups - emulate CAQARI without SUALLT

      WRITE(NULOUT,*) '  1. Various Canari setups'
      IULOUT=NULOUT
      IF(.NOT.LVERBAN) NULOUT=NULUSR5
      CALL CANALI
      RDEGREES=180./RPI
      RADIANS=1./RDEGREES
      ZRADDEG=180./RPI
      CALL CASINO
      CALL CARTOI
      IF(.NOT.LVERBAN) NULOUT=IULOUT

!*        1.2    Read the obs files into YOMOBA (ROBSAR and Co)

      WRITE(NULOUT,*) '  2. Reading the obs files'
      IF(.NOT.LVERBAN) NULOUT=NULUSR5
      CALL CAMELO
      IF(.NOT.LVERBAN) NULOUT=IULOUT
      IF(.NOT.LVERBAN) REWIND(NULUSR5)

!         1.3    Check the obs

      IF (LAVISO) THEN
        WRITE(NULOUT,*) '  3. Checking a few obs'
        CALL CAVISO(NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,
     &              NBPLVO,NBSTVO,NINDVO,NBCLVO)
!cc        call prtobs(0,0,0,0,0,99999999,0) to see all pilots
      ENDIF
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '  Reading obs flag state LECFIO=',LECFIO
      WRITE(NULOUT,*) '  The obs presented to EKF analysis comprise'
      WRITE(NULOUT,*) '  the following data (in TEMP zone):'
      WRITE(NULOUT,*) ' TEMP : MPROTP=',MPROTP(NTEMP),
     &     ' MNBOTP=',MNBOTP(NTEMP)
!       count the selected trains and wagons
      ITP=0
      ITPSH=0
      IPL=0
      IPLSH=0
      IOTHER=0
      INWAG=0
      IF (MNBOTP(NTEMP).GT.0) THEN
        DO JJ=1,MNBOTP(NTEMP)
          IAD=MOBPNT(MPROTP(NTEMP)+JJ)
          IOTP=INTREA(ROBSAR(IAD+NCMOTP))
          ICMOCH = INTREA(ROBSAR(IAD+NCMOCH))
          ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)
          IITY   = ICDTYP
          IF((IOTP.EQ.5).AND.(IITY.EQ.35)) THEN
            ITP=ITP+1
          ELSEIF((IOTP.EQ.5).AND.(IITY.EQ.36)) THEN
            ITPSH=ITPSH+1
          ELSEIF((IOTP.EQ.6).AND.(IITY.EQ.35)) THEN
            IPL=IPL+1
          ELSEIF((IOTP.EQ.6).AND.(IITY.EQ.36)) THEN
            IPLSH=IPLSH+1
          ELSE
            IOTHER=IOTHER+1
          ENDIF
          INWAG=INWAG+INTREA(ROBSAR(IAD+NCMNLV))
        ENDDO
      ENDIF
      WRITE(NULOUT,*) ' * NUMBER OF TRAINS=',
     &                ITP+ITPSH+IPL+IPLSH+IOTHER,' with'
      WRITE(NULOUT,*) ITP,' TEMP,  ',ITPSH,' TEMP-SHIP,  ',
     &                IPL,' PILOT,  ',IPLSH,' PILOT-SHIP,'
      WRITE(NULOUT,*) IOTHER,' UNIDENTIFIED.'
      WRITE(NULOUT,*) ' * NUMBER OF WAGONS=',INWAG
      WRITE(NULOUT,*) ' '

!     2. Select the obs wagons
!        ---------------------

      WRITE(NULOUT,*) 'Selection of the obs actually used by EKF:'
      WRITE(NULOUT,*) ' all obs selected unless user modified'
      IF (MNBOTP(NTEMP).GT.0) THEN
        DO JJ=1,MNBOTP(NTEMP)
          IAD=MOBPNT(MPROTP(NTEMP)+JJ)
          ICMHLN = INTREA(ROBSAR(IAD+NCMHLN))
          IBODLN = INTREA(ROBSAR(IAD+NCMBLN))
          DO JWAG=1,INTREA(ROBSAR(IAD+NCMNLV))
            IADWAG=IAD+ICMHLN+(JWAG-1)*IBODLN
!       Select a small subset of obs array for costly analysis
            IF(NANALY.EQ.1) THEN
              WRITE(NULOUT,*) '  *** modification: select 3 obs only'
!         set ISELECT to 0 to take, to 999 to discard the wagon
!***********************
              ISELECT=999
              IF((JJ.EQ.254).AND.(INTREA(ROBSAR(IADWAG+
     &         NCMVNM)).EQ.4))THEN
                ISELECT=0
                WRITE(NULOUT,*) 'selected obs:V-wind=',
     &           ROBSAR(IADWAG+NCMVAR),
     &           '  lat=',ZRADDEG*ROBSAR(IAD+NCMLAT),
     &           '  lon=',ZRADDEG*ROBSAR(IAD+NCMLON)
              ENDIF
              IF((JJ.EQ.230).AND.(INTREA(ROBSAR(IADWAG+NCMVNM)).EQ.1)) 
     &         THEN
                ISELECT=0
                WRITE(NULOUT,*) 'selected obs:z500=',
     &           1./RG*ROBSAR(IADWAG+NCMVAR),
     &           '  lat=',ZRADDEG*ROBSAR(IAD+NCMLAT),
     &           '  lon=',ZRADDEG*ROBSAR(IAD+NCMLON)
              ENDIF
              IF((JJ.EQ.203).AND.(INTREA(ROBSAR(IADWAG+NCMVNM)).EQ.3)) 
     &         THEN
                ISELECT=0
                WRITE(NULOUT,*) 'selected obs:U-wind=',
     &           ROBSAR(IADWAG+NCMVAR),
     &           '  lat=',ZRADDEG*ROBSAR(IAD+NCMLAT),
     &           '  lon=',ZRADDEG*ROBSAR(IAD+NCMLON)
              ENDIF
!**********************
            ELSE
              ISELECT=0
            ENDIF
            ROBSAR(IADWAG+NCMFLG)=REAINT(ISELECT)
          ENDDO
        ENDDO
      ENDIF
      WRITE(NULOUT,*) ' '

!     3. Count the obs
!        -------------

      WRITE(NULOUT,*) '  The obs actually going into EKF comprise'
      WRITE(NULOUT,*) '  the following data :',
     &   ' MNBOTP=',MNBOTP(NTEMP)
!       count the selected trains and wagons
      IZ=0
      IU=0
      IV=0
      IT=0
      IOTHER=0
      IF (MNBOTP(NTEMP).GT.0) THEN
        DO JJ=1,MNBOTP(NTEMP)
          IAD=MOBPNT(MPROTP(NTEMP)+JJ)
          ICMHLN = INTREA(ROBSAR(IAD+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IAD+NCMBLN))
          DO JWAG=1,INTREA(ROBSAR(IAD+NCMNLV))
            IADWAG=IAD+ICMHLN+(JWAG-1)*ICMBLN
            IF (INTREA(ROBSAR(IADWAG+NCMFLG)).EQ.0) THEN
              IVNM=INTREA(ROBSAR(IADWAG+NCMVNM))
              IF(IVNM.EQ.1) IZ=IZ+1
              IF(IVNM.EQ.2) IT=IT+1
              IF(IVNM.EQ.3) IU=IU+1
              IF(IVNM.EQ.4) IV=IV+1
              IF((IVNM.LT.1).OR.(IVNM.GT.4)) IOTHER=IOTHER+1
            ENDIF
          ENDDO
        ENDDO
      ENDIF
      INOBS=IZ+IT+IU+IV+IOTHER
      WRITE(NULOUT,*) ' * NUMBER OF ACTIVE WAGONS=',INOBS,' with'
      WRITE(NULOUT,*) IZ,' z, ',IT,' T, ',IU,' U-wind,',IV,' V-wind'
      WRITE(NULOUT,*) IOTHER,' UNIDENTIFIED.'
      WRITE(NULOUT,*) ' '

      IF(NANALY.EQ.1)THEN
        KNPAC=(INOBS-1)/NOBPAC+1
        ILASPAC=INOBS-(KNPAC-1)*NOBPAC
        WRITE(NULOUT,*)'THERE ARE ',KNPAC,' OBS PACKS TO ASSIMILATE:'
        WRITE(NULOUT,*)'  ',KNPAC-1,' PACKETS OF SIZE NOBPAC=',NOBPAC
        WRITE(NULOUT,*)'  +1 LAST PACKET OF SIZE ',ILASPAC
      ENDIF
      WRITE(NULOUT,*) ' '

      WRITE(NULOUT,*) ' *** END OF THE OBS SETUP ***'
      WRITE(NULOUT,*) ' '

      RETURN
      END SUBROUTINE COVPROB
