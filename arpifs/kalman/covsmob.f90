      SUBROUTINE COVSMOB

!**** *COVSMOB*  - Prepare a little obs file for the analysis

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVSMOB

!     Explicit arguments :
!     --------------------
!        None.

!     Implicit arguments :
!     --------------------
!        input  : observation files FOC
!        output : id. with all obs as TEMPS : unit NULUSR5,name OBSKAL

!     Method.
!     -------
!     1. Read Canari obs files just like COVPROB :
!        the namelist must contain LCANARI=.T.(NAMCT0),
!          LAEOBS=.T.,LAERFO=.F.(NACTEX),
!          LADxxy=.F.(NACTDO) to select obs types(xx=TP and PL true),
!          LAVISO=.T.(NAIMPO) to see the read obs.
!       Use is made of standard CANARI routines, usually called by CAN1.
!       1.1 call CANALI to set up Canari namelists
!           and simulate a call to CAQARI without SUALLT
!          = call CASINO and CARTOI to set up obs parameters
!          (no call to SUINIF nor STEPO nor CAGPCI)
!       1.2 call CAMELO to initialize YOMOBA
!       1.3 optionnally print some obs for checking.
!     2. Mark useful obs information in ROBSAR
!     3. Compress obs arrays to retain only the useful information
!     4. Write it as another FOC obs file

!     Externals.
!     ----------
!        CANALI,CASINO,CARTOI,CAMELO, COVSELO

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-11-24 Francois Bouttier
!        Modified : 95-09-20 Heikki Jarvinen (New CMA- file format)
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBSLN
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR5
      USE YOMCST   , ONLY : RPI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBDD2
      USE YOMCMA   , ONLY : LECFIO
      USE QAIMPO   , ONLY : LAVISO   ,NBSYVO   ,NBAIVO   ,NBSBVO   ,
     &            NBDRVO   ,NBTPVO   ,NBPLVO   ,NBSTVO   ,NINDVO   ,
     &            NBCLVO
      USE YOMANCS  , ONLY : RADIANS  ,RDEGREES
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMONM   ,
     &            NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,
     &            NCMBOX   ,NCMSID   ,NCMLAT   ,NCMLON   ,NCMALT   ,
     &            NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG

      IMPLICIT LOGICAL(L)

#include "fcobs.h"

!*    1. Initializations
!        ---------------

      WRITE(NULOUT,*) ' *** INITIALIZATION OF THE OBS ARRAYS ***'
      WRITE(NULOUT,*) ' *** USING CANARI ***********************'

!*        1.1.   Canari setups - emulate CAQARI without SUALLT

      WRITE(NULOUT,*) '  1.1 Various Canari setups'
      CALL CANALI
      RDEGREES=180./RPI
      RADIANS=1./RDEGREES
      CALL CASINO
      CALL CARTOI

!*        1.2    Read the obs files into YOMOBA (ROBSAR and Co)

      WRITE(NULOUT,*) '  1.2 Reading the obs files'
      CALL CAMELO

!*        1.3    Check the obs

      IF (LAVISO) THEN
        WRITE(NULOUT,*) '  1.3 Checking a few obs'
        CALL CAVISO(NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,
     &              NBPLVO,NBSTVO,NINDVO,NBCLVO)
      ENDIF

!*    2. Mark the useless obs with 999 quality code
!        ------------------------------------------

      CALL COVSELO

!     3. Overwrite ROBSAR as a smaller obs file
!        --------------------------------------


!        3.1. Initializations

      WRITE(NULOUT,*) 'Compacting ROBSAR:'
      IAD1=0
      IAD2=0
      IOBTOT2=0
      IMAXTR2=0
      IWGTOT2=0
      ILENGT2=0

!        3.2  Compression of ROBSAR (While/wend loop)

320   CONTINUE
      IF(IAD1+1.GE.NOBSLN) GOTO 330
!        skip uninteresting train
!-hj
!-hj      Flags remain to be sorted out
!-hj
!-hj      IF(INTREA(ROBSAR(IAD1+NCMOFL)).EQ.999) THEN
!-hj        IAD1=IAD1+INTREA(ROBSAR(IAD1+NCMRLN))
!-hj        GOTO 329
!-hj      ENDIF
!         process the train
      IADLOC2=IAD2
      WRITE(NULOUT,*) 'copy obs no.',IOBTOT2+1,' add=',IAD1,
     &            ' newadd=',IAD2
!      copy the locomotive
      ROBSAR(IAD2+NCMONM)=ROBSAR(IAD1+NCMONM)
      ROBSAR(IAD2+NCMBOX)=ROBSAR(IAD1+NCMBOX)
      ROBSAR(IAD2+NCMOTP)=ROBSAR(IAD1+NCMOTP)
!-hj  ROBSAR(IAD2+NCMITY)=ROBSAR(IAD1+NCMITY)
      ROBSAR(IAD2+NCMDAT)=ROBSAR(IAD1+NCMDAT)
      ROBSAR(IAD2+NCMETM)=ROBSAR(IAD1+NCMETM)
      ROBSAR(IAD2+NCMSID)=ROBSAR(IAD1+NCMSID)
!-hj  ROBSAR(IAD2+NCMOEC)=ROBSAR(IAD1+NCMOEC)
!-hj  ROBSAR(IAD2+NCMOFL)=ROBSAR(IAD1+NCMOFL)
!-hj  ROBSAR(IAD2+NCMST1)=ROBSAR(IAD1+NCMST1)
      ROBSAR(IAD2+NCMLAT)=ROBSAR(IAD1+NCMLAT)
      ROBSAR(IAD2+NCMLON)=ROBSAR(IAD1+NCMLON)
      ROBSAR(IAD2+NCMALT)=ROBSAR(IAD1+NCMALT)
!      NCMRLN and NCMNLV will be updated later.
!      force NCMITY to look like TEMP to avoid rejection of
!      PILOTS and PILOT-SHIPS on reading as TEMPs by callao
      ICMOCH = INTREA(ROBSAR(IAD2+NCMOCH))
      ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)
      IF (ICDTYP.EQ.32) THEN 
!-hj    ROBSAR(IAD2+NCMITY)=REAINT(35)
        ICMOCH = INSERT(ICMOCH, 35, NCDTBP)
        ROBSAR(IAD2+NCMOCH) = REAINT(ICMOCH)
      ENDIF   
      IF (ICDTYP.EQ.33) THEN
!-hj     ROBSAR(IAD2+NCMITY)=REAINT(36)
        ICMOCH = INSERT(ICMOCH, 36, NCDTBP)
        ROBSAR(IAD2+NCMOCH) = REAINT(ICMOCH)
      ENDIF  
      INBWAG=INTREA(ROBSAR(IAD1+NCMNLV))
      ICMLET = INTREA(ROBSAR(IAD1+NCMHLN)) ! Header length
      ICMLBO = INTREA(ROBSAR(IAD1+NCMBLN)) ! Body   length
      IRLN=ICMLET
      INLV=0
      IAD1=IAD1+ICMLET
      IAD2=IAD2+ICMLET
!       copy the selected wagons and count them
      IF(INBWAG.GT.0) THEN
        DO JWAG=1,INBWAG
          IF(INTREA(ROBSAR(IAD1+NCMFLG)).NE.999) THEN
            ROBSAR(IAD2+NCMVNM)=ROBSAR(IAD1+NCMVNM)
            ROBSAR(IAD2+NCMFLG)=ROBSAR(IAD1+NCMFLG)
            DO JJ=2,13
              ROBSAR(IAD2+JJ)=ROBSAR(IAD1+JJ)
            ENDDO
            IAD2=IAD2+ICMLBO
            IRLN=IRLN+ICMLBO
            INLV=INLV+1
          ENDIF
          IAD1=IAD1+ICMLBO
        ENDDO
      ENDIF
!       Update NCMRLN,NCMNLV for the former train
      IF(INLV.GT.0) THEN
        ROBSAR(IADLOC2+NCMRLN)=REAINT(IRLN)
        ROBSAR(IADLOC2+NCMNLV)=REAINT(INLV)
        IOBTOT2=IOBTOT2+1
        IF(IRLN.GT.IMAXTR2) IMAXTR2=IRLN
        IF(INLV.GT.IWGTOT2) IWGTOT2=INLV
        ILENGT2=ILENGT2+IRLN
      ELSE
!       cancel the locomotive (empty train)
        IAD2=IADLOC2
      ENDIF
329   CONTINUE
      GOTO 320

!      3.3 Update general information counters

330   CONTINUE
      WRITE(NULOUT,*) 'End of ROBSAR compacting. Checkup counters :'
      WRITE(NULOUT,*) ' -----------------------'
      WRITE(NULOUT,*) ' train number =',IOBTOT2
      WRITE(NULOUT,*) ' array max train length =',IMAXTR2
      WRITE(NULOUT,*) ' wagon number =',IWGTOT2
      WRITE(NULOUT,*) ' array length =',ILENGT2
!      Conversion ICMLET -> ICMLET-2
      IMAXTR2=IMAXTR2-2
      ILENGT2=ILENGT2-2*IOBTOT2
      WRITE(NULOUT,*) ' FOC max train length =',IMAXTR2
      WRITE(NULOUT,*) ' FOC file length =',ILENGT2

!       2.3 Update information arrays as one single obs type

      IF(.NOT.LECFIO)THEN
        CALL ABOR1('ERROR: NO OBS TYPE HAS BEEN SELECTED.')
      ENDIF
      ITYP=1
!-hj      DO 233 JJ=1,512
!-hj      MOBDD1(JJ,1)=MOBDD1(JJ,ITYP)
!-hj      MOBDD2(JJ,1)=MOBDD2(JJ,ITYP)
!-hj      MOBDD1(NCD1DR,1)=IOBTOT2
!-hj      MOBDD1(NCD1MR,1)=IMAXTR2
!-hj      MOBDD1(NCD1RM,1)=ILENGT2
!-hj      MOBDD1(NCD101,1)=IWGTOT2
!-hj      MOBDD1(NCD1NR,1)=IOBTOT2

!     4. Write the simplified obs as TEMPs
!        ---------------------------------

      OPEN(NULUSR5,FILE='OBSTP2',FORM='UNFORMATTED')
      WRITE(NULOUT,*) 'Writing information file :'
      ILDD1=MIN(MOBDD1(1,1),512)
      ILDD2=MIN(MOBDD2(1,1),512)
      WRITE(NULOUT,*) '  general information 1, length=',ILDD1
      WRITE(NULOUT,*) (MOBDD1(JJ,1),JJ=2,ILDD1)
      WRITE(NULUSR5) ILDD1,(REAINT(MOBDD1(JJ,1)),JJ=2,ILDD1)
      WRITE(NULOUT,*) '  general information 2, length=',ILDD2
      WRITE(NULUSR5) ILDD2,(REAINT(MOBDD2(JJ,1)),JJ=2,ILDD2)

      IAD=0
      DO J1=1,IOBTOT2
        ILONTR=INTREA(ROBSAR(IAD+NCMRLN))
!cc      WRITE(NULOUT,*) ' writing article no.',J1,' of length ',ILONTR
        WRITE(NULUSR5) ILONTR-2,
     &   (ROBSAR(IAD+JJ),JJ=2,ICMLET-2),
     &   (ROBSAR(IAD+JJ),JJ=ICMLET+1,ILONTR)
        IAD=IAD+ILONTR
      ENDDO
      CLOSE(NULUSR5)
      WRITE(NULOUT,*) ' final adress=',IAD

      RETURN
      END SUBROUTINE COVSMOB
