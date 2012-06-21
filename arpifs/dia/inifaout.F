      SUBROUTINE INIFAOUT(KINC,CDCONF)

!**** *INIFAOUT*  - Program to write ARPEGE files

!     Purpose.
!     --------
!           WRITE an ARPEGE file

!        Explicit arguments :
!        --------------------
!     Externals.
!     ----------

!         FAITOU
!         FANDAR    (see manipulation de Fichier ARPEGE)

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-01
!        Original : 98-03-13 Remove LSPLITOUT case
!        D. Giard : 98-09-07 Save grid-point fields for finalisation
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NULHWF
      USE YOMMP    , ONLY : MYPROC   ,NSTROUT
      USE YOMOP    , ONLY : CFNSH    ,CNMCA    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNHWF   ,CFNDEP   ,CFNBS    ,LINC     ,
     &            NLPATH   ,NBGOUT   ,NBSOUT
      USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
      USE YOMVAR   , ONLY : NSIM4D   ,LTRREF   ,LMADIA   ,LTWANA   ,
     &            LTWGRA   ,LTWLCZ
      USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LELAM    ,LOUTPUT
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMDYN   , ONLY : TSTEP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMDPHY  , ONLY : NGPP
      USE YOMNMIA  , ONLY : LINITER

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF

      CHARACTER CLFCFIC*214,CLFSFIC*217
      CHARACTER CLCFIC1*214,CLSFIC1*217
      CHARACTER CLFIC*217
      CHARACTER CLSPLT*100
      CHARACTER CLR1*5,CLR2*4,CL*1
      CHARACTER CLINC*4,CLSIM4D*3,CLNSTEP*5
      CHARACTER CLPROC*3
      INTEGER IDATEF(11)
#include "fcttim.h"

      WRITE(CLNSTEP,'(I5.4)') NSTEP
      WRITE(CLSIM4D,'(I3.3)') NSIM4D


!*           OPEN FILES : REFERENCE TRAJECTORY OR CURRENT TRAJECTORY
!            -------------------------------------------------------

!*           OPEN FILES.
!            -----------

      IF (LTRREF) THEN

        CLR1 = CFNRF(1:5)
        CLR2 = CFNRF(6:9)
        IF (NSTEP.LT.0) THEN
          CLFCFIC=CLR1//CLR2//CLNSTEP
          CLFSFIC=CLR1//CLR2//CLNSTEP
        ELSE
          IF (LINC) THEN
            KINC=NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            KINC=NSTEP
          ENDIF
          WRITE(CLINC,'(I4.4)') KINC
          CLFCFIC=CLR1//CLR2//CLINC
          CLFSFIC=CLR1//CLR2//CLINC
        ENDIF

        WRITE(NULOUT,'('' WRITE TRAJECTORY ON FILE '',A16)')
     &          TRIM(CLFCFIC)
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSEIF(LTWANA) THEN

        IF (NSTEP.LT.0) THEN
          CL='-'
          KINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1.OR.LOBSC1) THEN
          CL=CFNAN(10:10)
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          KINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          CL=CFNAN(10:10)
          KINC=NSTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') KINC
        CLFCFIC=CFNAN(1:6)//CLSIM4D//CL//CLINC
        CLFSFIC=CFNAN(1:2)//CFNAN(3:6)//CLSIM4D//CL//CLINC

        WRITE(NULOUT,'('' WRITE ANALYSIS ON FILE '',A16)')
     &        TRIM(CLFCFIC)
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSEIF(LTWGRA) THEN

        IF (NSTEP.LT.0) THEN
          CL='-'
          KINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          CL=CFNGR(10:10)
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          KINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          CL=CFNGR(10:10)
          KINC=NSTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') KINC
        CLFCFIC=CFNGR(1:6)//CLSIM4D//CL//CLINC
        CLFSFIC=CFNGR(1:2)//CFNGR(3:6)//CLSIM4D//CL//CLINC

        WRITE(NULOUT,'('' WRITE GRADIENT ON FILE '',A16)')
     &        TRIM(CLFCFIC)
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSEIF(LMADIA) THEN

        IF (NSTEP.LT.0) THEN
          CL='-'
          KINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          CL=CFNDEP(10:10)
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          KINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          CL=CFNDEP(10:10)
          KINC=NSTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') KINC
        CLFCFIC=CFNDEP(1:6)//CLSIM4D//CL//CLINC
        CLFSFIC=CFNDEP(1:2)//CFNDEP(3:6)//CLSIM4D//CL//CLINC

        WRITE(NULOUT,'('' WRITE MOD-AN DEP. ON FILE '',A16)')
     &        TRIM(CLFCFIC)
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

        ELSEIF (LTWLCZ) THEN

         CLFCFIC="SVARPE000+0000"
         IF (NSTEP.LT.0) THEN
           CLFCFIC(10:10)='-'
           IINC=ABS(NSTEP)
         ELSEIF (NCONF/100.EQ.6) THEN
           IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
           IINC=(IMTS/60)*100+MOD(IMTS,60)
         ELSE
           IINC=NSTEP
         ENDIF
         WRITE(CLFCFIC(7:9),'(I3.3)') NSIM4D
         WRITE(CLFCFIC(11:14),'(I4.4)') IINC
         WRITE(NULOUT,'('' WRITE SV '',I2, '' ON FILE '',A16)')
     &    NSIM4D,CLFCFIC
         INBARP = NFLEVG * NS3D + NS2D
         INIMES = 0
         INBARI = 0

      ELSEIF (LINITER) THEN

        CLFCFIC=CFNBS
        INBARP = NGPP
        INIMES = 0
        INBARI = 0

      ELSE

        IF (NSTEP.LT.0) THEN
          CLFCFIC=CFNSH(1:NLPATH+4)//CLNSTEP
          CLFSFIC=CFNSH(1:NLPATH)//CFNSH(NLPATH+1:NLPATH+4)//
     &            CLNSTEP
        ELSE
          IF (LINC) THEN
            IF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'X') THEN
              KINC=NINT(REAL(NSTEP-1)*TSTEP/3600.)
              KINC=NINT(REAL(NSTEP-1)*TSTEP/3600.)
            ELSE
              KINC=NINT(REAL(NSTEP)*TSTEP/3600.)
            ENDIF
          ELSE
            IF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'X') THEN
              KINC=NSTEP-1
            ELSE
              KINC=NSTEP
            ENDIF
          ENDIF
          WRITE(CLINC,'(I4.4)') KINC
          CLFCFIC=CFNSH(1:NLPATH+4)//'+'//CLINC
          CLFSFIC=CFNSH(1:NLPATH)//CFNSH(NLPATH+1:NLPATH+4)//
     &            '+'//CLINC
        ENDIF
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ENDIF

      CLCFIC1=CLFCFIC
      CLSFIC1=CLFSFIC
      WRITE(CLPROC,'(I3.3)') MYPROC
      IF (MYPROC.NE.1) THEN
        CLFIC=CLPROC//'_'//CLFCFIC
      ELSE
        CLFIC=CLFCFIC
      ENDIF

      IF ( MYPROC.LE.NSTROUT ) THEN

        CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFIC,'UNKNOWN',
     &        .TRUE.,.TRUE., INIMES,INBARP,INBARI,CNMCA)
        CALL LFIMST(IREP,NTRJSH,.FALSE.)


!*           DECIDE ON SUITABLE TIME UNIT.
!            -----------------------------

        IMNUM=2**16-1
        ISEC=NINT(REAL(NSTEP)*TSTEP)
        IBUFNO=2
!  YEAR
        IDATEF(1) = NINDAT / 10000
!  MONTH
        IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!  DAY IN THE MONTH
        IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!  HOUR IN THE DAY   (0 OR 12)
        IDATEF(4) = NSSSSS / 3600
!  MINUTE IN THE HOUR  (0)
        IDATEF(5) = 0

        ISEC=ISEC/3600
        IF (ISEC.LE.0) THEN
!  ANALYSE INITIALISEE
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 1
        ELSE
!  PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
          IF (ISEC.LT.65000) THEN
            IDATEF(6) = 1
            IDATEF(7) = ISEC
          ELSE
            IDATEF(6) = 2
            IDATEF(7) = ISEC/24
          ENDIF
          IDATEF(8) = 0
          IDATEF(9) = 10
        ENDIF
        IF (NCONF.EQ.701) THEN
!  ANALYSE NON INITIALISEE
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 0
        ENDIF
        IDATEF(10) = 0
        IDATEF(11) = 0

        CALL FANDAR(IREP,NTRJSH,IDATEF)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES

        IF (LELAM) THEN
          CALL FAUTIF(IREP,NTRJSH,'ALD')
        ELSE
          CALL FAUTIF(IREP,NTRJSH,'ARP')
        ENDIF

      ENDIF


      RETURN
      END SUBROUTINE INIFAOUT
