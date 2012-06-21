      SUBROUTINE WRDISFA(CDCONF,KNUM,CDPARA,CDTYP,KLEV,KDIM,PFIELD,KIND)

!**** *WRDISFA*  - Program to write ARPEGE files

!     Purpose.
!     --------
!           WRITE an ARPEGE file

!        Explicit arguments :
!        --------------------
!          - KIND = 0 -> spectral field
!          - KIND = 1 -> grid point field

!     Externals.
!     ----------

!         FAITOU
!         FANDAR    (see manipulation de Fichier ARPEGE)
!         FAIENC
!         FAIRME

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-01

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NULHWF
      USE YOMMP    , ONLY : LSPLITOUT,MYPROC
      USE YOMOP    , ONLY : CFNSH    ,CNMCA    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNHWF   ,CFNDEP   ,LINC     ,NLPATH   ,
     &            NBGOUT   ,NBSOUT
      USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
      USE YOMVAR   , ONLY : NSIM4D   ,LTRREF   ,LMADIA   ,LTWANA   ,
     &            LTWGRA
      USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LELAM    ,LOUTPUT
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMDYN   , ONLY : TSTEP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF
      CHARACTER*8 CDTYP
      CHARACTER*16 CDPARA
      REAL PFIELD(KDIM)

      CHARACTER CLFCFIC*214,CLFSFIC*217
      CHARACTER CLCFIC1*214,CLSFIC1*217
      CHARACTER CLFIC*217
      CHARACTER CLSPLT*100
      CHARACTER CLR1*5,CLR2*4,CL*1
      CHARACTER CLINC*4,CLSIM4D*3,CLNSTEP*5
      CHARACTER CLNUM*3,CLLEV*3
      INTEGER IDATEF(11)
#include "fcttim.h"

      INUMTOT=NBSOUT+NBGOUT

      WRITE(CLNUM,'(I3.3)') KNUM
      WRITE(CLLEV,'(I3.3)') KLEV
      WRITE(CLNSTEP,'(I5.4)') NSTEP
      WRITE(CLSIM4D,'(I3.3)') NSIM4D

      IF (LOUTPUT) THEN
        WRITE(NULOUT,*) 'WRDISFA ',KIND,' : ',
     &   CDTYP,' ',CDPARA,' ',CLLEV,' ',CLNUM
      ENDIF


!*           OPEN FILES : REFERENCE TRAJECTORY OR CURRENT TRAJECTORY
!            -------------------------------------------------------

!*           OPEN FILES.
!            -----------

      IF (LTRREF) THEN

        CLR1 = CFNRF(1:5)
        CLR2 = CFNRF(6:9)
        IF (NSTEP.LT.0) THEN
          CLFCFIC=CLR1//CLR2//CLNSTEP
          CLFSFIC=CLR1//CLNUM//CLR2//CLNSTEP
        ELSE
          IF (LINC) THEN
            IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC=NSTEP
          ENDIF
          WRITE(CLINC,'(I4.4)') IINC
          CLFCFIC=CLR1//CLR2//CLINC
          CLFSFIC=CLR1//CLNUM//CLR2//CLINC
        ENDIF
        IF (LSPLITOUT) THEN
          WRITE(NULOUT,'('' WRITE TRAJECTORY ON FILE '',A19)')
     &          TRIM(CLFSFIC)
        ELSE
          WRITE(NULOUT,'('' WRITE TRAJECTORY ON FILE '',A16)')
     &          TRIM(CLFCFIC)
        ENDIF
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSEIF(LTWANA) THEN

        IF (NSTEP.LT.0) THEN
          CL='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1.OR.LOBSC1) THEN
          CL=CFNAN(10:10)
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          CL=CFNAN(10:10)
          IINC=NSTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') IINC
        CLFCFIC=CFNAN(1:6)//CLSIM4D//CL//CLINC
        CLFSFIC=CFNAN(1:2)//CLNUM//CFNAN(3:6)//CLSIM4D//CL//CLINC
        IF (LSPLITOUT) THEN
          WRITE(NULOUT,'('' WRITE ANALYSIS ON FILE '',A19)')
     &          TRIM(CLFSFIC)
        ELSE
          WRITE(NULOUT,'('' WRITE ANALYSIS ON FILE '',A16)')
     &          TRIM(CLFCFIC)
        ENDIF
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSEIF(LTWGRA) THEN

        IF (NSTEP.LT.0) THEN
          CL='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          CL=CFNGR(10:10)
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          CL=CFNGR(10:10)
          IINC=NSTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') IINC
        CLFCFIC=CFNGR(1:6)//CLSIM4D//CL//CLINC
        CLFSFIC=CFNGR(1:2)//CLNUM//CFNGR(3:6)//CLSIM4D//CL//CLINC
        IF (LSPLITOUT) THEN
          WRITE(NULOUT,'('' WRITE GRADIENT ON FILE '',A19)')
     &          TRIM(CLFSFIC)
        ELSE
          WRITE(NULOUT,'('' WRITE GRADIENT ON FILE '',A16)')
     &          TRIM(CLFCFIC)
        ENDIF
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSEIF(LMADIA) THEN

        IF (NSTEP.LT.0) THEN
          CL='-'
          IINC=ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          CL=CFNDEP(10:10)
          IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
          IINC=(IMTS/60)*100+MOD(IMTS,60)
        ELSE
          CL=CFNDEP(10:10)
          IINC=NSTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') IINC
        CLFCFIC=CFNDEP(1:6)//CLSIM4D//CL//CLINC
        CLFSFIC=CFNDEP(1:2)//CLNUM//CFNDEP(3:6)//CLSIM4D//CL//CLINC
        IF (LSPLITOUT) THEN
          WRITE(NULOUT,'('' WRITE MOD-AN DEP. ON FILE '',A19)')
     &          TRIM(CLFSFIC)
        ELSE
          WRITE(NULOUT,'('' WRITE MOD-AN DEP. ON FILE '',A16)')
     &          TRIM(CLFCFIC)
        ENDIF
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ELSE

        IF (NSTEP.LT.0) THEN
          CLFCFIC=CFNSH(1:NLPATH+4)//CLNSTEP
          CLFSFIC=CFNSH(1:NLPATH)//CLNUM//CFNSH(NLPATH+1:NLPATH+4)//
     &            CLNSTEP
        ELSE
          IF (LINC) THEN
            IF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'X') THEN
              IINC=NINT(REAL(NSTEP-1)*TSTEP/3600.)
              IINC=NINT(REAL(NSTEP-1)*TSTEP/3600.)
            ELSE
              IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
            ENDIF
          ELSE
            IF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'X') THEN
              IINC=NSTEP-1
            ELSE
              IINC=NSTEP
            ENDIF
          ENDIF
          WRITE(CLINC,'(I4.4)') IINC
          CLFCFIC=CFNSH(1:NLPATH+4)//'+'//CLINC
          CLFSFIC=CFNSH(1:NLPATH)//CLNUM//CFNSH(NLPATH+1:NLPATH+4)//
     &            '+'//CLINC
        ENDIF
        INBARP = NFLEVG * NS3D + NS2D
        INIMES = 0
        INBARI = 0

      ENDIF

      CLCFIC1=CLFCFIC
      CLSFIC1=CLFSFIC

      IF (LSPLITOUT) THEN
        CLFIC=CLFSFIC
      ELSE
        CLFIC=CLFCFIC
      ENDIF

      IF ( LSPLITOUT .OR.         ! splitout : open new file each time
     &     KNUM .EQ. 1 ) THEN     ! no splitout : open file once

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

      ENDIF   ! LSPLITOUT.OR.KNUM.EQ.1


!      -----------------------------------------------------------

!*           ECRITURE
!            --------

      IF (KIND.EQ.0) THEN   ! spectral field
        CALL FAIENC(IREP,NTRJSH,CDTYP,KLEV,CDPARA,PFIELD,.TRUE.)
      ELSE                  ! grid point field
        CALL FAIENC(IREP,NTRJSH,CDTYP,KLEV,CDPARA,PFIELD,.FALSE.)
      ENDIF

!     ------------------------------------------------------------------

!*           CLOSE FILES
!            -----------

      IF ( LSPLITOUT .OR.              ! splitout : close file each time
     &    (KNUM.EQ.INUMTOT)) THEN      ! no splitout : close file once
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,NTRJSH,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,NTRJSH,'UNKNOWN')
      ENDIF


!* Fichier increment

      IF ( KNUM.EQ.INUMTOT .AND.   ! a la fin
     &     MYPROC.EQ.1 ) THEN      ! le processeur 1 ecrit CFNHWF

        IF ((NSTEP.GE.0).AND.(CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &          CDCONF.EQ.'P'.OR.CDCONF.EQ.'X')) THEN
          OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
          REWIND(NULHWF)
          WRITE(CLINC,'(I4.4)') IINC
          WRITE(NULHWF,'(A4)') CLINC
          CLOSE(UNIT=NULHWF,STATUS='KEEP')
        ENDIF

      ENDIF


      RETURN
      END SUBROUTINE WRDISFA
