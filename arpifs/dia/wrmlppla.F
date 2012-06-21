      SUBROUTINE WRMLPPLA(CDCONF)

!**** *WRMLPPLA*  - writes out some model level fields to ARPEGE file 

!     Purpose.
!     --------
!     Write out model level fields in lagged mode, after going
!     into grid-point space and calling the physics.

!**   Interface.
!     ----------
!        *CALL* *WRMLPPLA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!         FAITOU
!         FANDAR    (see manipulation de Fichier ARPEGE)
!         FAIENC
!         FAIRME

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-29 (From WRMLPPL)
!       Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NTRJSH
      USE YOMCT0   , ONLY : NCONF
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NSEFRE   ,
     &            NSPEC2   ,NS3D     ,NS2D
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMSP    , ONLY : SPAUX
      USE YOMDYN   , ONLY : TSTEP
      USE YOMOP    , ONLY : CFNSH    ,CNMCA    ,LINC     ,NLPATH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCST   , ONLY : RDAY
      USE YOMPPC   , ONLY : LRMLP

      IMPLICIT LOGICAL(L)
#include "fcttim.h"
      PARAMETER(JPMAXFL=10)
      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFNRF*16,CLFANA*16,CLHER*16,CLR1*5,CLR2*4
      CHARACTER CLFNGG*16
      CHARACTER CLASS*16
      CHARACTER CLFGRA*16
      CHARACTER CLFDEP*20
      CHARACTER CLINC*4
      REAL ZGELA(NDLON*(NDGL+2))
      REAL ZFPDAT(NSPEC2),ZREAL(NDLON*(NDGL+2),JPMAXFL)
      INTEGER IGRIB(NSPEC2),IDATEF(11),IGRIG(NDLON*NDGL)
      INTEGER ILMO(12)

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

!        PROVISOIRE EN ATTENDANT UN ARBITRAGE SUR LES CLES PREVI/CLIMAT
!        (VOIR  AUSSI SUGRIDF RDTRA ET UPDCLISM)
!        ICLE1=0  : ON LIT LES CHAMPS CLIM SUR LES FICHIERS HIS
!        ICLE1=1  : ON LIT LES CHAMPS CLIM SUR LES FICHIERS CLIM
      ICLE1=0
!        FIN DE LA PARTIE PROVISOIRE

!*       1.1   OPEN FILES: REFERENCE TRAJECTORY OR CURRENT TRAJECTORY
      IREP=0
      ISTEP=NSTEP

      CLFNSH(1:NLPATH+4)=CFNSH(1:NLPATH+4)
      IF (ISTEP.LT.0) THEN
        WRITE(CLFNSH(NLPATH+5:),'(I5.4)') ISTEP
      ELSE
        IF (LINC) THEN
          IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
        ELSE
          IINC=ISTEP
        ENDIF
        WRITE(CLFNSH(NLPATH+5:),'(''+'',I4.4)') IINC
      ENDIF
      INBARP = NFLEV * NS3D + NS2D
      INIMES = 0
      INBARI = 0
      CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNSH,'UNKNOWN',
     &       .TRUE.,.TRUE., INIMES,INBARP,INBARI,CNMCA)


      CALL LFIMST(IREP,NTRJSH,.FALSE.)

!*       1.2   DECIDE ON SUITABLE TIME UNIT.
      IMNUM=2**16-1
      ISEC=ISTEP*TSTEP
      IBUFNO=2
!    YEAR
      IDATEF(1) = NINDAT / 10000
!    MONTH
      IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!    DAY IN THE MONTH
      IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!    HOUR IN THE DAY   (0 OR 12)
      IDATEF(4) = NSSSSS / 3600
!    MINUTE IN THE HOUR  (0)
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
      CALL FAUTIF(IREP,NTRJSH,'ARP')

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------

      IF(LRMLP) THEN

!*       2.2   CODE AND WRITE OUT VERTICAL VELOCITY.
        DO JLEV=1,NFLEV

          DO JSP=1,NSEFRE
            ZFPDAT(JSP)=SPAUX(JLEV,NSPINDX(JSP),1)
          ENDDO

          CALL FAIENC(IREP,NTRJSH,'S',JLEV,
     &     'VITESSE_VERTICALE',ZFPDAT,.TRUE.)
        ENDDO


        IF (LRFILAF) THEN
          CALL LFILAF(IREP,NTRJSH,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,NTRJSH,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRMLPPLA
