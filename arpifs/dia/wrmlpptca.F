      SUBROUTINE WRMLPPTCA


      USE YOMLUN   , ONLY : NULOUT   ,NTCSR
      USE YOMCT0   , ONLY : NCONF
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFTC1    ,NGTC     ,
     &                      NTCMAX   ,NTCPEC2
      USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,
     &            SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,
     &            SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,
     &            SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
      USE YOMDYN   , ONLY : TSTEP
      USE YOMOP    , ONLY : CFNTC    ,CTCCA
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCST   , ONLY : RDAY

#ifdef DOC

!**** *WRMLPPTCA*  - writes out the model level fields to ARPEGE file(s)

!     Purpose.
!     --------
!     Write out the model level fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRMLPPTCA

!        Explicit arguments :     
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

!        Note de travail ARPEGE NR 17


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-20 (From WRMLPP, separete ARPEGE output)
!       Modified : 96-11    M.Janiskova (writting transmission coef. 
!                                        for radiation)
!       Modified : 97-11-14 correction of writting spectral fields
!       Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0.
!        - removal of LLPOLE and code under LRPOLE, LLPOLE.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      CHARACTER CLFTC*16,CLR1*5,CLR2*4
      CHARACTER CLHER(NFTC1)*16
      CHARACTER CLARAY1*10,CLARAY2*10,CLARAY3*10,CLNAME*16

      REAL ZFPDAT(NTCPEC2)

      INTEGER IDATEF(11)
#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------


!*       1.1   OPEN FILES: REFERENCE TRAJECTORY OR CURRENT TRAJECTORY
      IREP=0
      IINC=0

      CLR1 = CFNTC(1:5)
      CLR2 = CFNTC(6:9)
      IF (NSTEP.LT.0) THEN
        WRITE(CLFTC,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
      ELSE
        IINC=NSTEP
        WRITE(CLFTC,'(A5,A4,''+'',I4.4)') CLR1,CLR2,IINC
      ENDIF
      WRITE(NULOUT,'('' WRITE TRAJECTORY ON FILE '',A16)')
     &     CLFTC
      INBARP = NGTC
      INIMES = 0
      INBARI = 0
      CALL FAITOU(IREP,NTCSR,.TRUE.,CLFTC,'UNKNOWN',
     &         .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CTCCA)

      CALL LFIMST(IREP,NTCSR,.FALSE.)

!*       1.2   DECIDE ON SUITABLE TIME UNIT.
      IMNUM=2**16-1
      ISEC=NINT(REAL(NSTEP)*TSTEP)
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
! PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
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
      CALL FANDAR(IREP,NTCSR,IDATEF)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES
      CALL FAUTIF(IREP,NTCSR,'ARP')

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------


!*       2.1   CODE AND WRITE OUT TRANSMISSION COEFFICIENTS MATRIX
!              FOR THERMAL RADIATION.

      CLARAY1='COEFMAT.TH'
      CLARAY2='COEFMAT.FH'
      CLARAY3='COEFMAT.FV'

      DO JLEV=1,NFLEVG
        DO JJ=1,NFLEVG
          JL=(JLEV-1)*(NFLEVG+1)+JJ
          JSE=1
          DO JSP=1,NTCPEC2
            IF (JSP.GT.2*(NTCMAX+1)) THEN
              ZFPDAT(JSP-(NTCMAX+1))= SPAC(JL,JSP)    
            ELSE IF(MOD(JSP,2).EQ.1) THEN                        
              ZFPDAT(JSE)=SPAC(JL,JSP)
              JSE=JSE+1
            ENDIF                                   
          ENDDO
          WRITE(CLNAME,'(A10,I2.2)') CLARAY1,JJ
          CALL FAIENC(IREP,NTCSR,'S',JLEV,CLNAME,ZFPDAT,
     &             .TRUE.)
        ENDDO    
      ENDDO

      DO JJ=1,NFLEVG
        JL=NFLEVG*(NFLEVG+1)+JJ
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))= SPAC(JL,JSP)    
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPAC(JL,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        WRITE(CLNAME,'(A10,I2.2)') CLARAY2,JJ
        CALL FAIENC(IREP,NTCSR,'S',1,CLNAME,ZFPDAT,
     &   .TRUE.)
      ENDDO

      DO JLEV=1,NFLEVG
        JL=JLEV*NFLEVG+JLEV
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))= SPAC(JL,JSP)    
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPAC(JL,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        WRITE(CLNAME,'(A10,I2.2)') CLARAY3,JLEV
        CALL FAIENC(IREP,NTCSR,'S',1,CLNAME,ZFPDAT,
     &             .TRUE.)
      ENDDO

      JSE=1
      DO JSP=1,NTCPEC2
        IF (JSP.GT.2*(NTCMAX+1)) THEN
          ZFPDAT(JSP-(NTCMAX+1))=SPAC((NFLEVG+1)*(NFLEVG+1),JSP)         
        ELSE IF(MOD(JSP,2).EQ.1) THEN                        
          ZFPDAT(JSE)=SPAC((NFLEVG+1)*(NFLEVG+1),JSP)
          JSE=JSE+1
        ENDIF                                   
      ENDDO        
      CALL FAIENC(IREP,NTCSR,'S',1,'COEFMAT.FCOR',ZFPDAT,
     &             .TRUE.)


!*       2.2   CODE AND WRITE OUT THE COEFFICIENTS FOR SOLAR RADIATION.

      DO JLEV=1,NFLEVG 
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAB3C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAB3C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CSB.PARDIF.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAB4C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAB4C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CSB.DIFFUS.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAB6C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAB6C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CSB.DIFFUS.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAB3N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAB3N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NSB.PARDIF.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAB4N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAB4N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   

        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NSB.DIFFUS.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAB6N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAB6N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NSB.DIFFUS.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT1C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT1C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CST.PARALL.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT2C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT2C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CST.PARDIF.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT3C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT3C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CST.PARDIF.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT4C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT4C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CST.DIFFUS.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT5C(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT5C(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CST.DIFFUS.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT1N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT1N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NST.PARALL.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT2N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT2N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NST.PARDIF.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT3N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT3N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NST.PARDIF.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT4N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT4N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NST.DIFFUS.TRANS',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPRAT5N(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPRAT5N(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'NST.DIFFUS.REFL',ZFPDAT,
     &             .TRUE.)

        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            ZFPDAT(JSP-(NTCMAX+1))=SPCOR(JLEV,JSP)          
          ELSE IF(MOD(JSP,2).EQ.1) THEN                        
            ZFPDAT(JSE)=SPCOR(JLEV,JSP)
            JSE=JSE+1
          ENDIF                                   
        ENDDO
        CALL FAIENC(IREP,NTCSR,'S',JLEV,'CLOUD.CORRECTION',ZFPDAT,
     &             .TRUE.)

      ENDDO
!     ------------------------------------------------------------------

!*       3.   CLOSE FILES 
!             -----------

      IF (LRFILAF) THEN
        CALL LFILAF(IREP,NTCSR,.FALSE.)
      ENDIF
      CALL FAIRME(IREP,NTCSR,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRMLPPTCA
