      SUBROUTINE SUSPECTC(PSPRAB3C,PSPRAB4C,PSPRAB6C,
     &                PSPRAB3N,PSPRAB4N,PSPRAB6N,
     &                PSPRAT1C,PSPRAT2C,PSPRAT3C,PSPRAT4C,PSPRAT5C,
     &                PSPRAT1N,PSPRAT2N,PSPRAT3N,PSPRAT4N,PSPRAT5N,
     &                PSPCOR,PSPAC)


      USE YOMLUN   , ONLY : NULOUT   ,NTCSR
      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NFLEVG   ,NFPASS   ,
     &            NFLSUR   ,NFLPFLPSUR,NTCMAX  ,NTCPEC2
      USE YOMCST   , ONLY : RDAY
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMOP    , ONLY : CFNTC

#ifdef DOC

!**** *SUSPECTC*  - Initialize the spectral fields from FA.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *SUSPECTC(.....)*

!        Explicit arguments :
!        --------------------
!               PSPRAB3C  etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABORT
!        CHIEN
!        FACILE
!        FADIES
!        FAIRME
!        FAITOU
!        FALSIF
!        LFILAF
!        LFIMST
!        LFINFO

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC)
!        Modified : 96-11    M. Janiskova (writting transmission coef.for 
!                            radiation)
!        Modified : 97-11-14 correction of initializing spectral fields
!                            and cleaning 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPRAB3C(NFLSUR,NTCPEC2),PSPRAB4C(NFLSUR,NTCPEC2),
     &     PSPRAB6C(NFLSUR,NTCPEC2),PSPRAB3N(NFLSUR,NTCPEC2),
     &     PSPRAB4N(NFLSUR,NTCPEC2),PSPRAB6N(NFLSUR,NTCPEC2)
      REAL PSPRAT1C(NFLSUR,NTCPEC2),PSPRAT2C(NFLSUR,NTCPEC2),
     &     PSPRAT3C(NFLSUR,NTCPEC2),PSPRAT4C(NFLSUR,NTCPEC2),
     &     PSPRAT5C(NFLSUR,NTCPEC2),PSPRAT1N(NFLSUR,NTCPEC2),
     &     PSPRAT2N(NFLSUR,NTCPEC2),PSPRAT3N(NFLSUR,NTCPEC2),
     &     PSPRAT4N(NFLSUR,NTCPEC2),PSPRAT5N(NFLSUR,NTCPEC2)
      REAL PSPCOR(NFLSUR,NTCPEC2)
      REAL PSPAC(NFLPFLPSUR,NTCPEC2)

      REAL ZSPEC(NTCPEC2)
      INTEGER IDATEF(11)
      REAL ZGEMU(NDGSA:NDGEN)
      CHARACTER*16 CLIDEN,CLLEC
      CHARACTER CLARAY1*10,CLNAME*16,CLARAY2*10,CLARAY3*10
      INTEGER ILONG(0:NFPASS)

#include "fcttim.h"

!      -----------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS FROM *FA* FILE.
!              ------------------------------------------


!*       1.1   OPEN FILE.

      CLLEC = 'CADRE.RADIATC  '
      WRITE(UNIT=NULOUT,FMT='(A)')
     &' SPECTRAL INITIAL DATA TO BE READ FROM FILE  '

      IREP=0
      CALL FAITOU(IREP,NTCSR,.TRUE.,CFNTC,'OLD',.TRUE.,
     &    .TRUE.,1,1,0,CLLEC)

      CALL LFIMST(IREP,NTCSR,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,NTCSR,.FALSE.)
      ENDIF

      CLARAY1='COEFMAT.TH'
      CLARAY2='COEFMAT.FH'
      CLARAY3='COEFMAT.FV'

      ZSPEC=0.

!*       1.2   READ 3 D FIELD

      DO JLEV=1,NFLEVG
        DO JJ=1,NFLEVG
          WRITE(CLNAME,'(A10,I2.2)') CLARAY1,JJ
          CALL FACILE(IREP,NTCSR,'S',JLEV,CLNAME,ZSPEC,
     &             .TRUE.)
          JL=(JLEV-1)*(NFLEVG+1)+JJ
          JSE=1
          DO JSP=1,NTCPEC2
            IF (JSP.GT.2*(NTCMAX+1)) THEN
              PSPAC(JL,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
            ELSE IF(MOD(JSP,2).EQ.0) THEN                        
              PSPAC(JL,JSP)=0.0                         
            ELSE                        
              PSPAC(JL,JSP)=ZSPEC(JSE)
              JSE=JSE+1             
            ENDIF                                   
          ENDDO
        ENDDO
      ENDDO      

      DO JJ=1,NFLEVG
        WRITE(CLNAME,'(A10,I2.2)') CLARAY2,JJ
        CALL FACILE(IREP,NTCSR,'S',1,CLNAME,ZSPEC,
     &             .TRUE.)
        JL=NFLEVG*(NFLEVG+1)+JJ
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPAC(JL,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPAC(JL,JSP)=0.0                         
          ELSE                        
            PSPAC(JL,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO
      ENDDO    

      DO JLEV=1,NFLEVG
        WRITE(CLNAME,'(A10,I2.2)') CLARAY3,JLEV
        CALL FACILE(IREP,NTCSR,'S',1,CLNAME,ZSPEC,
     &             .TRUE.)
        JL=JLEV*NFLEVG+JLEV
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPAC(JL,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPAC(JL,JSP)=0.0                         
          ELSE                        
            PSPAC(JL,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO
      ENDDO

      CALL FACILE(IREP,NTCSR,'S',1,'COEFMAT.FCOR',ZSPEC,
     &           .TRUE.)
      JSE=1
      DO JSP=1,NTCPEC2
         IF (JSP.GT.2*(NTCMAX+1)) THEN
           PSPAC((NFLEVG+1)*(NFLEVG+1),JSP)=ZSPEC(JSP-(NTCMAX+1))                    
         ELSE IF(MOD(JSP,2).EQ.0) THEN                        
           PSPAC((NFLEVG+1)*(NFLEVG+1),JSP)=0.0                         
         ELSE                        
           PSPAC((NFLEVG+1)*(NFLEVG+1),JSP)=ZSPEC(JSE)
           JSE=JSE+1             
         ENDIF                                   
      ENDDO        

!*

      DO JLEV=1,NFLEVG

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CSB.PARDIF.REFL',ZSPEC,
     &             .TRUE.) 
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAB3C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAB3C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAB3C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CSB.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAB4C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAB4C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAB4C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CSB.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAB6C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAB6C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAB6C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NSB.PARDIF.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAB3N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAB3N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAB3N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NSB.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAB4N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAB4N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAB4N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NSB.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAB6N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAB6N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAB6N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.PARALL.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT1C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT1C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT1C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.PARDIF.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT2C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT2C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT2C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.PARDIF.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT3C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT3C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT3C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT4C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT4C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT4C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT5C(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT5C(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT5C(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.PARALL.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT1N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT1N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT1N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.PARDIF.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT2N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT2N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT2N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.PARDIF.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT3N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT3N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT3N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT4N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT4N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT4N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPRAT5N(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPRAT5N(JLEV,JSP)=0.0                         
          ELSE                        
            PSPRAT5N(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   

        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CLOUD.CORRECTION',ZSPEC,
     &             .TRUE.)
        JSE=1
        DO JSP=1,NTCPEC2
          IF (JSP.GT.2*(NTCMAX+1)) THEN
            PSPCOR(JLEV,JSP)=ZSPEC(JSP-(NTCMAX+1))                    
          ELSE IF(MOD(JSP,2).EQ.0) THEN                        
            PSPCOR(JLEV,JSP)=0.0                         
          ELSE                        
            PSPCOR(JLEV,JSP)=ZSPEC(JSE)
            JSE=JSE+1             
          ENDIF                                   
        ENDDO

      ENDDO

!*       1.4   CLOSE FILE
      CALL FAIRME(IREP,NTCSR,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPECTC
