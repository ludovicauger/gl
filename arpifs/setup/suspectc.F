      SUBROUTINE SUSPECTC(PSPRAB3C,PSPRAB4C,PSPRAB6C,
     &                PSPRAB3N,PSPRAB4N,PSPRAB6N,
     &                PSPRAT1C,PSPRAT2C,PSPRAT3C,PSPRAT4C,PSPRAT5C,
     &                PSPRAT1N,PSPRAT2N,PSPRAT3N,PSPRAT4N,PSPRAT5N,
     &                PSPCOR,PSPAC)


      USE YOMLUN   , ONLY : NULOUT   ,NTCSR
      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NFLEVG   ,NFPASS   ,
     &            NFLSUR   ,NFLPFLPSUR,NTCPEC2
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

!*       1.2   READ 3 D FIELD

      DO JLEV=1,NFLEVG
        DO JJ=1,NFLEVG
          WRITE(CLNAME,'(A10,I2.2)') CLARAY1,JJ
          CALL FACILE(IREP,NTCSR,'S',JLEV,CLNAME,ZSPEC,
     &             .TRUE.)
          JL=(JLEV-1)*(NFLEVG+1)+JJ
          DO JSE=1,NTCPEC2
            PSPAC(JL,JSE)=ZSPEC(JSE)
          ENDDO
        ENDDO
      ENDDO      

      DO JJ=1,NFLEVG
        WRITE(CLNAME,'(A10,I2.2)') CLARAY2,JJ
        CALL FACILE(IREP,NTCSR,'S',1,CLNAME,ZSPEC,
     &             .TRUE.)
        JL=NFLEVG*(NFLEVG+1)+JJ
        DO JSE=1,NTCPEC2
          PSPAC(JL,JSE)=ZSPEC(JSE)
        ENDDO
      ENDDO    

      DO JLEV=1,NFLEVG
        WRITE(CLNAME,'(A10,I2.2)') CLARAY3,JLEV
        CALL FACILE(IREP,NTCSR,'S',1,CLNAME,ZSPEC,
     &             .TRUE.)
        JL=JLEV*NFLEVG+JLEV
        DO JSE=1,NTCPEC2
          PSPAC(JL,JSE)=ZSPEC(JSE)
        ENDDO
      ENDDO

      CALL FACILE(IREP,NTCSR,'S',1,'COEFMAT.FCOR',ZSPEC,
     &           .TRUE.)
      DO JSE=1,NTCPEC2
        PSPAC((NFLEVG+1)*(NFLEVG+1),JSE)=ZSPEC(JSE)
      ENDDO        

!*

      DO JLEV=1,NFLEVG

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CSB.PARDIF.REFL',ZSPEC,
     &             .TRUE.) 
        DO JSE=1,NTCPEC2
          PSPRAB3C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CSB.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAB4C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CSB.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAB6C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NSB.PARDIF.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAB3N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NSB.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAB4N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NSB.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAB6N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.PARALL.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT1C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.PARDIF.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT2C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.PARDIF.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT3C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT4C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CST.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT5C(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.PARALL.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT1N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.PARDIF.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT2N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.PARDIF.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT3N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.DIFFUS.TRANS',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT4N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'NST.DIFFUS.REFL',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPRAT5N(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

        CALL FACILE(IREP,NTCSR,'S',JLEV,'CLOUD.CORRECTION',ZSPEC,
     &             .TRUE.)
        DO JSE=1,NTCPEC2
          PSPCOR(JLEV,JSE)=ZSPEC(JSE)
        ENDDO

      ENDDO

!     Security writting

      WRITE(0,*) 'PSPRAB4C - coeficients for simpl.rad.scheme'
      WRITE(0,*) 'NFLSUR=1'
      WRITE(0,*) (PSPRAB4C(1,JK),JK=1,NTCPEC2)

!*       1.4   CLOSE FILE
      CALL FAIRME(IREP,NTCSR,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPECTC
