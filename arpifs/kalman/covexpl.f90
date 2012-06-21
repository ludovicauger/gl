      SUBROUTINE COVEXPL

!**** *COVEXPL*  - Explicit method to predict covariances

!     Purpose.
!     --------
!           Half-cost but memory demanding  prediction step

!**   Interface.
!     ----------
!        *CALL* *COVEXPL

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix with predicted covariances

!     Method.
!     -------
!        1. Build the propagator in NVADIMxNVADIM space
!        2. Matrix multiply RCOVK on the left and on the right

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-xx-xx Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,RCOVK
      USE YOMCST   , ONLY : R
      USE YOMCAIN  , ONLY : CAIN     ,CAININ

      IMPLICIT LOGICAL(L)
      REAL ZRES(NVADIM,NVADIM),ZINT(NVADIM)

!*    1. Computations.
!        -------------

      WRITE(NULOUT,*) 'SUBROUTINE COVEXPL : EXPLICIT METHOD FOR'
      WRITE(NULOUT,*) '  COVARIANCE EVOLUTION.'
      WRITE(NULOUT,*) 'NVADIM=',NVADIM,' INTEGRATIONS WILL BE'
      WRITE(NULOUT,*) 'PERFORMED.'
      WRITE(NULOUT,*) 'The output will be trashed into NULUSR5 during'
      WRITE(NULOUT,*) 'the integrations.'

!*     2. Compute the propagator matrix R in ZRES

      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) 'BUILDING THE EXPLICIT CNT3TL MATRIX:'
      DO J1=1,NVADIM
        IF ((10*(J1/10).EQ.J1).OR.(J1.LT.5).OR.(J1.GT.NVADIM-5))
     &   WRITE(NULOUT,*) '   Integration no.',J1
!       Build the J2-th vector of the canonical basis
        DO J2=1,NVADIM
          VBZX(J2)=0.
        ENDDO
        VBZX(J1)=1.
!       Integrate it
        CALL CAIN (VBZX)
        IULOUT=NULOUT
        NULOUT=NULUSR5
        CALL CNT3TL
        REWIND(NULUSR5)
        NULOUT=IULOUT
        CALL CAININ (VBZX)
!       Store the result in columns of ZRES
        DO J2=1,NVADIM
          ZRES(J2,J1)=VBZX(J2)
        ENDDO
      ENDDO
      WRITE(NULOUT,*) 'PROPAGATOR MATRIX GENERATION OK.'

!*     3. Compute R.Po.Rt

      WRITE(NULOUT,*) ' MATRIX MULTIPLICATIONS :'
!       MXMA is not used to avoid the definition of a third matrix

!         3.1 Compute R.Po into RCOVK by columns

      WRITE(NULOUT,*) '   COMPUTING R.Po...'
      DO J1=1,NVADIM
        DO J2=1,NVADIM
          ZINT(J2)=0.
          DO J3=1,NVADIM
            ZINT(J2)=ZINT(J2)+ZRES(J2,J3)*RCOVK(J3,J1)
          ENDDO
        ENDDO
        DO J2=1,NVADIM
          RCOVK(J2,J1)=ZINT(J2)
        ENDDO
      ENDDO

!         3.2 Compute R.(R.Po)t into RCOVK by lines

      WRITE(NULOUT,*) '   COMPUTING R.(R.Po)t...'
      DO J1=1,NVADIM
        DO J2=1,NVADIM
          ZINT(J2)=0.
          DO J3=1,NVADIM
            ZINT(J2)=ZINT(J2)+ZRES(J2,J3)*RCOVK(J1,J3)
          ENDDO
        ENDDO
        DO J2=1,NVADIM
          RCOVK(J1,J2)=ZINT(J2)
        ENDDO
      ENDDO

      WRITE(NULOUT,*) 'COVARIANCES INTEGRATION IS OK.'
      WRITE(NULOUT,*) ' '

      RETURN
      END SUBROUTINE COVEXPL
