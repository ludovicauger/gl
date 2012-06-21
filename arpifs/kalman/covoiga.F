      SUBROUTINE COVOIGA(KOBTODO,POBOB,PXOB,KOBRA,PINC)

!**** *COVOIGA*  - Compute one line of the gain matrix in gdpt space

!     Purpose.
!     --------
!           Kalman filtering with pseudo-operational OI assimilation

!**   Interface.
!     ----------
!        *CALL* *COVOIGA(KOBTODO: input)

!     Explicit arguments :
!     --------------------
!       Input :
!        KOBTODO number of observations to process
!        POBOB(NOBPAC,NOBPAC) = HPHt matrix
!        PXOB(NOBPAC) = Xth-line of PHt matrix
!        KOBRA(NOBPAC) = index of obs in global obs vector
!       Output :
!        PINC increment on the model parameter at hand


!     Implicit arguments :
!     --------------------
!        input : VKAH observation operator, VKAR obs covariances (YOMCVA)
!                LOIGA debugging switch
!        output : 1 line of K.(SR) on disk (NOBPAC real, NOBPAC integer)
!                   on unit NULUSR5 (SR is the square root of R)
!                 1 line of KH on disk (NVADIM real) - unit NULUSR2

!     Method.
!     -------
!      Computes: VKWEI=(RCOVK* VKAH)/(VKAR+VKAH*RCOVK* VKAH)
!      1. compute and invert (HPHt+R)
!      2. compute line i of gain matrix Ki=Eit.PHt(HPHt+R)-1
!      3. analyse i-th parameter of the basic state
!      4. compute line i of KH matrix, write it
!      5. compute line i of K.SR (squroot of R) matrix, write it
!         without scattering

!     Externals.
!     ----------
!        MXMA   MINV

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-01-11
!     ----------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,VBZX     ,VKAH     ,
     &            VKAR     ,VKAZ
      USE YOMKAL   , ONLY : LVERBAN  ,LOIGA

      IMPLICIT LOGICAL(L)
      INTEGER KOBTODO,KOBRA(NOBPAC)
      REAL POBOB(NOBPAC,NOBPAC),PXOB(NOBPAC)
      REAL ZTRA(2*NOBPAC),ZMAT(NOBPAC,NOBPAC),ZKWEI(NOBPAC)

!*      1. Compute (HPHt+R)-1
!          ------------------

      IF(LOIGA) THEN
        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'On input to covoiga :'
        WRITE(NULOUT,*) 'PXOB =',(PXOB(JJ),JJ=1,NOBPAC)
        WRITE(NULOUT,*) 'POBOB ='
        DO JJ=1,NOBPAC
          WRITE(NULOUT,102) (POBOB(JJ,JK),JK=1,NOBPAC)
102       FORMAT(8F10.2)
        ENDDO
        WRITE(NULOUT,*) 'vkar=',(VKAR(JJ,JJ),JJ=1,NOBPAC)
        WRITE(NULOUT,*) 'Computing the weight matrix...'
      ENDIF

      DO J1=1,NOBPAC
        DO J2=1,NOBPAC
          ZMAT(J1,J2)=POBOB(J1,J2)+VKAR(J1,J2)
        ENDDO
      ENDDO
!       Security
      IF (KOBTODO.LT.NOBPAC) THEN
        DO J1=KOBTODO+1,NOBPAC
          ZMAT(J1,J1)=1.
        ENDDO
      ENDIF

!*      2. Compute line to assimilate z500:Ki=(Eit.P.H)t(HPHt+R)-1
!          ---------------------------------------------------------

      IF(LOIGA) THEN
        WRITE(NULOUT,*) 'Matrix to invert :'
        DO JJ=1,NOBPAC
          WRITE(NULOUT,202) (ZMAT(JJ,JK),JK=1,NOBPAC)
202       FORMAT(8F10.2)
        ENDDO
      ENDIF

      ZEPS=100.*TINY(ZZZ)
      ZDET=0.
      CALL MINV(ZMAT,NOBPAC,NOBPAC,ZTRA,ZDET,ZEPS,0,1)
!       Security
      IF (KOBTODO.LT.NOBPAC) THEN
        DO J1=KOBTODO+1,NOBPAC
          DO J2=1,NOBPAC
            ZMAT(J2,J1)=0.
            ZMAT(J1,J2)=0.
          ENDDO
        ENDDO
      ENDIF

      IF(LOIGA)THEN
        WRITE(NULOUT,*) 'Pseudo-inverted matrix :'
        DO JJ=1,NOBPAC
          WRITE(NULOUT,204) (ZMAT(JJ,JK),JK=1,NOBPAC)
204       FORMAT(8F10.2)
        ENDDO
      ENDIF

!       Compute ((HPHt+R)-1t.(EitPHt)t)t
      CALL MXVA(ZMAT,1,NOBPAC,PXOB,1,ZKWEI,1,NOBPAC,NOBPAC)

      IF(LOIGA) THEN
        WRITE(NULOUT,*) 'gain matrix :'
        WRITE(NULOUT,204) (ZKWEI(JJ),JJ=1,NOBPAC)
      ENDIF

!*      3. Compute increment on the model parameter
!          ----------------------------------------

      PINC=0.
      DO JJ=1,KOBTODO
        PINC=PINC+ZKWEI(JJ)*VKAZ(JJ)
        IF(LOIGA) WRITE(NULOUT,*) ' increment : obs no.',JJ,
     &   '  inno=',VKAZ(JJ),' increm=',ZKWEI(JJ)*VKAZ(JJ)
      ENDDO
      IF(LVERBAN) WRITE(NULOUT,*) 'total increm=',PINC

!*       4. Compute KH matrix line
!           ----------------------

!     Nota Bene : the dimensions of KH are NDLONxNDGL lines,NVADIM cols
      CALL MXVA(VKAH,NOBPAC,1,ZKWEI,1,VBZX,1,NVADIM,NOBPAC)
      WRITE(NULUSR2) VBZX

!*      5. Compute line of K.SR matrix in sparse form
!          ------------------------------------------

      DO JJ=1,KOBTODO
!       multiply ZKWEI by square root of VKAR
!       Here VKAR is assumed to be diagonal
        IF(VKAR(JJ,JJ).LT.0.)
     &   CALL ABOR1(' OBS ERROR VARIANCE IS NEGATIVE IN VKAR !')
        IF(VKAR(JJ,JJ).LT.1.E-50) THEN
          ZKWEI(JJ)=0.
        ELSE
          ZKWEI(JJ)=ZKWEI(JJ)*SQRT(VKAR(JJ,JJ))
        ENDIF
      ENDDO
!       Security
      IF(KOBTODO.LT.NOBPAC) THEN
        DO JJ=KOBTODO+1,NOBPAC
          ZKWEI(JJ)=0.
          KOBRA(JJ)=0
        ENDDO
      ENDIF

!       Write on disk: NOBPAC values, NOBPAC indices in obs space
!       This is more efficient than scattering the coeffs into line
!       of length JPXWAG(see PARDIMO) because K is sparse.

      WRITE(NULUSR5) KOBTODO,ZKWEI,KOBRA

      RETURN
      END SUBROUTINE COVOIGA
