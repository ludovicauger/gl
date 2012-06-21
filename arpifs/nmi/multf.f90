      SUBROUTINE MULTF(PVEC,PFP,PFQ,PROD,KM)

!**** *MULTF* - MULTIPLY "PVEC" BY IMPLICIT OPERATOR "F"

!     PURPOSE. - TO MULTIPLY "PVEC" BY OPERATOR "F" OF IMPLICIT NMI
!     --------   SCHEME. PVEC IS FIRST PUT IN A "SPECTRAL" ORGANIZATION
!                (WHERE F IS TRIDIAGONAL). PVEC IS THEN MULTIPLIED BY THE
!                SUBDIAGONAL (PFP) AND THE SUPERDIAGONAL (PFQ). THE PRODUCT
!                "PROD" IS FINALLY SET UP BACK IN IMPLICIT ORGANIZATION.

!**   INTERFACE.
!     ----------
!        *CALL* *MULTF(PVEC,PFP,PFQ,PROD,KM)

!        EXPLICIT ARGUMENTS :  PVEC  - ARRAY (IMPLICIT NMI)   /
!        --------------------  PFP   - SUBDIAGONAL   OF "F"   / INPUT
!                              PFQ   - SUPERDIAGONAL OF "F"   /
!                              PROD  - PRODUCT (IMPLICIT NMI) : OUTPUT
!                              KM    - WAVE NUMBER              INPUT

!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.   NONE.
!     ----------

!     AUTHOR.
!     -------
!        PASCAL MARQUET                     *METEO FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-12-15
!        LARS ISAKSEN : 94-11-11 Data structures organized for fixed km
!        LARS ISAKSEN : 95-06-06 Change interface to PFP and PFQ
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NCMAX

      IMPLICIT LOGICAL(L)
      REAL PVEC(2*(NCMAX+1-KM)),PFP(KM:NCMAX),PFQ(KM:NCMAX), 
     &     PROD(2*(NCMAX+1-KM))
      REAL  ZW1(2*(NCMAX+1-KM)),ZW2(2*(NCMAX+1-KM))

!     ------------------------------------------------------------------

!*       1.    COPY FROM "IMPLICIT NMI" TO "SPECTRAL"
!              ---------------------------------------


      IJ= 0

!*    1.1  STORING IN THE REAL PART OF ZW1 : SAME PARITY (loop 112)
!*         AND THEN OPPOSITE PARITY (loop 114, if KM is not NCMAX)
      IF(KM.NE.0) THEN
        DO JN=KM,NCMAX,2
          IJ=IJ+1
          ZW1(JN+1-KM) = PVEC(IJ)
        ENDDO
        IF(KM.NE.NCMAX) THEN
          DO JN=KM+1,NCMAX,2
            IJ=IJ+1
            ZW1(JN+1-KM) = PVEC(IJ)
          ENDDO
        ENDIF

!*    1.2  STORING IN IMAGINARY PART OF ZW1 : SAME PARITY (loop 122)
!*         AND THEN OPPOSITE PARITY (loop 124 if KM is not NCMAX)
        DO JN=KM,NCMAX,2
          IJ=IJ+1
          ZW1(NCMAX+1-KM+JN+1-KM) = PVEC(IJ)
        ENDDO
        IF(KM.NE.NCMAX) THEN
          DO JN=KM+1,NCMAX,2
            IJ=IJ+1
            ZW1(NCMAX+1-KM+JN+1-KM) = PVEC(IJ)
          ENDDO
        ENDIF
      ELSE

!*    1.3  SPECIAL CASE " KM=0 " : EVEN PARITY (loop 132)
!*         AND THEN ODD PARITY (loop 134)
        DO JN=0,NCMAX,2
          IJ=IJ+1
          ZW1(JN+1-KM) = PVEC(IJ)
        ENDDO
        DO JN=1,NCMAX,2
          IJ=IJ+1
          ZW1(JN+1-KM) = PVEC(IJ)
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

!*       2.    MULTIPLY BY "F" = "PFP,PFQ"
!              -------------------------


!*    2.1  SPECIAL CASES "JN=0" AND "ABS(JN)=KM=NCMAX" :
      IF (KM.EQ.0) ZW2(1) = 0.
      IF (KM.EQ.NCMAX) THEN
        ZW2(1) = 0.
        ZW2(2) = 0.
      ENDIF

!*    2.2  OTHER CASES "JN=NCMAX" :
      IF (KM.EQ.0) THEN
        ZW2(NCMAX+1) = PFP(NCMAX) * ZW1(NCMAX)
      ELSEIF (KM.GE.1.AND.KM.LE.NCMAX-1) THEN
        ZW2(NCMAX+1-KM) = PFP(NCMAX) * ZW1(NCMAX-KM)
        ZW2(2*(NCMAX+1-KM)) =
     &         PFP(NCMAX) * ZW1(2*(NCMAX+1-KM)-1)
      ENDIF


!*    2.3  CASES "KM=JN" OR "KM=-JN" :
      IF (KM.GE.1.AND.KM.LE.NCMAX-1) THEN
        ZW2(1) = PFQ(KM) * ZW1(2)
        ZW2(NCMAX-KM+2) = PFQ(KM) * ZW1(NCMAX+1-KM+2)
      ENDIF

!*    2.4  GENERAL CASE :
      IF (KM.EQ.0) THEN
        DO JN=1,NCMAX-1
          ZW2(JN+1) =
     &     PFP(JN) * ZW1(JN)
     &     + PFQ(JN) * ZW1(JN+2)
        ENDDO
      ELSE
        DO JN=KM+1,NCMAX-1
          ZW2(JN+1-KM) =
     &     PFP(JN) * ZW1(JN-KM)
     &     + PFQ(JN) * ZW1(JN+2-KM)
          ZW2(NCMAX+1-KM+JN+1-KM) =
     &     PFP(JN) * ZW1(NCMAX+1-KM+JN+1-KM-1)
     &     + PFQ(JN) * ZW1(NCMAX+1-KM+JN+1-KM+1)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       3.    COPY FROM "SPECTRAL" TO "IMPLICIT NMI"
!              ---------------------------------------


      IJ= 0

!*    3.1  SAME PARITY (loop 312) AND
!*         THEN OPPOSITE PARITY (loop 314, if KM is not NCMAX)
      IF(KM.NE.0) THEN
        DO JN=KM,NCMAX,2
          IJ=IJ+1
          PROD(IJ) = ZW2(JN+1-KM)
        ENDDO
        IF(KM.NE.NCMAX) THEN
          DO JN=KM+1,NCMAX,2
            IJ=IJ+1
            PROD(IJ) = ZW2(JN+1-KM)
          ENDDO
        ENDIF

!*    3.2  SAME PARITY (loop 322)
!*           AND THEN OPPOSITE PARITY (loop 324 if KM is not NCMAX)
        DO JN=KM,NCMAX,2
          IJ=IJ+1
          PROD(IJ) = ZW2(NCMAX+1-KM+JN+1-KM)
        ENDDO
        IF(KM.NE.NCMAX) THEN
          DO JN=KM+1,NCMAX,2
            IJ=IJ+1
            PROD(IJ) = ZW2(NCMAX+1-KM+JN+1-KM)
          ENDDO
        ENDIF
      ELSE

!*    3.3  SPECIAL CASE " KM=0 " : EVEN PARITY (loop 332)
!          AND THEN ODD PARITY (loop 334)
        DO JN=0,NCMAX,2
          IJ=IJ+1
          PROD(IJ) = ZW2(JN+1)
        ENDDO
        DO JN=1,NCMAX,2
          IJ=IJ+1
          PROD(IJ) = ZW2(JN+1)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MULTF
