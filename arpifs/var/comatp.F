      SUBROUTINE COMATP(CDPAR,KDLEN,KDLEV,KOBS,KOBSTYPE,KCOUNT
     &                 ,PO,PCOR)

!**** *COMATP* - COMPUTE THE INVERSE OF THE OBSERVATION ERROR CORRELATION
!                MATRIX

!      PATRICK MOLL         DMN

!     PURPOSE
!     -------

!        THE AIM OF THIS ROUTINE IS TO SET UP THE OBSERVATION
!     ERROR CORRELATION MATRIX. THE MATRIX IS NOT INVERTED BECAUSE
!     THAT IS NOT NEEDED FOR JO-CALCULATION.

!**   INTERFACE
!     ---------

!        CALL COMATP(CDPAR,KDLEN,KDLEV,KOBS,KOBSTYPE,KCOUNT
!    &              ,PO,PCOR)
!     WHERE CDPAR   = VARIABLE
!           KDLEN  = MAX NUMBER OF OBSERVATIONS IN A SET
!           KDLEV  = MAX NUMBER OF LEVELS IN A TEMP
!           KOBS    = NUMBER (NUMERO) OF THE OBS TO BE TREATED
!           KOBSTYPE= OBS. TYPE
!           KCOUNT  = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS TO BE TREATED
!           PO      = PRESSURES OF OBSERVATIONS
!           PCOR    = OBSERVATION ERROR CORRELATION MATRIX


!**   METHOD
!     ------
!     STATEMENT FUNCTIONS ARE USED FOR THE VERTICAL CORRELATION
!     FUNCTIONS


!     MODIFICATIONS
!     -------------

!     P. MOLL  90-06-25
!     P. MOLL  90-07-02
!     P. MOLL  90-09-11
!     D. VASILJEVIC 90-11-20
!     D. VASILJEVIC 90-01-30
!     E. ANDERSSON  97-11-05 : Remove un-used features, often
!          incompatible with VarQC. Don't invert.

!     ------------------------------------------------------------------


      USE YOMCOCTP , ONLY : NTEMP
      USE YOMEROB  , ONLY : RCXR     ,RCZRCOR
      USE YOMCOSJO , ONLY : RRSZPART

      IMPLICIT NONE

      CHARACTER, INTENT(IN) :: CDPAR*(*)
      INTEGER,   INTENT(IN) :: KOBS,KOBSTYPE,KDLEN,KDLEV
      INTEGER,   INTENT(IN),  DIMENSION(KDLEN)       :: KCOUNT
      REAL,      INTENT(IN),  DIMENSION(KDLEN,KDLEV) :: PO
      REAL,      INTENT(OUT), DIMENSION(KDLEV,KDLEV) :: PCOR

! LOCAL VARIABLES
      REAL ZCORUU,ZCORTT,ZCORHH,ZCORZZ,ZCORCC,ZCORLW
     &    ,ZCORPP,ZCORQQ,SORZTR,SZRCOR,P1,P2,PL
      INTEGER IC
      INTEGER J1,J2,J
!*
!     ------------------------------------------------------------------

!        0.       TEMPORARY CORRELATION FUNCTIONS
!                 --------------------------------

      ZCORUU(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORTT(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORHH(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORZZ(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORCC(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORLW(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORPP(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORQQ(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      SORZTR(PL)=(((((RCXR(7)*PL + RCXR(6) )*PL + RCXR(5) )*PL +
     &          RCXR(4) )*PL + RCXR(3) )*PL + RCXR(2) )*PL + RCXR(1)
      SZRCOR(P1,P2)= EXP(-RCZRCOR(1)*(SORZTR(LOG(P1))-
     &                                SORZTR(LOG(P2)))**2 )
!*
!     ------------------------------------------------------------------

!        1.       INITIALISATION
!                 --------------

!*          1.0   PRESET
      IC=KCOUNT(KOBS)
!*
!     ------------------------------------------------------------------

!        2.        SET UP CORRELATION MATRIX
!                  -------------------------

!*          2.1   U-U/V-V CORRELATIONS
      IF(CDPAR.EQ.'U' .OR. CDPAR.EQ.'V') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORUU(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO

!*          2.2   T-T CORRELATIONS
      ELSEIF(CDPAR.EQ.'T') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORTT(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO

!*          2.2   H-H CORRELATIONS
      ELSEIF(CDPAR.EQ.'H') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORHH(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO

!*          2.2   Z-Z CORRELATIONS
      ELSEIF(CDPAR.EQ.'Z') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            IF(KOBSTYPE.EQ.NTEMP) THEN
              PCOR(J1,J2)=RRSZPART*SZRCOR(PO(KOBS,J1),PO(KOBS,J2))
              PCOR(J2,J1)=PCOR(J1,J2)
            ELSE
              PCOR(J1,J2)=ZCORZZ(PO(KOBS,J1),PO(KOBS,J2))
              PCOR(J2,J1)=PCOR(J1,J2)
            ENDIF
          ENDDO
        ENDDO

!*          2.2   P-P CORRELATIONS
      ELSEIF(CDPAR.EQ.'P') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORPP(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO

!*          2.2   Q-Q CORRELATIONS
      ELSEIF(CDPAR.EQ.'Q') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORQQ(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO

!*          2.2   CLW-CLW CORRELATIONS
      ELSEIF(CDPAR.EQ.'CLW') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORLW(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO

!*          2.2   C-C CORRELATIONS
      ELSEIF(CDPAR.EQ.'CC') THEN
        DO J1=2,IC
          DO J2=1,J1-1
            PCOR(J1,J2)=ZCORCC(PO(KOBS,J1),PO(KOBS,J2))
            PCOR(J2,J1)=PCOR(J1,J2)
          ENDDO
        ENDDO
      ENDIF

      DO J=1,IC
        PCOR(J,J)=1.
      ENDDO
 
      RETURN
      END SUBROUTINE COMATP
