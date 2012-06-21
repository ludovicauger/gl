      SUBROUTINE LTPOLS(KFIELD,KTYPE,PIA,PNPV,PSPV)

!**** *LTPOLS* - Legendre transform for scalar fields at poles

!     Purpose.
!     --------
!        Compute the polar values for scalar fields.

!**   Interface.
!     ----------
!        CALL LTPOLS(KFIELD,KTYPE,PIA,PNPV,PSPV)

!        Explicit arguments :  KFIELD - number of fields
!        --------------------  KTYPE  - KTYPE=1 : scalar field
!                                     - KTYPE=2 : east-west derivative
!                                     - KTYPE=3 : north-south derivaive
!                              PIA    - spectral field
!                              PNPV   - values at north pole    (output)
!                              PSPV   - values at south pole    (output)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        Note de travail "ARPEGE" No 22 p 9
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NSMAX    ,NLEI1
      USE YOMCST   , ONLY : R1SA

      IMPLICIT LOGICAL (L)
      REAL PIA(NLEI1,2*KFIELD)
      REAL PNPV(2*KFIELD),  PSPV(2*KFIELD)
      REAL ZSV (2*KFIELD),  ZAV (2*KFIELD)


      RPN0(KN)=SQRT(2.*REAL(KN)+1.)
      RSQNNP1(KN)=SQRT(REAL(KN)*(REAL(KN)+1.0))

!     ------------------------------------------------------------------

!*       1.    BASIC FIELDS
!              -------------
      IF(KTYPE.EQ.1) THEN

!*       1.1       SYMMETRIC PART
        DO JLEV=1,KFIELD
          ZS=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=0,NSMAX,2
            IJN=NSMAX+3-JN
            ZS=ZS+RPN0(JN)*PIA(IJN,IR)
          ENDDO
          ZSV(IR)=ZS
          ZSV(II)=0.0
        ENDDO

!*       1.2       ANTISYMMETRIC PART
        DO JLEV=1,KFIELD
          ZA=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=1,NSMAX,2
            IJN=NSMAX+3-JN
            ZA=ZA+RPN0(JN)*PIA(IJN,IR)
          ENDDO
          ZAV(IR)=ZA
          ZAV(II)=0.0
        ENDDO

!     ------------------------------------------------------------------

!*       2.    EAST WEST DERIVATIVES.
!              ----------------------
      ELSEIF(KTYPE.EQ.2) THEN

!*       2.1       SYMMETRIC PART
        DO JLEV=1,KFIELD
          ZSR=0.0
          ZSI=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=2,NSMAX,2
            IJN=NSMAX+3-JN
            ZSR=ZSR-0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,II)
            ZSI=ZSI+0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,IR)
          ENDDO
          ZSV(IR)=ZSR*R1SA
          ZSV(II)=ZSI*R1SA
        ENDDO

!*       2.2       ANTISYMMETRIC PART
        DO JLEV=1,KFIELD
          ZAR=0.0
          ZAI=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=1,NSMAX,2
            IJN=NSMAX+3-JN
            ZAR=ZAR-0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,II)
            ZAI=ZAI+0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,IR)
          ENDDO
          ZAV(IR)=ZAR*R1SA
          ZAV(II)=ZAI*R1SA
        ENDDO


!     ------------------------------------------------------------------

!*       3.    NORTH-SOUTH DERIVATIVES.
!              ------------------------
      ELSEIF(KTYPE.EQ.3) THEN

!*       3.1       SYMMETRIC PART
        DO JLEV=1,KFIELD
          ZSR=0.0
          ZSI=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=1,NSMAX,2
            IJN=NSMAX+3-JN
            ZSR=ZSR-0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,IR)
            ZSI=ZSI-0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,II)
          ENDDO
          ZSV(IR)=ZSR*R1SA
          ZSV(II)=ZSI*R1SA
        ENDDO

!*       3.2       ANTISYMMETRIC PART
        DO JLEV=1,KFIELD
          ZAR=0.0
          ZAI=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=2,NSMAX,2
            IJN=NSMAX+3-JN
            ZAR=ZAR-0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,IR)
            ZAI=ZAI-0.5*RPN0(JN)*RSQNNP1(JN)*PIA(IJN,II)
          ENDDO
          ZAV(IR)=ZAR*R1SA
          ZAV(II)=ZAI*R1SA
        ENDDO
      ELSE
        CALL ABOR1(' LTPOLS - UNKNOWN CONFIGURATION ')
      ENDIF

!     ------------------------------------------------------------------

!*       4.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------
      DO JFLD=1,2*KFIELD
        PNPV(JFLD)=ZSV(JFLD)+ZAV(JFLD)
        PSPV(JFLD)=ZSV(JFLD)-ZAV(JFLD)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTPOLS

