      SUBROUTINE LTPOLV(KFIELD,KTYPE,PVOR,PDIV,PNPU,PSPU,PNPV,PSPV)

!**** *LTPOLV* - Legendre transform for vector fields at poles

!     Purpose.
!     --------
!        Compute the polar values for u and v fields and their
!        east-west derivatives.

!**   Interface.
!     ----------
!        CALL LTPOLV(..)

!        Explicit arguments :  KFIELD - number of fields
!        --------------------  KTYPE  - KTYPE=1 : u and v              (KM=1)
!                                     - KTYPE=2 : east-west derivative (KM=0)
!                                     - KTYPE=3 : north-south derivaive (KM=3)
!                              PVOR   - spectral vorticity field
!                              PDIV   - spectral divergence field
!                              PNPU   - north pole value - u
!                              PSPU   - south pole value - u
!                              PNPV   - north pole value - v
!                              PSPV   - south pole value - v

!        Implicit arguments :  R1SA (YOMCST) - 1./a
!        --------------------

!     Method.     See documentaion.
!     -------

!     Externals.   LTPOLS - computations for scalars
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
      USE YOMLAP   , ONLY : RLAPIN

      IMPLICIT LOGICAL (L)
      REAL PVOR(NLEI1,2*KFIELD),PDIV(NLEI1,2*KFIELD)
      REAL PNPU(2*KFIELD),  PSPU(2*KFIELD)
      REAL PNPV(2*KFIELD),  PSPV(2*KFIELD)
      REAL ZSU(2*KFIELD),  ZAU(2*KFIELD)
      REAL ZSV(2*KFIELD),  ZAV(2*KFIELD)
      RPN0(KN)=SQRT(2.*REAL(KN)+1.)
      RSQNNP1(KN)=SQRT(REAL(KN)*(REAL(KN)+1.0))

!     ------------------------------------------------------------------

!*       1.    COMPUTE U AND V.
!              ----------------

      IF(KTYPE.EQ.1) THEN

!*       1.1       EVEN PART
        DO JLEV=1,KFIELD
          ZSR=0.0
          ZSI=0.0
          ZAR=0.0
          ZAI=0.0
          IR=2*(JLEV-1)+1
          II=IR+1
          DO JN=2,NSMAX,2
            IJN=NSMAX+3-JN
            ZSR=ZSR-0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PDIV(IJN,II)
            ZSI=ZSI+0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PDIV(IJN,IR)
            ZAR=ZAR+0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PVOR(IJN,IR)
            ZAI=ZAI+0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PVOR(IJN,II)
          ENDDO

!*       1.2       ODD PART
          DO JN=1,NSMAX,2
            IJN=NSMAX+3-JN
            ZAR=ZAR-0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PDIV(IJN,II)
            ZAI=ZAI+0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PDIV(IJN,IR)
            ZSR=ZSR+0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PVOR(IJN,IR)
            ZSI=ZSI+0.5*RPN0(JN)*RSQNNP1(JN)*RLAPIN(JN)*PVOR(IJN,II)
          ENDDO
          ZAU(IR)=ZAR *R1SA
          ZAU(II)=ZAI *R1SA
          ZSU(IR)=ZSR *R1SA
          ZSU(II)=ZSI *R1SA
          ZAV(IR)=-ZSI*R1SA
          ZAV(II)= ZSR*R1SA
          ZSV(IR)=-ZAI*R1SA
          ZSV(II)= ZAR*R1SA
        ENDDO

!*       1.3   RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.

        DO JFLD=1,2*KFIELD
          PNPU(JFLD)=ZSU(JFLD)+ZAU(JFLD)
          PSPU(JFLD)=ZSU(JFLD)-ZAU(JFLD)
          PNPV(JFLD)=ZSV(JFLD)+ZAV(JFLD)
          PSPV(JFLD)=ZSV(JFLD)-ZAV(JFLD)
        ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTE U AND V MERIDIONAL DERIVATIVE.
!              --------------------------------------

      ELSEIF(KTYPE.EQ.0) THEN

!*       2.1   KM=0 COMPONENT
        CALL LTPOLS(KFIELD,1,PDIV,PNPU,PSPU)
        CALL LTPOLS(KFIELD,1,PVOR,PNPV,PSPV)
        DO JLEV=1,2*KFIELD
          PNPU(JLEV)=PNPU(JLEV)/2.0
          PSPU(JLEV)=PSPU(JLEV)/2.0
          PNPV(JLEV)=PNPV(JLEV)/2.0
          PSPV(JLEV)=PSPV(JLEV)/2.0
        ENDDO

      ELSEIF(KTYPE.EQ.2) THEN

!*       2.1   KM=2 COMPONENT
!                     ****  NOT YET IMPLEMENTED  *****
        DO JLEV=1,2*KFIELD
          PNPU(JLEV)=0.0
          PSPU(JLEV)=0.0
          PNPV(JLEV)=0.0
          PSPV(JLEV)=0.0
        ENDDO
      ELSE
        CALL ABOR1(' LTPOLV - UNKNOWN CONFIGURATION ')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTPOLV
