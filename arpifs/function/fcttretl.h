!*
!     ------------------------------------------------------------------
#ifdef DOC
!     TANGENT LINEAR OF THERMODYNAMICAL FUNCTIONS .

!     Pressure of water vapour at saturation
!        INPUT : PTARET = TEMPERATURE PERTURBATION
!                PTARE5 = TRAJECTORY TEMPERATURE
!                PALFATL= TL OF THE ALFA OPERATOR
#endif
      REAL FESW,FESI,FESWTL,FESITL,FOEEWMTL
      REAL PTARET,PTARE5,PALFATL

      FESW(PTARET) = R2ES * EXP(R3LES*(PTARET-RTT)/(PTARET-R4LES))
      FESI(PTARET) = R2ES * EXP(R3IES*(PTARET-RTT)/(PTARET-R4IES))

      FESWTL(PTARET,PTARE5) = R3LES*(RTT-R4LES)/(PTARE5-R4LES)**2 *
     &                       PTARET * FESW(PTARE5)
      FESITL(PTARET,PTARE5) = R3IES*(RTT-R4IES)/(PTARE5-R4IES)**2 *
     &                       PTARET * FESI(PTARE5)
      FOEEWMTL(PTARET,PTARE5,PALFATL) =
     &                   FOEALFA(PTARE5)*FESWTL(PTARET,PTARE5) +
     &                   FESW(PTARE5)*PALFATL +
     &                   (1.-FOEALFA(PTARE5))*FESITL(PTARET,PTARE5) -
     &                   FESI(PTARE5)*PALFATL

