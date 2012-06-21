C*
C     ------------------------------------------------------------------
#ifdef DOC
C     TANGENT LINEAR OF THERMODYNAMICAL FUNCTIONS .
C
C     Pressure of water vapour at saturation
C        INPUT : PTARG = TEMPERATURE PERTURBATION
C                PTARG5 = TRAJECTORY TEMPERATURE
C                PALFATL= TL OF THE ALFA OPERATOR
#endif
C
      FESW(PTARG) = R2ES * EXP(R3LES*(PTARG-RTT)/(PTARG-R4LES))
      FESI(PTARG) = R2ES * EXP(R3IES*(PTARG-RTT)/(PTARG-R4IES))
C
      FESWTL(PTARG,PTARG5) = R3LES*(RTT-R4LES)/(PTARG5-R4LES)**2 *
     S                       PTARG * FESW(PTARG5)
      FESITL(PTARG,PTARG5) = R3IES*(RTT-R4IES)/(PTARG5-R4IES)**2 *
     S                       PTARG * FESI(PTARG5)
      FOEEWMTL(PTARG,PTARG5,PALFATL) =
     S                   FOEALFA(PTARG5)*FESWTL(PTARG,PTARG5) +
     S                   FESW(PTARG5)*PALFATL +
     S                   (1.-FOEALFA(PTARG5))*FESITL(PTARG,PTARG5) -
     S                   FESI(PTARG5)*PALFATL
C
