      SUBROUTINE ML2FL ( ILGSET, KM, PM, PTM, PQM, PQLM,
     .                   KF, PF, PTF, PQF, PQLF, PQLSF,
     .                   PQSATF, PRHF, 
     .                   KCTF, KCBF, KLAST, LDCL,
     .                   PTPWM, PTPWF, PCLWM, PCLWF )
C
C Author: L.Phalippou 02/06/95
C Revised: 12/02/96 Bug fixes
C Elisabeth Gerard 15/01/98 Bug fix (LDCL=.T. if PCLWF>1.E-20) 
C Elisabeth Gerard 28/07/98 Vectorisation
C M Hamrud 9/10/00 Remove ZQLM as it is useless and causes out of bounds
C (wrongly dimensioned)
C
C Model levels to fixed levels
C
C  Inputs:
C     KM : NUMBER OF (MODEL) LEVELS
C     PM : PRESSURE PROFILE (hPa)
C     PTM : TEMPERATURE PROFILE (K)
C     PQM : SPECIFIC HUMIDITY (KG/KG)
C     PQLM : SPECIFIC CLOUD LIQUID WATER  (KG/KG)
C     KF : NUMBER OF FIXED LEVELS
C     PF : FIXED PRESSURE LEVELS (hPa)
C
C  OUTPUT:
C     PTF : TEMPERATURE PROFILE (K)
C     PTF : TEMPERATURE PROFILE (K)
C     PQF : SPECIFIC HUMIDITY (KG/KG)
C     PQLF : SPECIFIC CLOUD LIQUID WATER  (KG/KG)
C     PQLSF : CLOUD LIQUID WATER STRUCTURE (M2/KG)
C     PQSATF: SPECIFIC HUMIDITY AT SATURATION (KG/KG)
C     PRHF : RELATIVE HUMIDITY (PERCENT)
C     KCTF : CLOUD TOP INDEX ON FIXED LEVEL
C     KCBF : CLOUD BOTTOM INDEX ON FIXED LEVEL
C     KLAST: LAST SIGNIFICANT INTERPOLATED LEVEL
C     LDCL : CLOUD FLAG (CLOUDY=.TRUE.)
C     PTPWM : INTEGRATED WATER VAPOUR CONTENT ON MODEL LEV (KG/M2)
C     PTPWF : INTEGRATED WATER VAPOUR CONTENT ON FIXED LEV(KG/M2)
C     PCLWM : INTEGRATED CLOUD LIQUID WATER CONTENT ON MODEL LEV (KG/M2)
C     PCLWF : INTEGRATED CLOUD LIQUID WATER CONTENT ON FIXED LEV(KG/M2)
C    
C...................................................................
C     
C
      IMPLICIT NONE
      
      INTEGER NDMAX
      PARAMETER (NDMAX=40)
C      
      REAL PPGRAV
      PARAMETER (PPGRAV=9.8)
C
      INTEGER ILGSET, KM, KF
      INTEGER KCTF(ILGSET), KCBF(ILGSET), KLAST(ILGSET)
      REAL PM(ILGSET,KM), PTM(ILGSET,KM)
      REAL PQM(ILGSET,KM), PQLM(ILGSET,KM)
      REAL PF(KF), PTF(ILGSET,KF) 
      REAL PQF(ILGSET,KF), PQLF(ILGSET,KF), PQLSF(ILGSET,KF)
      REAL PQSATF(ILGSET,KF), PRHF(ILGSET,KF) 
      REAL PTPWM(ILGSET), PTPWF(ILGSET)
      REAL PCLWM(ILGSET), PCLWF(ILGSET)
      LOGICAL LDCL(ILGSET)
C
C  LOCAL:
      INTEGER IOBS
      INTEGER I, J, IBOT, I2, I1
      LOGICAL LLEXDN
C      REAL ZQLM(NDMAX)
      REAL ZCLWBOT, ZDP, ZSUMQ
      REAL ZSUMQL, ZFRAC

C
C...................................................................
C
      IF ( KF.GT.NDMAX) THEN
        WRITE(6,*) 'KF.GT.NDMAX in ML2FL, PROGRAM ABORTS'
        STOP
      ENDIF
C      
      DO IOBS=1,ILGSET
        LLEXDN=.FALSE.
        IBOT=KM
C      
C       Control the humidity of the model
        DO I=1,KM
C         IF (IOBS.EQ.1) THEN
C           WRITE(0,*)'ML2FL ',ILGSET,I,PM(IOBS,I),
C    .      PTM(IOBS,I),PQM(IOBS,I),PQLM(IOBS,I)
C         ENDIF
          IF (PQM(IOBS,I).LT.1.E-12) THEN
            PQM(IOBS,I)=PQM(IOBS,MAX(1,I-1))
          ENDIF  
        ENDDO
C
C       Cloud fraction and liquid/ice can be negative
C       (due to pack-unpack or time interpolation in presat)
          DO I=1,KM
            PQLM(IOBS,I)=MAX(PQLM(IOBS,I),0.)
C            ZQLM(I)=PQLM(IOBS,I)
          ENDDO
C
C       Check if the last model levels are not sampled
        LLEXDN=.FALSE.
        IBOT=KM
        IF (PM(IOBS,KM).GT.PF(KF)) THEN
          LLEXDN=.TRUE.
          DO I=KM,1,-1
            IF (PM(IOBS,I).LT.PF(KF)) THEN
              IBOT=I+1
              GOTO 1000
            ENDIF
          ENDDO
1000      CONTINUE        
        ENDIF
C      
C       Reassign liquid cloud if there is more than 1 level 
C       below the last fixed level
C ** This code block does not do anything useful /MH **
        IF (LLEXDN) THEN
          ZCLWBOT=0.
          IF (IBOT+1.LE.KM) THEN
C           compute the integrated cloud liquid content between
C           IBOT and the surface
            DO I=IBOT,KM-1
              ZCLWBOT=ZCLWBOT+
     .                (PQLM(IOBS,I)+PQLM(IOBS,I+1))*
     .                (PM(IOBS,I+1)-PM(IOBS,I))
            ENDDO
          ENDIF
C         Assign the bottom CLW to the level IBOT
C          IF (ZCLWBOT.GT.0.) THEN 
C            ZQLM(IBOT)=PQLM(IOBS,IBOT)+ZCLWBOT/
C     .                (PM(IOBS,IBOT)-PM(IOBS,IBOT-1))
C          ENDIF
        ENDIF
C
C       Total precipitable water vapour and liquid (model levels)
        ZSUMQ=0.
        ZSUMQL=0.
        DO I=1,KM-1
          ZDP=PM(IOBS,I+1)-PM(IOBS,I)
          ZSUMQ= ZSUMQ +
     .                 (PQM(IOBS,I) +PQM(IOBS,I+1) )*ZDP
          ZSUMQL=ZSUMQL+
     .                 (PQLM(IOBS,I)+PQLM(IOBS,I+1))*ZDP
        ENDDO
C       factor 100. is because 1mB=100Pa
        PTPWM(IOBS)=0.5*100.*ZSUMQ/PPGRAV
        PCLWM(IOBS)=0.5*100.*ZSUMQL/PPGRAV
C      
        KLAST(IOBS)=0
        DO J=1,KF
          IF (PF(J).LE.PM(IOBS,1)) THEN
C           Extrapolation above first model level as iso T, Q and QL=0.
            PTF(IOBS,J) = PTM(IOBS,1)
            PQF(IOBS,J) = PQM(IOBS,1)
            PQLF(IOBS,J)= 0.
          ELSE IF (PF(J).GE.PM(IOBS,KM)) THEN
C           Extrapolation below last model level as iso T,Q and QL=0
            PTF(IOBS,J)= PTM(IOBS,KM)
            PQF(IOBS,J)= PQM(IOBS,KM)
            PQLF(IOBS,J)=0.
          ELSE
C           Linear Interpolation
            DO I=1,KM
              IF (PM(IOBS,I).GT.PF(J)) THEN
                ZFRAC=(PF(J)-PM(IOBS,I-1))/
     .             (PM(IOBS,I)-PM(IOBS,I-1))
                PTF(IOBS,J)= (PTM(IOBS,I)-PTM(IOBS,I-1) )*ZFRAC+
     .                        PTM(IOBS,I-1)
                PQF(IOBS,J)= (PQM(IOBS,I)-PQM(IOBS,I-1) )*ZFRAC+
     .                        PQM(IOBS,I-1)
                PQLF(IOBS,J)=(PQLM(IOBS,I)-PQLM(IOBS,I-1))*ZFRAC+
     .                        PQLM(IOBS,I-1)
                KLAST(IOBS)=J
                GOTO 2000
              ENDIF
            ENDDO
2000        CONTINUE
          ENDIF
        ENDDO        
C        
C       Total precipitable water vapour and liquid (fixed levels)
        ZSUMQ=0.
        ZSUMQL=0.
        DO I=1,KLAST(IOBS)-1
          ZDP=PF(I+1)-PF(I)
          ZSUMQ= ZSUMQ +(PQF(IOBS,I) +PQF(IOBS,I+1) )*ZDP
          ZSUMQL=ZSUMQL+(PQLF(IOBS,I)+PQLF(IOBS,I+1))*ZDP
        ENDDO
C       Add surface layer for TPW
        IF (KLAST(IOBS).LT.KF) THEN
          I1=KLAST(IOBS)
          I2=KLAST(IOBS)+1
          ZSUMQ= ZSUMQ+
     .    ( (PQF(IOBS,I2)-PQF(IOBS,I1))*(PM(IOBS,KM)-PF(I1))/
     .      (PF(I2)-PF(I1))+PQF(IOBS,I1)
     .      + PQF(IOBS,I1)) * (PM(IOBS,KM)-PF(I1))
        ELSE
          I1=KLAST(IOBS)-1
          I2=KLAST(IOBS)
          ZSUMQ= ZSUMQ+
     .    ( (PQF(IOBS,I2)-PQF(IOBS,I1))*(PM(IOBS,KM)-PF(I1))/
     .      (PF(I2)-PF(I1))+PQF(IOBS,I1)
     .      + PQF(IOBS,I2)) * (PM(IOBS,KM)-PF(I2))
        ENDIF
C       factor 100. is because 1mB=100Pa
        PTPWF(IOBS)=0.5*100.*ZSUMQ/PPGRAV
        PCLWF(IOBS)=0.5*100.*ZSUMQL/PPGRAV
C
C       Cloud structure + Rescale the liquid profile
        KCTF(IOBS)=0
        KCBF(IOBS)=0
        LDCL(IOBS)=.FALSE.
        IF (PCLWF(IOBS).GT.1.E-20) THEN
          LDCL(IOBS)=.TRUE.
          DO I=1,KF
            PQLSF(IOBS,I)=PQLF(IOBS,I)/PCLWF(IOBS)
            PQLF(IOBS,I)=PQLSF(IOBS,I)*PCLWM(IOBS)
          ENDDO
C         Cloud top and bottom
          DO I=1,KF
            IF (PQLF(IOBS,I).GT.0.) THEN
              KCTF(IOBS)=I
              GOTO 3000
            ENDIF
          ENDDO
3000      CONTINUE      
          DO I=KF,1,-1
            IF (PQLF(IOBS,I).GT.0.) THEN
              KCBF(IOBS)=I
              GOTO 3100
            ENDIF
          ENDDO      
3100      CONTINUE
C         Check that cloud top and bottom are different (mono level cloud)
C         otherwise assign new cloud top 
C         (this fix is needed to avoid nul derivative see PRFTAU)
          IF (KCTF(IOBS).EQ.KCBF(IOBS)) THEN
            KCTF(IOBS)=KCTF(IOBS)-1
            KCTF(IOBS)=MAX(KCTF(IOBS),1)
          ENDIF
        ENDIF
      ENDDO
C
C     Compute saturated specific Hum and relative humidity
      CALL PSATWAT ( 2, ILGSET, KF, PF, PTF, PQF, PQSATF, PRHF )
C            
C
      RETURN
      END
