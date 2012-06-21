      SUBROUTINE CHKCL ( ILGSET, KL, KLAST, P, PT, PRH, 
     .                   LLCL, PQLS, KCT, KCB )
C

C      Make a cloud structure if needed, i.e. :
C      If no cloud exist in input     
C      If cloud exist but bypass it
C
C    Revision:
C    13/02/96 Cloud must exist at least on 2 levels otherwise KMAT=0
C    16/07/96 Bug correction (never been active) KCT could be LT. 0
C    13/09/96 Bug correction (GRAV was declared integer) and multi
C             layer cloud structure.
C    28/07/98 Vectorization (E.Gerard)
C              
C 
C    INPUT:
C    KL : NUMBER OF LEVELS
C    KLAST : LAST SIGNIFICANT LEVEL
C    P : PRESSURE PROFILE (mB)
C    PT : TEMPERATURE PROFILE (K)
C    PRH : RELATIVE HUMIDITY 
C    LLCL: 
C
C    OUTPUT:
C    PQLS : CLOUD LIQUID WATER STRUCTURE (M2/KG)
C    KCT : CLOUD TOP INDEX
C    KCB : CLOUD BOTTOM INDEX 
C
C    
C...................................................................
C     
C
      IMPLICIT NONE
C      
      REAL GRAV
      PARAMETER (GRAV=9.8)
C      
      INTEGER ILGSET, KL
      INTEGER KLAST(ILGSET), KCT(ILGSET), KCB(ILGSET)
      REAL P(KL),PT(ILGSET,KL),PQLS(ILGSET,KL),PRH(ILGSET,KL) 
      LOGICAL LLCL(ILGSET)
C
C  LOCAL:
      INTEGER I,IOBS
      REAL ZTOPCL,ZRHCL,ZSUMP
C .....................................................................
C
      ZTOPCL=253.
      ZRHCL=0.8
C       
C       make a cloud structure based on relative humidity
C       and temperature
      DO IOBS=1,ILGSET
      IF (.NOT.LLCL(IOBS)) THEN
        DO I=1,KL
          PQLS(IOBS,I)=0.
          IF ((PT(IOBS,I).GT.ZTOPCL).AND.
     .       (PRH(IOBS,I).GE.ZRHCL)       ) PQLS(IOBS,I)=1.
        ENDDO
C       Cloud top and bottom
        KCT(IOBS)=0
        KCB(IOBS)=0
        DO I=1,KL
          IF (PQLS(IOBS,I).GT.0.) THEN
            KCT(IOBS)=I
            GOTO 3000
          ENDIF
        ENDDO
3000    CONTINUE      
        DO I=KL,1,-1
          IF (PQLS(IOBS,I).GT.0.) THEN
            KCB(IOBS)=I
            GOTO 3100
          ENDIF
        ENDDO      
3100    CONTINUE
C       If only 1 cloudy level forces a second cloudy levels
        IF ( KCT(IOBS).EQ.KCB(IOBS) .AND. KCT(IOBS).GT.2 ) THEN
          KCT(IOBS)=KCT(IOBS)-1
          PQLS(IOBS,KCT(IOBS))=1.
        ENDIF
C        
C       If still no cloud forces a structure on the last levels
        IF (KCT(IOBS).EQ.0) THEN
          KCT(IOBS)=KLAST(IOBS)-5
          KCB(IOBS)=KLAST(IOBS)-3
          DO I=KCT(IOBS),KCB(IOBS)
            PQLS(IOBS,I)=1.
          ENDDO
        ENDIF
C
C       Normalize the structure 
        ZSUMP=0.       
        DO I=1,KL-1
          ZSUMP=ZSUMP+(P(I+1)-P(I))*(PQLS(IOBS,I)+PQLS(IOBS,I+1))
        ENDDO
        ZSUMP=(0.5*ZSUMP)*100./GRAV
        DO I=1,KL
          PQLS(IOBS,I)=PQLS(IOBS,I)/ZSUMP
        ENDDO
      ENDIF
      ENDDO
C             
9999  CONTINUE
      RETURN
      END                        
           
                  
