C
C*    STATEMENT FUNCTIONS
C
C        JAN HASELER     ECMWF     19/3/92
C
#ifdef DOC 
C***********************************************************************
C
C     THIS IS WHAT WE USED
C     IBITS(KVAR,KBP,KOCC) = AND(SHIFTR(KVAR,KBP),KOCC)
C
C     EXTRACT KOCC BITS FROM KVAR, STARTING AT BIT KBP
C
C     NOW WE USING IBITS FUNCTION FOR LIB.
C
C***********************************************************************
C
C     THIS IS WHAT WE USED
C     INSERT(KVAR,KVAL,KBP) = KVAR .OR. SHIFTL(KVAL,KBP)
C
C     INSERT KVAL INTO KVAR AT BIT KBP
C
C     WE CHANGED SHIFTL T0 ISHFT AND .OR. TO IOR
C
C***********************************************************************
C
C     THIS IS WHAT WE USED
C     ISET0(KVAR,KBP) = KVAR .AND. COMPL( SHIFTL( 1B,KBP))
C
C     SET 0 INTO BIT POSITION KBP
C
C     NOW WE ARE GOING TO USE IBCLR
C
C***********************************************************************
C     ICN2FL(PCONF) = MIN(3, (92 - MIN(92, INT(PCONF+EPSMAC)))/23 )
C
C     CONVERT CONFIDENCE LEVEL PCONF TO FLAG VALUE
C     WHERE FLAG = 0 FOR 100 >= PCONF > 69
C           FLAG = 1 FOR  69 >= PCONF > 46
C           FLAG = 2 FOR  45 >= PCONF > 23
C           FLAG = 3 FOR  23 >= PCONF
C***********************************************************************
C     WIND COMPONENTS
C
C     UCOM(PDD,PFF)= -PFF * SIN(PDD*RADIANS)
C     VCOM(PDD,PFF)= -PFF * COS(PDD*RADIANS)
C***********************************************************************
C     RELATIVE HUMIDITY
C
C     SVP(PC1,PC3,PC4,PT,PTMELT)=PC1*EXP(PC3*(PT-PTMELT)/(PT-PC4))
C***********************************************************************
C
#endif
C     IBITS(KVAR,KBP,KOCC)  = AND(SHIFTR(KVAR,KBP),KOCC)
C     INSERT(KVAR,KVAL,KBP) = KVAR .OR. SHIFTL(KVAL,KBP)
      INSERT(KVAR,KVAL,KBP) = IOR(KVAR,ISHFT(KVAL,KBP))
C     ISET0(KVAR,KBP) = KVAR .AND. COMPL( SHIFTL( 1B,KBP))
      ICN2FL(PCONF) = MIN(3, (92 - MIN(92, INT(PCONF+EPSMAC)))/23 )
      UCOM(PDD,PFF)= -PFF * SIN(PDD*RADIANS)
      VCOM(PDD,PFF)= -PFF * COS(PDD*RADIANS)
C
      FOEALFA (PTARG) = MIN(1.,((MAX(RTICE,MIN(RTWAT,PTARG))-RTICE)
     S  /(RTWAT-RTICE))**2)
C

C
      FOEEWM ( PTARG ) = R2ES *
     S      (FOEALFA(PTARG)*EXP(R3LES*(PTARG-RTT)/(PTARG-R4LES))+
     S   (1.-FOEALFA(PTARG))*EXP(R3IES*(PTARG-RTT)/(PTARG-R4IES)))
C
C
C-----------------------------------------------------------------------
C
