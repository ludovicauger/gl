      SUBROUTINE SBYTE_MF(KDEST,KSOURC,KOFSET,KBYTSZ)
C*****
C*
C*    FUNCTION: STORE A SINGLE BIT FIELD FROM KSOURC INTO KDEST
C*
C*    INPUT   : KSOURC   = WORD CONTAINING  BIT FIELD RIGHT JUSTIFIED
C*              KDEST(1) = 1ST TARGET WORD
C*              KOFSET   = OFFSET IN BITS FOR START OF THE FIELD
C*              KBYTSZ   = LENGTH OF FIELD IN BITS ; .LE.WORD SIZE .....
C*
C*    OUTPUT  : KSOURC,KOFSET,KBYTSZ UNCHANGED
C*              KDEST(1) AND EVENTUALLY KDEST(2) CONTAIN FIELD
C*
C*    AUTHOR  : M.MIQUEU   08/1981 (REWRITTEN FROM J.MARTELLET'S)
C*
C*****
      INTEGER KDEST(*)


      INBPW=64
      ISH1=KOFSET+KBYTSZ
      IF(ISH1.GT.INBPW) GO TO 2

      ISH2=INBPW-ISH1
      IF(ISH2.LT.0) ISH2=INBPW-ISH2

C     BYTE  DOES NOT SPAN WORDS


      KDEST(1)=SHIFT(
     1              OR(
     2                 AND(SHIFT(KDEST(1),ISH1),
     3                     SHIFT(COMPL(MASK(KBYTSZ)),KBYTSZ) )
     4                 ,
     5                 AND(KSOURC,
     6                     COMPL(SHIFT(COMPL(MASK(KBYTSZ)),KBYTSZ)) )
     7                 )
     8              ,ISH2)



      RETURN

2     CONTINUE

C     BYTE SPANS 2 WORDS

      ISH3=2*INBPW-ISH1


      KDEST(1)=OR(
     1           AND(KDEST(1),MASK(KOFSET))
     2           ,
     3           AND(SHIFT(KSOURC,ISH3) , COMPL(MASK(KOFSET)) )
     4           )

      KDEST(2)=OR(
     1           AND(KDEST(2) , COMPL(MASK(ISH1-INBPW)) )
     2           ,
     3           SHIFT( AND(KSOURC , COMPL(MASK(ISH3)) ) ,ISH3)
     4           )



      RETURN
      END
