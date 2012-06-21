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
C
#include "precision.h"
C
      INTEGER KOFSET, KBYTSZ
      INTEGER (KIND=JPDBLE) KSOURC
C
      INTEGER (KIND=JPDBLE) KDEST(*)
C
      INTEGER INBPW, ISH1, ISH2, ISH3
C
      INBPW=64
      ISH1=KOFSET+KBYTSZ-INBPW
C
      IF (ISH1.LE.0) THEN
C
C     BYTE  DOES NOT SPAN WORDS
C
        KDEST(1)=ISHFTC (
     1                    IOR (
     2                          ISHFT (
     3                                  ISHFTC (KDEST(1),KOFSET)
     4                                 ,
     5                                  KBYTSZ
     6                                )
     7                         ,
     8                          IBITS (KSOURC,0,KBYTSZ)
     9                        )
     A                   ,
     B                    -ISH1
     C                  )
C
      ELSE
C
C     BYTE SPANS 2 WORDS
C
        KDEST(1)=IOR (
     1                 ISHFTC (
     2                          ISHFT (KDEST(1),KOFSET-INBPW)
     3                         ,
     4                          INBPW-KOFSET
     5                        )
     6                ,
     7                 ISHFT ( 
     8                          IBITS (KSOURC,0,KBYTSZ)
     9                        ,
     A                         -ISH1
     B                       )
     C               )
C
        KDEST(2)=ISHFTC (
     1                    IOR (
     2                          ISHFT (KDEST(2),ISH1)
     3                         ,
     4                          IBITS (KSOURC,0,ISH1)
     5                        )
     6                   ,
     7                    -ISH1
     4                  )
C
      ENDIF
C
      RETURN
      END
