         IDENT     PACK21
         ENTRY     PACK21

         EXT       $fpistat

******************************************************************
*
*     SUBROUTINE PACK21(N,IN,OUT,NEXP,INC)
*
*        N        = VECTOR LENGTH PHYSICAL WORDS
*        IN(N)    = INPUT VECTOR
*        OUT(N/2+)= OUTPUT VECTOR
*        NEXP     = NUMBER OF BITS IN PACKED EXPONENT MAX=13
*        INC      = STRIDE THROUGH UNPACKED WORDS INC=1 DEFAULT
*
*
******************************************************************
*
*        THIS ROUTINE WILL PACK N CRAY WORDS DOWN TO N/2
*        (+1 FOR ODD) CRAY WORDS.  THE EXPONENT WILL BE AS
*        LONG AS SPECIFIED BY THE ARGUMENT NEXP.  THE BIAS
*        ON THE EXPONENT WILL BE REDUCED BY
*
*             2-14 - 2-(NEXP-1) + 1
*
*
******************************************************************
*
ARGN     DEFARG
ARGIN    DEFARG
ARGOUT   DEFARG
ARGNEXP  DEFARG
ARGINC   DEFARG
*
*   SCRATCH B'S AND T'S
*
N        DEFB      TEMP
NADD     DEFB      TEMP
LASTVL   DEFB      TEMP
IN       DEFB      TEMP
OUT      DEFB      TEMP
NEXP     DEFB      TEMP
INC      DEFB      TEMP
DBIAS    DEFT      TEMP
MASK     DEFT      TEMP
LASTWD   DEFT      TEMP
*
*     SUBROUTINE PACK21(N,IN,OUT,NEXP,INC)
*
PACK21   ENTER     MODE=LIBRARY,TYPE=ADDRESS,PRELOAD=0,ALIGN=ON
         ARGADD    A1,ARGN        )N
         ARGADD    A2,ARGIN       )IN
         ARGADD    A3,ARGOUT      )OUT
         ARGADD    A4,ARGNEXP     )NEXP
         ARGADD    A5,ARGINC      )INC
*         CPUTYPE
*
*        DBM
*
         B.NADD    A1
         A1        ,A1            N
         A4        ,A4            NEXP
         NUMARG    A6
         A7        4
         A0        A6-A7          ZERO IF NO INC
         JAZ       INC1
         A5        ,A5            INC
         J         INCM
INC1     A5        1              ASSUME 1
INCM     =         *
*
         DFI                      DISABLE FLOATING POINT INTERUPTS
*
         B.IN      A2
         B.OUT     A3
         B.N       A1             N
         B.NEXP    A4             NEXP
         B.INC     A5             INC
*
*
         S2        <1             MASK
         A5        B.N
         S1        A5             S1 GETS N
         S0        S1&S2          LOOK FOR ODD BIT SET
         JSZ       NOODD
**
*     ODD CASE DONE HERE
*     LAST WORD OF OUTPUT WILL BE LOADED TO MASK IN LAST HALF
**
         A1        B.OUT
         A6        B.N
         A7        A6+1
         S1        A7
         S1        S1>1           DIVIDE BY 2
         B.N       A7             SET N TO EVEN VALUE
         A7        S1
         A7        A7+A1          LAST WORD ADDRESS OF IN
         S7        -1,A7          LOAD LAST WORD OF OUTPUT
**
*     ODD CASE DONE
**
NOODD    =         *
**
*     WILL ASSUME ALL A'S AND S'S ARE UNRELIABLE MUST BE RELOADED
*     FROM B'S AND T'S
**
*     SET UP EXPONENT BIAS DIFFERENCE
**
         A1        B.NEXP
         A1        A1-1
         S1        <1
         S1        S1<A1          2-(NEXP-1)
         S2        O'20000        1*2-(20001         ) START
         A2        D'48
         S1        S1-S2
         S1        S1<A2          1*2-(20001+(NEXP-1)) IN F.P.
         T.DBIAS   S1
**
*      DELTA BIAS DONE
**
*      SET UP FOR LONG VECTOR
**
         A1        B.N
         A0        -A1            (-) VECTOR LENGTH
         A3        -A1
         S2        <7             MODULO 128 INSTEAD OF STANDARD 64
         S1        A3
         JAP       NOMORE         DONE VL=0
         S1        #S1&S2
         S2        1
         S1        S1+S2          FIRST SEG LENGTH
         S1        S1>1           DIVIDE BY TWO FOR VECTOR LENGTH
         A3        S1             FIRST VECTOR LENGTH
*                                 EACH SEGMENT IS TWO VECTORS LONG.
         A7        0              THIS IS USED FOR POST STORE ADDRESS
         T.LASTWD  S7             SAVE LAST WORD IF LOADED IN ODD CASE
         J         LOOP
         ALIGN
*
*REPEAT 2
LOOP     VL        A3
         B.LASTVL  A3             KEEP RECORD OF LAST VL
         A0        B.IN
         A1        2              SKIP INCREMENT
         A2        B.INC
         A1        A1*A2          TRUE INCREMENT
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S7        V4,A2          HOLD OR WILL MISS CHAIN ON SECOND PASS
CRAYMF     ENDIF
*
*        CMR
*
         V0        ,A0,A1         LOAD ODD WORDS
*        --        ------
         S1        T.DBIAS        (NEG BIAS DELTA)
         V6        S1+V0          REDUE EXPONENT BIAS
*        --        -----
         A1        D'15
         A2        B.NEXP
         V1        +FV6           FORCE ZERO ON UNDERFLOW
*        --        ----
         A4        A1-A2          NUMBER OF BITS THE EXPONENT IS REDUCED
         V2        V1<A4          SHIFT OVER LEFT TO LOOSE THOSE BITS
*        --        ------
         S2        >D'31          MASK FOR HALF WORD
         S2        S2>1           AVOID SB
         V3        S2&V2          MASK WORD
*        --        ------
**
*   END CHAIN 1
**
         A1        B.IN
         A2        B.INC
         A0        A1+A2          ADDRESS OF EVEN
         A1        2              SKIP INCREMENT
         A1        A1*A2          TRUE SKIP INCREMENT
         S3        <D'64
         A4        D'48
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S7        V1,A2          HOLD FOR CHAIN
CRAYMF     ENDIF
         V6        ,A0,A1         LOAD EVEN WORDS
*        --        ------
         S2        0
         A1        B.NEXP
         A4        A4+A1          LEFT MASK SIZE
         A2        D'32
         S2        S2,S3<A4
         S1        T.DBIAS        DELTA BIAS
         V2        S1+V6          REDUCE EXPONENT BIAS
*        --        -----
         V4        +FV2           FORCE ZERO ON UNDERFLOW
*        --        ----
         A2        A2+A1
         V5        S2&V4          MASK ALL BUT SIGN BIT
*        --        ------
         A1        D'15
         A2        A2-A1          SHIFT COUNT
         V1        V5>A2          WORD RIGHT JUSTIFIED WITHOUT SIGN BIT
*        --        ------
**
*   END CHAIN 2
**
         A1        B.OUT
         A0        B.OUT
         A1        A1+A7
         A7        A3
         B.OUT     A1             NEW OUT ADDRESS FOR NEXT PASS
*        CMR
*        ,A0,1     V7             POST STORE (FIRST PASS IS JUNK)
*        --        ------
         A1        D'63
         V5        V6>A1          ORGINAL EVEN WORD OVER TO ISOLATE SB
*        --        ------
         V4        V3+V1          ODD WORD PLUS EVEN WORD
*        --        ------
         S1        >1             SB MASK
         V2        S1&V0          EXTRACT ODD WORD SB
*        --        ------
         CMR
         ,A0,1     V7             POST STORE (FIRST PASS IS JUNK)
*        --        ------
**
*   END CHAIN 3
**
         A1        D'31
         V0        V5<A1          EVEN WORD SB IN PROPER PLACE
*        --        ------
         V3        V2!V0          SIGN BITS IN ONE MASK
*        --        ------
         V7        V4+V3          SIGN BITS ADDED TO WORDS
*        --        ------
**
*   END CHAIN 4
**
         A1        B.IN
         A2        2
         A2        A2*A3          HOW MUCH TO DECREASE N
         A3        B.INC
         A3        A2*A3          HOW MUCH TO INCREASE IN
         A3        A3+A1
         A1        B.N
         B.IN      A3
         A1        A1-A2
         A0        -A1
         B.N       A1
         A3        D'64
         JAM       LOOP
**
*   END LOOP
**
         A1        B.NADD
         S1        ,A1            RELOAD N
         A0        B.OUT
         ,A0,1     V7             POST STORE
*        --        ------
**
* CHECK AGAIN FOR ODD CASE
**
         S2        <1             1 BIT MASK FOR ODD CASE
         S0        S1&S2          WILL BE ZERO ON EVEN CASE
         JSZ       NOMORE
ODDSTORE =         *
         A1        B.LASTVL
         A1        A1-1           POINTER INTO V7
         A2        B.OUT
         A2        A2+A1          LAST ADDRESS STORED TO
         S1        T.LASTWD
         S2        <D'32          TO MASK OFF LAST 32 BITS
         S1        S1&S2          EVEN WORD MASKED
         S2        >D'32          TO MASK OFF FIRST 32 BITS
         S3        V7,A1          GET LAST ODD WORD FROM V7
         S3        S3&S2          ODD WORD SEPARATE
         S1        S3+S1          PUT THEM BACK TOGETHER
         ,A2       S1             STORE IT
*
NOMORE   =         *
*

         S0        $fpistat,

         JSM       NOEFI
         EFI
NOEFI    =         *
*
*
*        CMR
*        EBM
*
         EXIT      NAME=PACK21
         END
