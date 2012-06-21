         IDENT     PACK41
         ENTRY     PACK41

         EXT       $fpistat

******************************************************************
*
*     SUBROUTINE PACK41(N,IN,OUT,NEXP,INC)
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
*        THIS ROUTINE WILL PACK N CRAY WORDS DOWN TO N/4
*        (+1 FOR #/4) CRAY WORDS.  THE EXPONENT WILL BE AS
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
*     SUBROUTINE PACK41(N,IN,OUT,NEXP,INC)
*
PACK41   ENTER     MODE=LIBRARY,TYPE=ADDRESS,PRELOAD=0,ALIGN=ON
         ARGADD    A1,ARGN        )N
         ARGADD    A2,ARGIN       )IN
         ARGADD    A3,ARGOUT      )OUT
         ARGADD    A4,ARGNEXP     )NEXP
         ARGADD    A5,ARGINC      )INC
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
         S2        <2             MASK
         A5        B.N
         S1        A5             S1 GETS N
         S0        S1&S2          LOOK FOR ODD BIT SET (#MOD(4))
         S3        S1&S2          HOLD FOR WORK
         JSZ       NOODD
**
*     ODD CASE DONE HERE
*     LAST WORD OF OUTPUT WILL BE LOADED TO MASK IN LAST HALF
**
         S4        4
         S4        S4-S3          VALUE TO ADD TO N TO MAKE IT MOD 4
         A6        B.N
         S1        A6
         A1        B.OUT
         S1        S1+S4
         A6        S1
         S1        S1>2           DIVIDE BY 4
         A7        S1
         B.N       A6             SET N TO MOD 4 VALUE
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
         S2        <8             MODULO 256 INSTEAD OF STANDARD 64
         S1        A3
         JAP       NOMORE         DONE VL=0
         S1        #S1&S2
         S2        1
         S1        S1+S2          FIRST SEG LENGTH
         S1        S1>2           DIVIDE BY FOUR FOR VECTOR LENGTH
         A3        S1             FIRST VECTOR LENGTH
*                                 EACH SEGMENT IS FOUR VECTORS LONG.
         A7        0              THIS IS USED FOR POST STORE ADDRESS
         T.LASTWD  S7             SAVE LAST WORD IF LOADED IN ODD CASE
         J         LOOP
         ALIGN
*
*REPEAT 2
LOOP     VL        A3
         B.LASTVL  A3             KEEP RECORD OF LAST VL
         A0        B.IN
         A1        4              SKIP INCREMENT
         A2        B.INC
         A1        A1*A2          TRUE INCREMENT
         V0        ,A0,A1         LOAD WORD 1,5,9....
*        --        ------
**
*   END CHAIN 1
**
         A2        B.INC
         A1        4              SKIP INCREMENT
         A1        A1*A2          TRUE SKIP INCREMENT
         A4        B.IN           ADDRESS OF 2
         A0        A4+A2          B.IN+INC
         V7        ,A0,A1         LOAD WORD 2,6,10...
*        --        ------
**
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
         S2        >D'15          MASK FOR HALF WORD
         S2        S2>1           AVOID SB
         V3        S2&V2          MASK WORD
*        --        ------
**
*   END CHAIN 2
**
         S1        >1             SIGN BIT MASK
         V2        S1&V1          GET SIGN BIT
*        --        ------
         V6        V2+V3          BUT SIGN BIT BACK IN WORD 1
*        --        ------
**
*   END CHAIN 3
**
         A2        B.INC
         A1        4              SKIP INCREMENT
         A1        A1*A2          TRUE SKIP INCREMENT
         A4        B.IN           ADDRESS OF 3
         A5        A2+A2
         A0        A4+A5
         V0        ,A0,A1         LOAD WORD 3,7,11...
*        --        ------
**
         S2        <D'15
         A4        D'33
         A1        B.NEXP
         A4        A4+A1          LEFT MASK MOVE
         S2        S2<A4
         S1        T.DBIAS        DELTA BIAS
         V2        S1+V7          REDUCE EXPONENT BIAS
*        --        -----
         V4        +FV2           FORCE ZERO ON UNDERFLOW
*        --        ----
         A2        D'1
         V5        S2&V4          MASK ALL BUT SIGN BIT
*        --        ------
         A1        B.NEXP
         A2        A2+A1          SHIFT COUNT
         V1        V5>A2          WORD IN POSITION 2
*        --        ------
**
*   END CHAIN 4
**
         S1        >1             SIGN BIT MASK
         V7        S1&V4          GET SIGN BIT
*        --        ------
         A4        D'16
         V4        V7>A4          POSITION SIGN BIT FOR WORD 2
*        --        ------
         V5        V4+V1          BUT SIGN BIT BACK IN WORD 2
*        --        ------
**
*   END CHAIN 5
**
         V1        V5+V6          PUT WORD 1 AND 2 TOGETHER
*        --        -----          THIS IS DONE TO AVOID FUTURE
*                                 REGISTER JAMS
**
*   END CHAIN 6
**
         A2        B.INC
         A1        4              SKIP INCREMENT
         A1        A1*A2          TRUE SKIP INCREMENT
         A4        B.IN           ADDRESS OF 3
         A5        A2+A2
         A5        A5+A2          3*B.INC
         A0        A5+A4
         V7        ,A0,A1         LOAD WORD 4,8,12...
*        --        ------
         A5        B.INC
         A5        A3*A5          INC*VL
         A6        4
         A5        A5*A6          INC*VL*4
         A4        B.IN
         A4        A4+A5          INCREASE IN
         B.IN      A4             UP IN ADDRESS BY INC
**
         S2        <D'15
         A4        D'33
         A1        B.NEXP
         A4        A4+A1          LEFT MASK SIZE
         S2        S2<A4
         S1        T.DBIAS        DELTA BIAS
         V2        S1+V0          REDUCE EXPONENT BIAS
*        --        -----
         V3        +FV2           FORCE ZERO ON UNDERFLOW
*        --        ----
         A2        D'17
         V4        S2&V3          MASK ALL BUT SIGN BIT
*        --        ------
         A1        B.NEXP
         A2        A2+A1          SHIFT COUNT
         V5        V4>A2          WORD IN POSITION 3
*        --        ------
**
*   END CHAIN 8
**
         S1        >1             SIGN BIT MASK
         V6        S1&V3          GET SIGN BIT
*        --        ------
         A4        D'32
         V4        V6>A4          POSITION SIGN BIT FOR WORD 3
*        --        ------
         V2        V4+V5          BUT SIGN BIT BACK IN WORD 3
*        --        ------
**
*   END CHAIN 9
**
**
         S2        <D'15
         A4        D'33
         A1        B.NEXP
         A4        A4+A1          LEFT MASK MOVE
         S2        S2<A4
         S1        T.DBIAS        DELTA BIAS
         V3        S1+V7          REDUCE EXPONENT BIAS
*        --        -----
         V4        +FV3           FORCE ZERO ON UNDERFLOW
*        --        ----
         A2        D'33
         V5        S2&V4          MASK ALL BUT SIGN BIT
*        --        ------
         A1        B.NEXP
         A2        A2+A1          SHIFT COUNT
         V6        V5>A2          WORD IN POSITION 4
*        --        ------
**
*   END CHAIN 10
**
         S1        >1
         V5        S1&V7          ISOLATE SIGN BIT
         A4        D'48
         V3        V5>A4          POSITION SIGN BIT FOR WORD 3
*        --        ------
         V4        V3+V6          WORD 4 COMPLETE
*        --        ------
**
*   END CHAIN 11
**
         V0        V4+V2
         V7        V0!V1          ALL WORDS TOGETHER
*        --        ------
**
*   END CHAIN 12
**
         A0        B.OUT
         A1        B.OUT
         A1        A1+A3          ADD VECTOR LENGTH TO OUTPUT
         B.OUT     A1             NEW OUT ADDRESS FOR NEXT PASS
         ,A0,1     V7
*        --        --
**
*   END CHAIN 13
**
         A2        4
         A2        A2*A3          HOW MUCH TO DECREASE N
         A1        B.N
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
*        --        ------
**
* CHECK AGAIN FOR ODD CASE
**
         S2        <2             2 BIT MASK FOR NON MOD 4 CASE
         S0        S1&S2          WILL BE ZERO ON EVEN CASE
         S4        S1&S2          ANOTHER COPY
         JSZ       NOMORE
ODDSTORE =         *
         S7        <D'64          FOR VARIABLE LENGTH MASK
         A1        B.LASTVL
         A1        A1-1           POINTER INTO V7
         A2        B.OUT
*        A2        A2+A1          LAST ADDRESS STORED TO
         A2        A2-1           LAST ADDRESS STORED TO
         S1        T.LASTWD
         A5        S4             NUMBER OF GOOD WORDS IN V7
         A4        4
         A4        A4-A5          NUMBER OF GOOD WORDS IN LASTWD
         A5        D'16
         A4        A4*A5
         S2        0
         S2        S2,S7<A4       MASK FOR LASTWD
         S1        S2&S1          LASTWD MASKED
         S3        V7,A1          GET LAST WORDS FROM V7
         S3        #S2&S3         ODD WORD SEPARATE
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
         EXIT      NAME=PACK41
         END
