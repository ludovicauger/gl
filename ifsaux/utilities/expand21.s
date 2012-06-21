         IDENT     EXPAND21
         ENTRY     EXPAND21

         EXT       $fpistat

******************************************************************
*
*     SUBROUTINE EXPAND21(N,IN,OUT,NEXP,INC)
*
*        N        = VECTOR LENGTH PHYSICAL WORDS
*        IN(N)    = INPUT VECTOR
*        OUT(N*2+)= OUTPUT VECTOR
*        NEXP     = NUMBER OF BITS IN PACKED EXPONENT
*        INC      = STRIDE THROUGH UNPACKED WORDS INC=1 DEFAULT
*
*
******************************************************************
*
*        THIS ROUTINE WILL EXPAND N CRAY PACKED UP TO N*2
*        (+1 FOR ODD) CRAY WORDS.  THE EXPONENT WILL BE AS
*        LONG AS SPECIFIED BY THE ARGUMENT NEXP.  THE BIAS
*        ON THE EXPONENT WILL BE EXPANDED BY
*
*             2-14 - 2-(NEXP-1)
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
IN       DEFB      TEMP
OUT      DEFB      TEMP
NEXP     DEFB      TEMP
INC      DEFB      TEMP
INC2     DEFB      TEMP
DBIAS    DEFT      TEMP
MASK     DEFT      TEMP
LASTWD   DEFT      TEMP
*
*     SUBROUTINE EXPAND21(N,IN,OUT,NEXP,INC)
*
EXPAND21 ENTER     MODE=LIBRARY,TYPE=ADDRESS,PRELOAD=0,ALIGN=ON
         ARGADD    A1,ARGN        )N
         ARGADD    A2,ARGIN       )IN
         ARGADD    A3,ARGOUT      )OUT
         ARGADD    A4,ARGNEXP     )NEXP
         ARGADD    A5,ARGINC      )INC
*
*        DBM
*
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
*         CPUTYPE
*
         B.IN      A2
         B.OUT     A3
         B.N       A1             N
         B.NEXP    A4             NEXP
         B.INC     A5             INC
         A5        A5+A5
         B.INC2    A5
*
**
*     SET UP EXPONENT BIAS DIFFERENCE
**
         A7        B.NEXP
         S7        <1
         A7        A7-1
         S7        S7<A7          2-(NEXP-1)
         S6        O'40000        2-14
         S7        S6-S7          (2-14-2-(NEXP-1)+1)
         T.DBIAS   S7
**
*      DELTA BIAS DONE
**
*
         S2        <1             MASK
         A5        B.N
         S1        A5             S1 GETS N
         S0        S1&S2          LOOK FOR ODD BIT SET
         JSZ       NOODD
**
*     ODD CASE DONE HERE
**
         A2        B.IN
         S1        S1>1           DIVIDE N BY 2
         A5        S1
         A2        A2+A5          N/2+1 FOR LAST WORD OF INPUT
         S7        ,A2            LOAD LAST WORD OF INPUT
         A5        B.N            REDUCE B.N BY ONE FOR LATER USE
         A5        A5-1
         A7        B.INC
         A7        A5*A7          INC*N
         B.N       A5             STORE NEW N
         A1        B.OUT
         A7        A7+A1          LAST WORD ADDRESS OF OUT
*                                 N FOR STORE OF LAST VALUE
         S1        >D'31          MASK
         S1        S1>1
         A1        D'15
         A2        B.NEXP
         S5        S1&S7          MASK ODD WORD
*        --        ------
         A4        A1-A2          NUMBER OF BITS THE EXPONENT IS EXPANDE
         S5        S5>A4          SHIFT OVER LEFT ,READY TO ADD DBIAS
*        --        ------
         S6        T.DBIAS        DELTA BIAS FACTOR
         S6        S6<D'48        SHIFT FOR ADD
         S5        S6+S5          EXPONENT FINISHED
         S4        >1             ONE BIT MASK FOR SIGN
         S7        S7&S4          MASK OFF SIGN
         S7        S5+S7          PUT IT TOGETHER
         S7        +FS7           ZERO ON ZERO COEF
         ,A7       S7             STORE THE WORD
**
*     ODD CASE DONE
**
NOODD    =         *
**
*      SET UP FOR LONG VECTOR
**
         A1        B.N
         A0        -A1            (-) VECTOR LENGTH
         A3        -A1
         S2        <6             MODULO 64 BUT 2 LOGICAL WORDS PER WORD
         S1        A3
         S1        S1>1           DIVIDE BY 2 BECAUSE IT WILL DO 2 VL PE
         JAP       NOMORE         DONE VL=0
         S1        #S1&S2
         S2        1
         S1        S1+S2          FIRST SEG LENGTH
         A3        S1             FIRST VECTOR LENGTH
*                                 EACH OUTPUT SEGMENT IS TWO VECTORS LON
         A7        0              THIS IS USED FOR POST STORE ADDRESS
*
*REPEAT 2
LOOP     VL        A3
         A0        B.IN
*
*        CMR
*
         V0        ,A0,1          LOAD PACKED WORDS
*        --        ------
         S1        >D'31          MASK
         S1        S1>1
         A1        D'15
         A2        B.NEXP
         V1        S1&V0          MASK ODD WORD
*        --        ------
         A4        A1-A2          NUMBER OF BITS THE EXPONENT IS EXPANDE
         V2        V1>A4          SHIFT OVER LEFT ,READY TO ADD DBIAS
*        --        ------
         S1        T.DBIAS        DELTA BIAS FACTOR
         S1        S1<D'48        SHIFT FOR ADD
         V3        S1+V2          EXPONENT FINISHED
*        --        ------
**
*   END CHAIN 1
**
         A1        B.OUT
         A2        B.INC
         A0        A1+A2
         A1        A1+A7
         A2        B.INC2
         A7        A3*A2
         B.OUT     A1             NEW OUT ADDRESS FOR NEXT PASS
         ,A0,A2    V7             POST STORE EVEN (FIRST PASS IS JUNK)
*        ------    --
         S1        >1             MASK FOR SIGN
*
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S2        V3,A2          HOLD FOR CHAIN SLOT
CRAYMF     ENDIF
         V4        S1&V0          EXTRACT ORGINAL SIGN
*        --        ------
         V5        V4+V3          PUT THE SIGN BACK INTO WORD
*        --        ------
         V6        +FV5           USE FLOAT ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 2
**
         A1        D'17
         A2        B.NEXP
         A1        A1+A2          SHIFT VALUE (32+(15-NEXP))
         S1        <D'31          MASK FOR EXPONENT AND COEF
         V2        S1&V0          EVEN EXPONENT AND COEF
*        --        ------
         V3        V2<A1          ALIGN WORD FOR BIASING EXPONENT
*        --        ------
         S1        T.DBIAS
         S1        S1<D'48        ALIGN FOR ADD WITH V3
         V4        S1+V3          EXPONENT FINISHED
*        --        ------
         A0        B.OUT
         A2        B.INC2
         ,A0,A2    V6             STORE ODD WORDS (NOT POST)
*        ------    --
         V5        +FV4           USE FLOATING ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 3
**
         S1        >1
         S1        S1>32          USE TO PICK OFF MASK
         V6        S1&V0          EVEN WORD SB
*        --        ------
         A1        D'32
         V2        V6<A1          SIGN BIT IN PROPER PLACE
*        --        ------
         V7        V2+V5          DONE READY FOR POST STORE
         V4        0 
         V7        V7+FV4
*        --        ------
**
*   END CHAIN 4
**
         A2        B.IN
         A2        A2+A3
         A1        B.N
         B.IN      A2
         A2        2
         A2        A3*A2
         A1        A1-A2
         B.N       A1
         A0        A1
         A3        D'64
         JAN       LOOP
**
*   END LOOP
**
*
*
         A1        B.OUT
         A2        B.INC
         A0        A1+A2
         A2        B.INC2
         ,A0,A2    V7             POST STORE
*        ------    --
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
         EXIT      NAME=EXPAND21
         END
