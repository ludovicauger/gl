         IDENT     EXPAND41
         ENTRY     EXPAND41

         EXT       $fpistat

******************************************************************
*
*     SUBROUTINE EXPAND41(N,IN,OUT,NEXP,INC)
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
INC4     DEFB      TEMP
DBIAS    DEFT      TEMP
MASK     DEFT      TEMP
LASTWD   DEFT      TEMP
*
*     SUBROUTINE EXPAND41(N,IN,OUT,NEXP,INC)
*
EXPAND41 ENTER     MODE=LIBRARY,TYPE=ADDRESS,PRELOAD=0,ALIGN=ON
         ARGADD    A1,ARGN        )N
         ARGADD    A2,ARGIN       )IN
         ARGADD    A3,ARGOUT      )OUT
         ARGADD    A4,ARGNEXP     )NEXP
         ARGADD    A5,ARGINC      )INC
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
*
         B.IN      A2
         B.OUT     A3
         B.N       A1             N
         B.NEXP    A4             NEXP
         B.INC     A5             INC
         A4        4
         A5        A5*A4
         B.INC4    A5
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
         S2        <2             MASK
         A5        B.N
         S1        A5             S1 GETS N
         S0        S1&S2          LOOK FOR ODD BIT SET
         S7        S1&S2          EXTRA COPY
         JSZ       NOODD
**
*     ODD CASE DONE HERE
**
         A2        B.IN
         S1        S1>2           DIVIDE N BY 4
         A5        S1
         A2        A2+A5          N/4+1 FOR LAST WORD OF INPUT
         S3        ,A2            LOAD LAST WORD OF INPUT
         A4        S7             REMAINDER OF MOD 4
         A5        B.N            REDUCE B.N BY A4 FOR LATER USE
         A5        A5-A4
         A7        B.INC
         A7        A5*A7          INC*N
         B.N       A5             STORE NEW N
         A1        B.OUT
         A7        A7+A1          LAST WORD ADDRESS OF OUT
         A5        A4             PUT REMAINDER COUNT IN A5
*                                 N FOR STORE OF LAST VALUE
NEXTWRD  S1        >D'15          MASK
         S1        S1>1
         A1        D'15
         A2        B.NEXP
         S5        S1&S3          MASK ODD WORD
*        --        ------
         A4        A1-A2          NUMBER OF BITS THE EXPONENT IS EXPANDE
         S5        S5>A4          SHIFT OVER RIGHT ,READY TO ADD DBIAS
*        --        ------
         S6        T.DBIAS        DELTA BIAS FACTOR
         S6        S6<D'48        SHIFT FOR ADD
         S5        S6+S5          EXPONENT FINISHED
         S4        >1             ONE BIT MASK FOR SIGN
         S7        S3&S4          MASK OFF SIGN
         S7        S5+S7          PUT IT TOGETHER
         S7        +FS7           ZERO ON ZERO COEF
         ,A7       S7             STORE THE WORD
         A0        A5-1
         S3        S3<D'16        SHIFT OVER FOR NEXT SEGMENT
         A5        A5-1           REDUCE REMAINDER COUNT
         A4        B.INC
         A7        A7+A4          INCREASE ADDRESS
         JAN       NEXTWRD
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
         S1        S1>2           DIVIDE BY 4 IT WILL DO 4 VL PER LOOP
         JAP       NOMORE         DONE VL=0
         S1        #S1&S2
         S2        1
         S1        S1+S2          FIRST SEG LENGTH
         A3        S1             FIRST VECTOR LENGTH
*                                 EACH OUTPUT SEGMENT IS TWO VECTORS LON
         A7        0              THIS IS USED FOR POST STORE ADDRESS
         J         LOOP
         ALIGN
*
*REPEAT 2
LOOP     VL        A3
         A0        B.IN
         V0        ,A0,1          LOAD PACKED WORDS
*        --        ------
         S1        >D'15          MASK
         S1        S1>1
         A1        D'15
         A2        B.NEXP
         V1        S1&V0          MASK WORD 1
*        --        -----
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
         A5        3
         A2        A5*A2
         A0        A1+A2
         A1        A1+A7
         A2        B.INC4
         A7        A3*A2
         B.OUT     A1             NEW OUT ADDRESS FOR NEXT PASS
         ,A0,A2    V7             POST STORE EVEN (FIRST PASS IS JUNK)
*        ------    --
         S1        >1             MASK FOR SIGN
*
*         CPUTYPE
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
         A1        D'1
         A2        B.NEXP
         A1        A1+A2          SHIFT VALUE
         S1        <D'15          MASK FOR EXPONENT AND COEF
         S1        S1<D'32
         V2        S1&V0          EVEN EXPONENT AND COEF
*        --        ------
         V3        V2<A1          ALIGN WORD FOR BIASING EXPONENT
*        --        ------
         S1        T.DBIAS
         S1        S1<D'48        ALIGN FOR ADD WITH V3
         V4        S1+V3          EXPONENT FINISHED
*        --        ------
         A0        B.OUT
         A2        B.INC4
         ,A0,A2    V6             STORE ODD WORDS (NOT POST)
*        ------    --
         V5        +FV4           USE FLOATING ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 3
**
         S1        >1
         S1        S1>16          USE TO PICK OFF MASK
         V6        S1&V0          EVEN WORD SB
*        --        ------
         A1        D'16
         V2        V6<A1          SIGN BIT IN PROPER PLACE
*        --        ------
         V7        V2+V5          DONE READY FOR STORE
*        --        ------
**
*   END CHAIN 4
**
         S1        <D'15          MASK
         S1        S1<D'16
         A1        D'17
         A2        B.NEXP
*
*         CPUTYPE
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S2        V2,A2          HOLD FOR CHAIN SLOT
CRAYMF     ENDIF
         V1        S1&V0          MASK WORD 3
*        --        -----
         A4        A1+A2          NUMBER OF BITS THE EXPONENT IS EXPANDE
         V2        V1<A4          SHIFT OVER LEFT ,READY TO ADD DBIAS
*        --        ------
         S1        T.DBIAS        DELTA BIAS FACTOR
         S1        S1<D'48        SHIFT FOR ADD
         V3        S1+V2          EXPONENT FINISHED
*        --        ------
         A1        B.OUT
         A2        B.INC
         A0        A1+A2
         A2        B.INC4
         ,A0,A2    V7             STORE WORD 2
*        ------    --
**
*   END CHAIN 5
**
         S1        >1             MASK FOR SIGN
         S1        S1>D'32        MOVE TO SB LOCATION
*
*         CPUTYPE
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S2        V3,A2          HOLD FOR CHAIN SLOT
CRAYMF     ENDIF
         V4        S1&V0          EXTRACT ORGINAL SIGN
*        --        ------
         A1        D'32
         V1        V4<A1
*        --        ------
         V5        V1+V3          PUT THE SIGN BACK INTO WORD
*        --        ------
         V6        +FV5           USE FLOAT ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 6
**
         A1        D'33
         A2        B.NEXP
         A1        A1+A2          SHIFT VALUE
         S1        <D'15          MASK FOR EXPONENT AND COEF
*
*         CPUTYPE
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S2        V3,A2          HOLD FOR CHAIN SLOT
CRAYMF     ENDIF
         V2        S1&V0          WORD FOUR EXPONENT AND COEF
*        --        ------
         S1        T.DBIAS
         S1        S1<D'48        ALIGN FOR ADD WITH V3
         V3        V2<A1          ALIGN WORD FOR BIASING EXPONENT
*        --        ------
         A1        B.OUT
         A2        B.INC
         A2        A2+A2
         V4        S1+V3          EXPONENT FINISHED
*        --        ------
         A0        A2+A1
         A2        B.INC4
         ,A0,A2    V6             STORE THIRD WORD
*        ------    --
         V5        +FV4           USE FLOATING ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 7
**
         S1        >1
         S1        S1>48          USE TO PICK OFF MASK
         V6        S1&V0          EVEN WORD SB
*        --        ------
         A1        D'48
         V2        V6<A1          SIGN BIT IN PROPER PLACE
*        --        ------
         V7        V2+V5          DONE READY FOR STORE
*        --        ------
**
*   END CHAIN 8
**
         A2        B.IN
         A2        A2+A3
         A1        B.N
         B.IN      A2
         A2        4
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
         A1        B.OUT
         A2        B.INC
         A3        3
         A2        A2*A3
         A0        A1+A2
         A2        B.INC4
         ,A0,A2    V7             POST STORE
*        ------    --
NOMORE   =         *
*

         S0        $fpistat,

         JSM       NOEFI
         EFI
NOEFI    =         *
*
         EXIT      NAME=EXPAND41
         END
