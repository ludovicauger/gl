         IDENT     EXPAND31
         ENTRY     EXPAND31

         EXT       $fpistat

******************************************************************
*
*     SUBROUTINE EXPAND31(N,IN,OUT,NEXP,INC)
*
*        N        = VECTOR LENGTH PHYSICAL WORDS
*        IN(N)    = INPUT VECTOR
*        OUT(N*3+)= OUTPUT VECTOR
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
INC3     DEFB      TEMP
RESDL    DEFB      TEMP
DBIAS    DEFT      TEMP
MASK     DEFT      TEMP
LASTWD   DEFT      TEMP
*
*     SUBROUTINE EXPAND31(N,IN,OUT,NEXP,INC)
*
EXPAND31 ENTER     MODE=LIBRARY,TYPE=ADDRESS,PRELOAD=0,ALIGN=ON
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
         A7        3
         A5        A5*A7
         B.INC3    A5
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
*
         S3        A1
         S4        A1
         S5        A1
         S6        A1             N
         S7        A1             N
*
*        S3        S3<D'0
         S4        S4<D'2         2
         S5        S5<D'4         4
         S6        S6<D'6         6
         S7        S7<D'8         8
         S1        S3+S4
         S2        S5+S6
         S1        S1+S7
*
         S3        S3<D'10        10
         S4        S4<D'10        12
         S5        S5<D'10        14
         S6        S6<D'10        16
         S7        S7<D'10        18
         S1        S1+S3
         S2        S2+S4
         S1        S1+S5
         S2        S2+S6
         S1        S1+S7
         S3        S3<D'10        20
         S4        S4<D'10        22
         S1        S1+S3
         S2        S2+S4
*
*
*
         S1        S1+S2
         S1        S1>D'24
         A4        S1             N/3 TO A REG
         A3        3
         A5        A3*A4          N/3*3  TO FIND RESIDUAL
         A2        B.N
         S6        A5             RELOAD
         S5        A2             N
         S0        S5-S6          N-(N/3*3)
         S1        S5-S6          COPY RESIDUAL
         A3        S1
         B.RESDL   A3             SAVE RESIDUAL
         A5        A4             SAVE IN A5 FOR B.N RESET
         B.N       A4
         JSZ       NOODD
**
*     ODD CASE DONE HERE
**
         A2        B.IN
         A2        A2+A4          N/3+1 FOR LAST WORD OF INPUT
         S7        ,A2            LOAD LAST WORD OF INPUT
         A7        B.INC
         A4        B.N
         A5        3
         A4        A4*A5          NEW N*3
         A1        B.OUT
         A7        A4*A7          INC*N
         A7        A7+A1          LAST WORD ADDRESS OF OUT
         A6        B.RESDL
*                                 N FOR STORE OF LAST VALUE
NEXTWD   S1        >D'20          MASK
         S1        S1>D'1
         A1        D'15
         A2        B.NEXP
         S5        S1&S7          MASK WORD
*        --        ------
         A4        A1-A2          NUMBER OF BITS THE EXPONENT IS EXPANDE
         S5        S5>A4          SHIFT OVER RIGHT,READY TO ADD DBIAS
*        --        ------
         S6        T.DBIAS        DELTA BIAS FACTOR
         S6        S6<D'48        SHIFT FOR ADD
         S5        S6+S5          EXPONENT FINISHED
*        --        ------
         S4        >1             ONE BIT MASK FOR SIGN
         S6        S7&S4          MASK OFF SIGN
*        --        ------
         S6        S5+S6          PUT IT TOGETHER
*        --        ------
         S6        +FS6           ZERO ON ZERO COEF
*        --        ------
         ,A7       S6             STORE THE WORD
*        --        ------
         A0        A6-1
         A6        A6-1           DECREMENT RESIDUAL
         A1        B.INC
         A7        A7+A1          INCREMENT OUT ADD BY 1
         S7        S7<D'21        MOVE TO NEXT VALUE IN S7
         JAN       NEXTWD         DO ANOTHER IF RESIDUAL NOT 0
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
         V0        ,A0,1          LOAD PACKED WORDS
*        --        ------
         S1        >D'20          MASK
         S1        S1>1
         A1        D'15
         A2        B.NEXP
         V1        S1&V0          MASK ODD WORD
*        --        ------
         A4        A1-A2          NUMBER OF BITS THE EXPONENT IS EXPANDE
         V2        V1>A4          SHIFT OVER RIGHT,READY TO ADD DBIAS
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
         A2        A2+A2          2* INC FOR FOR THIRD WORD
         A0        A1+A2
         A1        A1+A7
         A2        B.INC3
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
         A1        D'6
         A2        B.NEXP
         A1        A1+A2          SHIFT VALUE (21+(15-NEXP))
         S1        <D'20          MASK FOR EXPONENT AND COEF
         S1        S1<D'22        MOVE OVER TO SECOND WORD
         V2        S1&V0          SECOND EXPONENT AND COEF
*        --        ------
         V3        V2<A1          ALIGN WORD FOR BIASING EXPONENT
*        --        ------
         S1        T.DBIAS
         S1        S1<D'48        ALIGN FOR ADD WITH V3
         A0        B.OUT
         A2        B.INC3
         V4        S1+V3          EXPONENT FINISHED
*        --        ------
         ,A0,A2    V6             STORE FIRST WORDS (NOT POST)
*        ------    --
         V5        +FV4           USE FLOATING ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 3
**
         S1        >1
         S1        S1>21          USE TO PICK OFF MASK
         V4        S1&V0          SECOND WORD SB
*        --        ------
         A1        D'21
         V2        V4<A1          SIGN BIT IN PROPER PLACE
*        --        ------
         V6        V2+V5          DONE READY FOR POST STORE
*        --        ------
**
*   END CHAIN 4
**
         A1        D'27
         A2        B.NEXP
         A1        A1+A2          SHIFT VALUE (42+(15-NEXP))
         S1        <D'20          MASK FOR EXPONENT AND COEF
         S1        S1<D'1         MOVE OVER TO THIRD WORD
         V2        S1&V0          SECOND EXPONENT AND COEF
*        --        ------
         S1        T.DBIAS
         S1        S1<D'48        ALIGN FOR ADD WITH V3
         V3        V2<A1          ALIGN WORD FOR BIASING EXPONENT
*        --        ------
         A5        B.OUT
         A4        B.INC
         A2        B.INC3
         A0        A4+A5          STORE FOR SECOND WORD
         V4        S1+V3          EXPONENT FINISHED
*        --        ------
         ,A0,A2    V6             STORE FIRST WORDS (NOT POST)
*        ------    --
         V5        +FV4           USE FLOATING ADD TO FIX ZEROS
*        --        ------
**
*   END CHAIN 5
**
         S1        >1
         S1        S1>42          USE TO PICK OFF MASK
         V4        S1&V0          SECOND WORD SB
*        --        ------
         A1        D'42
         V2        V4<A1          SIGN BIT IN PROPER PLACE
*        --        ------
         V7        V2+V5          DONE READY FOR POST STORE
*        --        ------
         A2        B.IN
         A2        A2+A3
         A1        B.N
         B.IN      A2
         A2        3
         A2        A3*A2
         A1        A1-A3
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
         A2        A2+A2
         A0        A1+A2
         A2        B.INC3
         ,A0,A2    V7             POST STORE
*        ------    --
NOMORE   =         *
*

         S0        $fpistat,

         JSM       NOEFI
         EFI
NOEFI    =         *
*
         EXIT      NAME=EXPAND31
         END
