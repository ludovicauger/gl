         IDENT     PACK31
         ENTRY     PACK31

         EXT       $fpistat

******************************************************************
*
*     SUBROUTINE PACK31(N,IN,OUT,NEXP,INC)
*
*        N        = VECTOR LENGTH PHYSICAL WORDS
*        IN(N)    = INPUT VECTOR
*        OUT(N/3+)= OUTPUT VECTOR
*        NEXP     = NUMBER OF BITS IN PACKED EXPONENT MAX=13
*        INC      = STRIDE THROUGH UNPACKED WORDS INC=1 DEFAULT
*
*
******************************************************************
*
*        THIS ROUTINE WILL PACK N CRAY WORDS DOWN TO N/3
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
RESDL    DEFB      TEMP           RESIDUAL
LASTVL   DEFB      TEMP
IN       DEFB      TEMP
OUT      DEFB      TEMP
NEXP     DEFB      TEMP
INC      DEFB      TEMP
DBIAS    DEFT      TEMP
MASK     DEFT      TEMP
LASTWD   DEFT      TEMP
*
*     SUBROUTINE PACK31(N,IN,OUT,NEXP,INC)
*
PACK31   ENTER     MODE=LIBRARY,TYPE=ADDRESS,PRELOAD=0,ALIGN=ON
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
         JSZ       NOODD
**
*     ODD CASE DONE HERE
*     LAST WORD OF OUTPUT WILL BE LOADED TO MASK IN LAST HALF
**
         A1        B.OUT
         A5        A5+1           INCREASE N BY 1 FOR RESIDUAL
         A7        A1+A5          LAST WORD ADDRESS OF IN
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
         B.N       A5             N=N/3 OR N/3+1 FOR ODD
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
         S2        <6
         S1        A3
         JAP       NOMORE         DONE VL=0
         S1        #S1&S2
         A3        S1
         A3        A3+1           FIRST SEG LENGTH
         A7        0              THIS IS USED FOR POST STORE ADDRESS
         T.LASTWD  S7             SAVE LAST WORD IF LOADED IN ODD CASE
         J         LOOP
         ALIGN
*
*REPEAT 2
LOOP     VL        A3
         B.LASTVL  A3             KEEP RECORD OF LAST VL
         A0        B.IN
         A1        3              SKIP INCREMENT
         A2        B.INC
         A1        A1*A2          TRUE INCREMENT
*         CPUTYPE
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S7        V6,A2          HOLD OR WILL MISS CHAIN ON SECOND PASS
CRAYMF     ENDIF
         V0        ,A0,A1         LOAD FIRST WORDS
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
         S2        >D'20          MASK FOR THIRD WORD
         S2        S2>1           AVOID SB
         V3        S2&V2          MASK WORD
*        --        ------
**
*   END CHAIN 1
**
         A1        B.IN
         A2        B.INC
         A0        A1+A2          ADDRESS OF EVEN
         A1        3              SKIP INCREMENT
         A1        A1*A2          TRUE SKIP INCREMENT
         S2        <D'20
         A4        D'48
*         CPUTYPE
CRAYMF     IFC       /"$CPU"/,EQ,/CRAY 1/
         S7        V1,A2          HOLD FOR CHAIN
CRAYMF     ENDIF
         V6        ,A0,A1         LOAD SECOND WORD
*        --        ------
         A1        B.NEXP
         A2        D'28
         A4        A1+A2          LEFT MASK SIZE
         S2        <D'20
         S2        S2<A4
         S1        T.DBIAS        DELTA BIAS
         V2        S1+V6          REDUCE EXPONENT BIAS
*        --        -----
         V4        +FV2           FORCE ZERO ON UNDERFLOW
*        --        ----
         A1        D'6
         A2        B.NEXP
         V5        S2&V4          MASK ALL BUT SIGN BIT
*        --        ------
         A2        A2+A1          SHIFT COUNT
         V1        V5>A2          WORD MIDWAY
*        --        ------

**
*   END CHAIN 2
**
         A1        B.OUT
         A0        B.OUT
         A1        A1+A7
         A7        A3
         B.OUT     A1             NEW OUT ADDRESS FOR NEXT PASS
         CMR
         ,A0,1     V7             POST STORE (FIRST PASS IS JUNK)
*        --        ------
         A1        D'63
         V5        V6>A1          ORGINAL SECOND WORD OVER FOR SB
*        --        ------
         V4        V3+V1          FIRST WORD PLUS SECOND WORD
*        --        ------
         S1        >1             SB MASK
         V2        S1&V0          EXTRACT FIRST WORD SB
*        --        ------
**
*   END CHAIN 3
**
         A1        D'42
         V0        V5<A1          SECOND WORD SB IN PROPER PLACE
*        --        ------
         V3        V2!V0          SIGN BITS IN ONE MASK
*        --        ------
         V7        V4+V3          SIGN BITS ADDED TO WORDS 1 AND 2
*        --        ------
**
*   END CHAIN 4
**
         A4        B.IN
         A1        3              SKIP INCREMENT
         A2        B.INC
         A5        A2+A2          OFFSET FROM BASE OF IN
         A1        A1*A2          TRUE INCREMENT
         A0        A5+A4          ADDRESS
         V0        ,A0,A1         LOAD THIRD WORD
*        --        ------
         S1        T.DBIAS        (NEG BIAS DELTA)
         V6        S1+V0          REDUE EXPONENT BIAS
*        --        -----
         V1        +FV6           FORCE ZERO ON UNDERFLOW
*        --        ----
         A5        D'27
         A1        B.NEXP
         A5        A5+A1          HOW MUCH TO SHIFT
         V2        V1>A5          SHIFT OVER RIGHT
*        --        ------
         S2        <D'21          MASK FOR THIRD WORD
         V3        S2&V2          MASK WORD
*        --        ------
**
*   END CHAIN 5
**
         S1        >D'1           FOR SIGN BIT
         V2        S1&V0          MASK SIGN BIT
*        --        ------
         A1        D'42           WHERE TO MOVE THE SIGN BIT
         V5        V2>A1          MOVE THE SIGN BIT
*        --        ------
         V6        V7+V5          BUT THE SIGN BIT IN PREVIOUS WORDS
*        --        ------
**
*   END CHAIN 6
**
         V7        V6+V3          PUT THIRD WORD WITH THE REST
*        --        ------
**
*   END CHAIN 7
**
*
         A1        B.N
         A1        A1-A3          REDUCE N BY VL
         B.N       A1
         A1        B.IN
         A2        B.INC
         A4        3
         A2        A2*A4
         A3        A2*A3          HOW MUCH TO INCREASE IN
         A1        A3+A1
         B.IN      A1
         A1        B.N
         A0        -A1
         A3        D'64
         JAM       LOOP
**
*   END LOOP
**
         A0        B.OUT
         ,A0,1     V7             POST STORE
*        -----     --
**
* CHECK AGAIN FOR ODD CASE
**
         A0        B.RESDL        GET RESIDUAL
         JAZ       NOMORE
ODDSTORE =         *
         A1        B.LASTVL
         A1        A1-1           POINTER INTO V7
         A2        B.OUT
         A2        A2+A1          LAST ADDRESS STORED TO
         S1        T.LASTWD
         A4        B.RESDL
         A5        3
         A5        A5-A4          HOW MANY GOOD WORDS IN LASTWD
         A6        D'21
         A6        A6*A5          MASK SIZE -1
         A6        A6+1
         S3        <D'64
         S2        0
         S2        S2,S3<A6       TO MASK OFF WORDS FROM MEMORY
         S1        S1&S2          MEMORY WORDS MASKED
         S3        V7,A1          GET LAST ODD WORD FROM V7
         S3        #S2&S3         WORD FROM V7 MASKED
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
         EXIT      NAME=PACK31
         END
