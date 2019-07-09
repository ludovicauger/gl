! Routines from https://github.com/gayfulin/SPG packaged into a single (f90) file
! Quick and dirty, if ever phased to the common reference it should be done
!  differently, possibly put under utilities/spg with original file structure
! Ole Vignes, 09.11.2017
!
!--------------------------------------------------------------------------------
!Origin: 'fft99f.f'
Module FFT
Contains

  SUBROUTINE FFT99(A,WORK,TRIGS,IFAX,INC,JUMP,N,LOT,ISIGN)
! C
! C PURPOSE      PERFORMS MULTIPLE FAST FOURIER TRANSFORMS.  THIS PACKAGE
! C              WILL PERFORM A NUMBER OF SIMULTANEOUS REAL/HALF-COMPLEX
! C              PERIODIC FOURIER TRANSFORMS OR CORRESPONDING INVERSE
! C              TRANSFORMS, I.E.  GIVEN A SET OF REAL DATA VECTORS, THE
! C              PACKAGE RETURNS A SET OF 'HALF-COMPLEX' FOURIER
! C              COEFFICIENT VECTORS, OR VICE VERSA.  THE LENGTH OF THE
! C              TRANSFORMS MUST BE AN EVEN NUMBER GREATER THAN 4 THAT HAS
! C              NO OTHER FACTORS EXCEPT POSSIBLY POWERS OF 2, 3, AND 5.
! C              THIS IS AN ALL FORTRAN VERSION OF THE CRAYLIB PACKAGE
! C              THAT IS MOSTLY WRITTEN IN CAL.
! C
! C              THE PACKAGE FFT99F CONTAINS SEVERAL USER-LEVEL ROUTINES:
! C
! C            SUBROUTINE SET99
! C                AN INITIALIZATION ROUTINE THAT MUST BE CALLED ONCE
! C                BEFORE A SEQUENCE OF CALLS TO THE FFT ROUTINES
! C                (PROVIDED THAT N IS NOT CHANGED).
! C
! C            SUBROUTINES FFT99 AND FFT991
! C                TWO FFT ROUTINES THAT RETURN SLIGHTLY DIFFERENT
! C                ARRANGEMENTS OF THE DATA IN GRIDPOINT SPACE.
! C
! C
! C ACCESS       THIS FORTRAN VERSION MAY BE ACCESSED WITH
! C
! C                   *FORTRAN,P=XLIB,SN=FFT99F
! C
! C              TO ACCESS THE CRAY OBJECT CODE, CALLING THE USER ENTRY
! C              POINTS FROM A CRAY PROGRAM IS SUFFICIENT.  THE SOURCE
! C              FORTRAN AND CAL CODE FOR THE CRAYLIB VERSION MAY BE
! C              ACCESSED USING
! C
! C                   FETCH P=CRAYLIB,SN=FFT99
! C                   FETCH P=CRAYLIB,SN=CAL99
! C
! C USAGE        LET N BE OF THE FORM 2**P * 3**Q * 5**R, WHERE P .GE. 1,
! C              Q .GE. 0, AND R .GE. 0.  THEN A TYPICAL SEQUENCE OF
! C              CALLS TO TRANSFORM A GIVEN SET OF REAL VECTORS OF LENGTH
! C              N TO A SET OF 'HALF-COMPLEX' FOURIER COEFFICIENT VECTORS
! C              OF LENGTH N IS
! C
! C                   DIMENSION IFAX(13),TRIGS(3*N/2+1),A(M*(N+2)),
! C                  +          WORK(M*(N+1))
! C
! C                   CALL SET99 (TRIGS, IFAX, N)
! C                   CALL FFT99 (A,WORK,TRIGS,IFAX,INC,JUMP,N,M,ISIGN)
! C
! C              SEE THE INDIVIDUAL WRITE-UPS FOR SET99, FFT99, AND
! C              FFT991 BELOW, FOR A DETAILED DESCRIPTION OF THE
! C              ARGUMENTS.
! C
! C HISTORY      THE PACKAGE WAS WRITTEN BY CLIVE TEMPERTON AT ECMWF IN
! C              NOVEMBER, 1978.  IT WAS MODIFIED, DOCUMENTED, AND TESTED
! C              FOR NCAR BY RUSS REW IN SEPTEMBER, 1980.
! C
! C-----------------------------------------------------------------------
! C
! C SUBROUTINE SET99 (TRIGS, IFAX, N)
! C
! C PURPOSE      A SET-UP ROUTINE FOR FFT99 AND FFT991.  IT NEED ONLY BE
! C              CALLED ONCE BEFORE A SEQUENCE OF CALLS TO THE FFT
! C              ROUTINES (PROVIDED THAT N IS NOT CHANGED).
! C
! C ARGUMENT     IFAX(13),TRIGS(3*N/2+1)
! C DIMENSIONS
! C
! C ARGUMENTS
! C
! C ON INPUT     TRIGS
! C               A FLOATING POINT ARRAY OF DIMENSION 3*N/2 IF N/2 IS
! C               EVEN, OR 3*N/2+1 IF N/2 IS ODD.
! C
! C              IFAX
! C               AN INTEGER ARRAY.  THE NUMBER OF ELEMENTS ACTUALLY USED
! C               WILL DEPEND ON THE FACTORIZATION OF N.  DIMENSIONING
! C               IFAX FOR 13 SUFFICES FOR ALL N LESS THAN A MILLION.
! C
! C              N
! C               AN EVEN NUMBER GREATER THAN 4 THAT HAS NO PRIME FACTOR
! C               GREATER THAN 5.  N IS THE LENGTH OF THE TRANSFORMS (SEE
! C               THE DOCUMENTATION FOR FFT99 AND FFT991 FOR THE
! C               DEFINITIONS OF THE TRANSFORMS).
! C
! C ON OUTPUT    IFAX
! C               CONTAINS THE FACTORIZATION OF N/2.  IFAX(1) IS THE
! C               NUMBER OF FACTORS, AND THE FACTORS THEMSELVES ARE STORED
! C               IN IFAX(2),IFAX(3),...  IF SET99 IS CALLED WITH N ODD,
! C               OR IF N HAS ANY PRIME FACTORS GREATER THAN 5, IFAX(1)
! C               IS SET TO -99.
! C
! C              TRIGS
! C               AN ARRAY OF TRIGONOMETRIC FUNCTION VALUES SUBSEQUENTLY
! C               USED BY THE FFT ROUTINES.
! C
! C-----------------------------------------------------------------------
! C
! C SUBROUTINE FFT991 (A,WORK,TRIGS,IFAX,INC,JUMP,N,M,ISIGN)
! C                       AND
! C SUBROUTINE FFT99 (A,WORK,TRIGS,IFAX,INC,JUMP,N,M,ISIGN)
! C
! C PURPOSE      PERFORM A NUMBER OF SIMULTANEOUS REAL/HALF-COMPLEX
! C              PERIODIC FOURIER TRANSFORMS OR CORRESPONDING INVERSE
! C              TRANSFORMS, USING ORDINARY SPATIAL ORDER OF GRIDPOINT
! C              VALUES (FFT991) OR EXPLICIT CYCLIC CONTINUITY IN THE
! C              GRIDPOINT VALUES (FFT99).  GIVEN A SET
! C              OF REAL DATA VECTORS, THE PACKAGE RETURNS A SET OF
! C              'HALF-COMPLEX' FOURIER COEFFICIENT VECTORS, OR VICE
! C              VERSA.  THE LENGTH OF THE TRANSFORMS MUST BE AN EVEN
! C              NUMBER THAT HAS NO OTHER FACTORS EXCEPT POSSIBLY POWERS
! C              OF 2, 3, AND 5.  THESE VERSION OF FFT991 AND FFT99 ARE
! C              OPTIMIZED FOR USE ON THE CRAY-1.
! C
! C ARGUMENT     A(M*(N+2)), WORK(M*(N+1)), TRIGS(3*N/2+1), IFAX(13)
! C DIMENSIONS
! C
! C ARGUMENTS
! C
! C ON INPUT     A
! C               AN ARRAY OF LENGTH M*(N+2) CONTAINING THE INPUT DATA
! C               OR COEFFICIENT VECTORS.  THIS ARRAY IS OVERWRITTEN BY
! C               THE RESULTS.
! C
! C              WORK
! C               A WORK ARRAY OF DIMENSION M*(N+1)
! C
! C              TRIGS
! C               AN ARRAY SET UP BY SET99, WHICH MUST BE CALLED FIRST.
! C
! C              IFAX
! C               AN ARRAY SET UP BY SET99, WHICH MUST BE CALLED FIRST.
! C
! C              INC
! C               THE INCREMENT (IN WORDS) BETWEEN SUCCESSIVE ELEMENTS OF
! C               EACH DATA OR COEFFICIENT VECTOR (E.G.  INC=1 FOR
! C               CONSECUTIVELY STORED DATA).
! C
! C              JUMP
! C               THE INCREMENT (IN WORDS) BETWEEN THE FIRST ELEMENTS OF
! C               SUCCESSIVE DATA OR COEFFICIENT VECTORS.  ON THE CRAY-1,
! C               TRY TO ARRANGE DATA SO THAT JUMP IS NOT A MULTIPLE OF 8
! C               (TO AVOID MEMORY BANK CONFLICTS).  FOR CLARIFICATION OF
! C               INC AND JUMP, SEE THE EXAMPLES BELOW.
! C
! C              N
! C               THE LENGTH OF EACH TRANSFORM (SEE DEFINITION OF
! C               TRANSFORMS, BELOW).
! C
! C              M
! C               THE NUMBER OF TRANSFORMS TO BE DONE SIMULTANEOUSLY.
! C
! C              ISIGN
! C               = +1 FOR A TRANSFORM FROM FOURIER COEFFICIENTS TO
! C                    GRIDPOINT VALUES.
! C               = -1 FOR A TRANSFORM FROM GRIDPOINT VALUES TO FOURIER
! C                    COEFFICIENTS.
! C
! C ON OUTPUT    A
! C               IF ISIGN = +1, AND M COEFFICIENT VECTORS ARE SUPPLIED
! C               EACH CONTAINING THE SEQUENCE:
! C
! C               A(0),B(0),A(1),B(1),...,A(N/2),B(N/2)  (N+2 VALUES)
! C
! C               THEN THE RESULT CONSISTS OF M DATA VECTORS EACH
! C               CONTAINING THE CORRESPONDING N+2 GRIDPOINT VALUES:
! C
! C               FOR FFT991, X(0), X(1), X(2),...,X(N-1),0,0.
! C               FOR FFT99, X(N-1),X(0),X(1),X(2),...,X(N-1),X(0).
! C                   (EXPLICIT CYCLIC CONTINUITY)
! C
! C               WHEN ISIGN = +1, THE TRANSFORM IS DEFINED BY:
! C                 X(J)=SUM(K=0,...,N-1)(C(K)*EXP(2*I*J*K*PI/N))
! C                 WHERE C(K)=A(K)+I*B(K) AND C(N-K)=A(K)-I*B(K)
! C                 AND I=SQRT (-1)
! C
! C               IF ISIGN = -1, AND M DATA VECTORS ARE SUPPLIED EACH
! C               CONTAINING A SEQUENCE OF GRIDPOINT VALUES X(J) AS
! C               DEFINED ABOVE, THEN THE RESULT CONSISTS OF M VECTORS
! C               EACH CONTAINING THE CORRESPONDING FOURIER COFFICIENTS
! C               A(K), B(K), 0 .LE. K .LE N/2.
! C
! C               WHEN ISIGN = -1, THE INVERSE TRANSFORM IS DEFINED BY:
! C                 C(K)=(1/N)*SUM(J=0,...,N-1)(X(J)*EXP(-2*I*J*K*PI/N))
! C                 WHERE C(K)=A(K)+I*B(K) AND I=SQRT(-1)
! C
! C               A CALL WITH ISIGN=+1 FOLLOWED BY A CALL WITH ISIGN=-1
! C               (OR VICE VERSA) RETURNS THE ORIGINAL DATA.
! C
! C               NOTE: THE FACT THAT THE GRIDPOINT VALUES X(J) ARE REAL
! C               IMPLIES THAT B(0)=B(N/2)=0.  FOR A CALL WITH ISIGN=+1,
! C               IT IS NOT ACTUALLY NECESSARY TO SUPPLY THESE ZEROS.
! C
! C EXAMPLES      GIVEN 19 DATA VECTORS EACH OF LENGTH 64 (+2 FOR EXPLICIT
! C               CYCLIC CONTINUITY), COMPUTE THE CORRESPONDING VECTORS OF
! C               FOURIER COEFFICIENTS.  THE DATA MAY, FOR EXAMPLE, BE
! C               ARRANGED LIKE THIS:
! C
! C FIRST DATA   A(1)=    . . .                A(66)=             A(70)
! C VECTOR       X(63) X(0) X(1) X(2) ... X(63) X(0)  (4 EMPTY LOCATIONS)
! C
! C SECOND DATA  A(71)=   . . .                                  A(140)
! C VECTOR       X(63) X(0) X(1) X(2) ... X(63) X(0)  (4 EMPTY LOCATIONS)
! C
! C               AND SO ON.  HERE INC=1, JUMP=70, N=64, M=19, ISIGN=-1,
! C               AND FFT99 SHOULD BE USED (BECAUSE OF THE EXPLICIT CYCLIC
! C               CONTINUITY).
! C
! C               ALTERNATIVELY THE DATA MAY BE ARRANGED LIKE THIS:
! C
! C                FIRST         SECOND                          LAST
! C                DATA          DATA                            DATA
! C                VECTOR        VECTOR                          VECTOR
! C
! C                 A(1)=         A(2)=                           A(19)=
! C
! C                 X(63)         X(63)       . . .               X(63)
! C        A(20)=   X(0)          X(0)        . . .               X(0)
! C        A(39)=   X(1)          X(1)        . . .               X(1)
! C                  .             .                               .
! C                  .             .                               .
! C                  .             .                               .
! C
! C               IN WHICH CASE WE HAVE INC=19, JUMP=1, AND THE REMAINING
! C               PARAMETERS ARE THE SAME AS BEFORE.  IN EITHER CASE, EACH
! C               COEFFICIENT VECTOR OVERWRITES THE CORRESPONDING INPUT
! C               DATA VECTOR.
! C
! C-----------------------------------------------------------------------
    DIMENSION A(JUMP*LOT),WORK((N+1)*LOT),TRIGS(3*N/2+1),IFAX(13)
! C
! C     SUBROUTINE "FFT99" - MULTIPLE FAST REAL PERIODIC TRANSFORM
! C     CORRESPONDING TO OLD SCALAR ROUTINE FFT9
! C     PROCEDURE USED TO CONVERT TO HALF-LENGTH COMPLEX TRANSFORM
! C     IS GIVEN BY COOLEY, LEWIS AND WELCH (J. SOUND VIB., VOL. 12
! C     (1970), 315-337)
! C
! C     A IS THE ARRAY CONTAINING INPUT AND OUTPUT DATA
! C     WORK IS AN AREA OF SIZE (N+1)*LOT
! C     TRIGS IS A PREVIOUSLY PREPARED LIST OF TRIG FUNCTION VALUES
! C     IFAX IS A PREVIOUSLY PREPARED LIST OF FACTORS OF N/2
! C     INC IS THE INCREMENT WITHIN EACH DATA 'VECTOR'
! C         (E.G. INC=1 FOR CONSECUTIVELY STORED DATA)
! C     JUMP IS THE INCREMENT BETWEEN THE START OF EACH DATA VECTOR
! C     N IS THE LENGTH OF THE DATA VECTORS
! C     LOT IS THE NUMBER OF DATA VECTORS
! C     ISIGN = +1 FOR TRANSFORM FROM SPECTRAL TO GRIDPOINT
! C           = -1 FOR TRANSFORM FROM GRIDPOINT TO SPECTRAL
! C
! C     ORDERING OF COEFFICIENTS:
! C         A(0),B(0),A(1),B(1),A(2),B(2),...,A(N/2),B(N/2)
! C         WHERE B(0)=B(N/2)=0; (N+2) LOCATIONS REQUIRED
! C
! C     ORDERING OF DATA:
! C         X(N-1),X(0),X(1),X(2),...,X(N),X(0)
! C         I.E. EXPLICIT CYCLIC CONTINUITY; (N+2) LOCATIONS REQUIRED
! C
! C     VECTORIZATION IS ACHIEVED ON CRAY BY DOING THE TRANSFORMS IN
! C     PARALLEL
! C
! C     *** N.B. N IS ASSUMED TO BE AN EVEN NUMBER
! C
! C     DEFINITION OF TRANSFORMS:
! C     -------------------------
! C
! C     ISIGN=+1: X(J)=SUM(K=0,...,N-1)(C(K)*EXP(2*I*J*K*PI/N))
! C         WHERE C(K)=A(K)+I*B(K) AND C(N-K)=A(K)-I*B(K)
! C
! C     ISIGN=-1: A(K)=(1/N)*SUM(J=0,...,N-1)(X(J)*COS(2*J*K*PI/N))
! C               B(K)=-(1/N)*SUM(J=0,...,N-1)(X(J)*SIN(2*J*K*PI/N))
! C
! C
! C
! C
    NFAX=IFAX(1)
    NX=N+1
    NH=N/2
    INK=INC+INC
    IF (ISIGN.EQ.+1) GO TO 30
! C
! C     IF NECESSARY, TRANSFER DATA TO WORK AREA
    IGO=50
    IF (MOD(NFAX,2).EQ.1) GOTO 40
    IBASE=INC+1
    JBASE=1
    DO 20 L=1,LOT
       I=IBASE
       J=JBASE
!!CDIR$ IVDEP
       DO 10 M=1,N
          WORK(J)=A(I)
          I=I+INC
          J=J+1
10     CONTINUE
       IBASE=IBASE+JUMP
       JBASE=JBASE+NX
20  CONTINUE
!C
    IGO=60
    GO TO 40
!C
!C     PREPROCESSING (ISIGN=+1)
!C     ------------------------
!C
30  CONTINUE
    CALL FFT99A(A,WORK,TRIGS,INC,JUMP,N,LOT)
    IGO=60
!C
!C     COMPLEX TRANSFORM
!C     -----------------
!C
40  CONTINUE
    IA=INC+1
    LA=1
    DO 80 K=1,NFAX
       IF (IGO.EQ.60) GO TO 60
50     CONTINUE
       CALL VPASSM(A(IA),A(IA+INC),WORK(1),WORK(2),TRIGS, &
            &   INK,2,JUMP,NX,LOT,NH,IFAX(K+1),LA)
       IGO=60
       GO TO 70
60     CONTINUE
       CALL VPASSM(WORK(1),WORK(2),A(IA),A(IA+INC),TRIGS, &
            &    2,INK,NX,JUMP,LOT,NH,IFAX(K+1),LA)
       IGO=50
70     CONTINUE
       LA=LA*IFAX(K+1)
80  CONTINUE
!C
    IF (ISIGN.EQ.-1) GO TO 130
!C
!C     IF NECESSARY, TRANSFER DATA FROM WORK AREA
    IF (MOD(NFAX,2).EQ.1) GO TO 110
    IBASE=1
    JBASE=IA
    DO 100 L=1,LOT
       I=IBASE
       J=JBASE
!CDIR$ IVDEP
       DO 90 M=1,N
          A(J)=WORK(I)
          I=I+1
          J=J+INC
90     CONTINUE
       IBASE=IBASE+NX
       JBASE=JBASE+JUMP
100 CONTINUE
!C
!C     FILL IN CYCLIC BOUNDARY POINTS
110 CONTINUE
    IA=1
    IB=N*INC+1
!CDIR$ IVDEP
    DO 120 L=1,LOT
       A(IA)=A(IB)
       A(IB+INC)=A(IA+INC)
       IA=IA+JUMP
       IB=IB+JUMP
120 CONTINUE
    GO TO 140
!C
!C     POSTPROCESSING (ISIGN=-1):
!C     --------------------------
!C
130 CONTINUE
    CALL FFT99B(WORK,A,TRIGS,INC,JUMP,N,LOT)
!C
140 CONTINUE
    RETURN
  END  SUBROUTINE FFT99


  SUBROUTINE FFT99A(A,WORK,TRIGS,INC,JUMP,N,LOT)
    DIMENSION A(JUMP*LOT),WORK((N+1)*LOT),TRIGS(3*N/2+1)
!C
!C     SUBROUTINE FFT99A - PREPROCESSING STEP FOR FFT99, ISIGN=+1
!C     (SPECTRAL TO GRIDPOINT TRANSFORM)
!C
    NH=N/2
    NX=N+1
    INK=INC+INC
!C
!C     A(0) AND A(N/2)
    IA=1
    IB=N*INC+1
    JA=1
    JB=2
!CDIR$ IVDEP
    DO 10 L=1,LOT
       WORK(JA)=A(IA)+A(IB)
       WORK(JB)=A(IA)-A(IB)
       IA=IA+JUMP
       IB=IB+JUMP
       JA=JA+NX
       JB=JB+NX
10  CONTINUE
!C
!C     REMAINING WAVENUMBERS
    IABASE=2*INC+1
    IBBASE=(N-2)*INC+1
    JABASE=3
    JBBASE=N-1
!C
    DO 30 K=3,NH,2
       IA=IABASE
       IB=IBBASE
       JA=JABASE
       JB=JBBASE
       C=TRIGS(N+K)
       S=TRIGS(N+K+1)
!CDIR$ IVDEP
       DO 20 L=1,LOT
          WORK(JA)=(A(IA)+A(IB))- &
               &    (S*(A(IA)-A(IB))+C*(A(IA+INC)+A(IB+INC)))
          WORK(JB)=(A(IA)+A(IB))+ &
               &    (S*(A(IA)-A(IB))+C*(A(IA+INC)+A(IB+INC)))
          WORK(JA+1)=(C*(A(IA)-A(IB))-S*(A(IA+INC)+A(IB+INC)))+ &
               &    (A(IA+INC)-A(IB+INC))
          WORK(JB+1)=(C*(A(IA)-A(IB))-S*(A(IA+INC)+A(IB+INC)))- &
               &    (A(IA+INC)-A(IB+INC))
          IA=IA+JUMP
          IB=IB+JUMP
          JA=JA+NX
          JB=JB+NX
20     CONTINUE
       IABASE=IABASE+INK
       IBBASE=IBBASE-INK
       JABASE=JABASE+2
       JBBASE=JBBASE-2
30  CONTINUE
!C
    IF (IABASE.NE.IBBASE) GO TO 50
!C     WAVENUMBER N/4 (IF IT EXISTS)
    IA=IABASE
    JA=JABASE
!CDIR$ IVDEP
    DO 40 L=1,LOT
       WORK(JA)=2.0*A(IA)
       WORK(JA+1)=-2.0*A(IA+INC)
       IA=IA+JUMP
       JA=JA+NX
40  CONTINUE
!C
50  CONTINUE
    RETURN
  END  SUBROUTINE FFT99A


  SUBROUTINE FFT99B(WORK,A,TRIGS,INC,JUMP,N,LOT)
      DIMENSION WORK((N+1)*LOT),A(JUMP*LOT),TRIGS(3*N/2+1)
!C
!C     SUBROUTINE FFT99B - POSTPROCESSING STEP FOR FFT99, ISIGN=-1
!C     (GRIDPOINT TO SPECTRAL TRANSFORM)
!C
      NH=N/2
      NX=N+1
      INK=INC+INC
!C
!C     A(0) AND A(N/2)
      SCALE=1.0/FLOAT(N)
      IA=1
      IB=2
      JA=1
      JB=N*INC+1
!CDIR$ IVDEP
      DO 10 L=1,LOT
      A(JA)=SCALE*(WORK(IA)+WORK(IB))
      A(JB)=SCALE*(WORK(IA)-WORK(IB))
      A(JA+INC)=0.0
      A(JB+INC)=0.0
      IA=IA+NX
      IB=IB+NX
      JA=JA+JUMP
      JB=JB+JUMP
   10 CONTINUE
!C
!C     REMAINING WAVENUMBERS
      SCALE=0.5*SCALE
      IABASE=3
      IBBASE=N-1
      JABASE=2*INC+1
      JBBASE=(N-2)*INC+1
!C
      DO 30 K=3,NH,2
      IA=IABASE
      IB=IBBASE
      JA=JABASE
      JB=JBBASE
      C=TRIGS(N+K)
      S=TRIGS(N+K+1)
!CDIR$ IVDEP
      DO 20 L=1,LOT
      A(JA)=SCALE*((WORK(IA)+WORK(IB)) &
     &   +(C*(WORK(IA+1)+WORK(IB+1))+S*(WORK(IA)-WORK(IB))))
      A(JB)=SCALE*((WORK(IA)+WORK(IB)) &
     &   -(C*(WORK(IA+1)+WORK(IB+1))+S*(WORK(IA)-WORK(IB))))
      A(JA+INC)=SCALE*((C*(WORK(IA)-WORK(IB))-S*(WORK(IA+1)+WORK(IB+1))) &
     &    +(WORK(IB+1)-WORK(IA+1)))
      A(JB+INC)=SCALE*((C*(WORK(IA)-WORK(IB))-S*(WORK(IA+1)+WORK(IB+1))) &
     &    -(WORK(IB+1)-WORK(IA+1)))
      IA=IA+NX
      IB=IB+NX
      JA=JA+JUMP
      JB=JB+JUMP
   20 CONTINUE
      IABASE=IABASE+2
      IBBASE=IBBASE-2
      JABASE=JABASE+INK
      JBBASE=JBBASE-INK
   30 CONTINUE
!C
      IF (IABASE.NE.IBBASE) GO TO 50
!C     WAVENUMBER N/4 (IF IT EXISTS)
      IA=IABASE
      JA=JABASE
      SCALE=2.0*SCALE
!CDIR$ IVDEP
      DO 40 L=1,LOT
      A(JA)=SCALE*WORK(IA)
      A(JA+INC)=-SCALE*WORK(IA+1)
      IA=IA+NX
      JA=JA+JUMP
   40 CONTINUE
!C
   50 CONTINUE
      RETURN
  END  SUBROUTINE FFT99B


  SUBROUTINE FFT991(A,WORK,TRIGS,IFAX,INC,JUMP,N,LOT,ISIGN)
    DIMENSION A(JUMP*LOT),WORK((N+1)*LOT),TRIGS(3*N/2+1),IFAX(13)
! C
! C     SUBROUTINE "FFT991" - MULTIPLE REAL/HALF-COMPLEX PERIODIC
! C     FAST FOURIER TRANSFORM
! C
! C     SAME AS FFT99 EXCEPT THAT ORDERING OF DATA CORRESPONDS TO
! C     THAT IN MRFFT2
! C
! C     PROCEDURE USED TO CONVERT TO HALF-LENGTH COMPLEX TRANSFORM
! C     IS GIVEN BY COOLEY, LEWIS AND WELCH (J. SOUND VIB., VOL. 12
! C     (1970), 315-337)
! C
! C     A IS THE ARRAY CONTAINING INPUT AND OUTPUT DATA
! C     WORK IS AN AREA OF SIZE (N+1)*LOT
! C     TRIGS IS A PREVIOUSLY PREPARED LIST OF TRIG FUNCTION VALUES
! C     IFAX IS A PREVIOUSLY PREPARED LIST OF FACTORS OF N/2
! C     INC IS THE INCREMENT WITHIN EACH DATA 'VECTOR'
! C         (E.G. INC=1 FOR CONSECUTIVELY STORED DATA)
! C     JUMP IS THE INCREMENT BETWEEN THE START OF EACH DATA VECTOR
! C     N IS THE LENGTH OF THE DATA VECTORS
! C     LOT IS THE NUMBER OF DATA VECTORS
! C     ISIGN = +1 FOR TRANSFORM FROM SPECTRAL TO GRIDPOINT
! C           = -1 FOR TRANSFORM FROM GRIDPOINT TO SPECTRAL
! C
! C     ORDERING OF COEFFICIENTS:
! C         A(0),B(0),A(1),B(1),A(2),B(2),...,A(N/2),B(N/2)
! C         WHERE B(0)=B(N/2)=0; (N+2) LOCATIONS REQUIRED
! C
! C     ORDERING OF DATA:
! C         X(0),X(1),X(2),...,X(N-1)
! C
! C     VECTORIZATION IS ACHIEVED ON CRAY BY DOING THE TRANSFORMS IN
! C     PARALLEL
! C
! C     *** N.B. N IS ASSUMED TO BE AN EVEN NUMBER
! C
! C     DEFINITION OF TRANSFORMS:
! C     -------------------------
! C
! C     ISIGN=+1: X(J)=SUM(K=0,...,N-1)(C(K)*EXP(2*I*J*K*PI/N))
! C         WHERE C(K)=A(K)+I*B(K) AND C(N-K)=A(K)-I*B(K)
! C
! C     ISIGN=-1: A(K)=(1/N)*SUM(J=0,...,N-1)(X(J)*COS(2*J*K*PI/N))
! C               B(K)=-(1/N)*SUM(J=0,...,N-1)(X(J)*SIN(2*J*K*PI/N))
! C
! C
! C
      NFAX=IFAX(1)
      NX=N+1
      NH=N/2
      INK=INC+INC
      IF (ISIGN.EQ.+1) GO TO 30
!C
!C     IF NECESSARY, TRANSFER DATA TO WORK AREA
      IGO=50
      IF (MOD(NFAX,2).EQ.1) GOTO 40
      IBASE=1
      JBASE=1
      DO 20 L=1,LOT
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 10 M=1,N
      WORK(J)=A(I)
      I=I+INC
      J=J+1
   10 CONTINUE
      IBASE=IBASE+JUMP
      JBASE=JBASE+NX
   20 CONTINUE
!C
      IGO=60
      GO TO 40
!C
!C     PREPROCESSING (ISIGN=+1)
!C     ------------------------
!C
   30 CONTINUE
      CALL FFT99A(A,WORK,TRIGS,INC,JUMP,N,LOT)
      IGO=60
!C
!C     COMPLEX TRANSFORM
!C     -----------------
!C
   40 CONTINUE
      IA=1
      LA=1
      DO 80 K=1,NFAX
      IF (IGO.EQ.60) GO TO 60
   50 CONTINUE
      CALL VPASSM(A(IA),A(IA+INC),WORK(1),WORK(2),TRIGS,&
     &   INK,2,JUMP,NX,LOT,NH,IFAX(K+1),LA)
      IGO=60
      GO TO 70
   60 CONTINUE
      CALL VPASSM(WORK(1),WORK(2),A(IA),A(IA+INC),TRIGS,&
     &    2,INK,NX,JUMP,LOT,NH,IFAX(K+1),LA)
      IGO=50
   70 CONTINUE
      LA=LA*IFAX(K+1)
   80 CONTINUE
!C
      IF (ISIGN.EQ.-1) GO TO 130
!C
!C     IF NECESSARY, TRANSFER DATA FROM WORK AREA
      IF (MOD(NFAX,2).EQ.1) GO TO 110
      IBASE=1
      JBASE=1
      DO 100 L=1,LOT
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 90 M=1,N
      A(J)=WORK(I)
      I=I+1
      J=J+INC
   90 CONTINUE
      IBASE=IBASE+NX
      JBASE=JBASE+JUMP
  100 CONTINUE
!C
!C     FILL IN ZEROS AT END
  110 CONTINUE
      IB=N*INC+1
!CDIR$ IVDEP
      DO 120 L=1,LOT
      A(IB)=0.0
      A(IB+INC)=0.0
      IB=IB+JUMP
  120 CONTINUE
      GO TO 140
!C
!C     POSTPROCESSING (ISIGN=-1):
!C     --------------------------
!C
  130 CONTINUE
      CALL FFT99B(WORK,A,TRIGS,INC,JUMP,N,LOT)
!C
  140 CONTINUE
      RETURN
  END  SUBROUTINE FFT991


  SUBROUTINE SET99 (TRIGS, IFAX, N)
    DIMENSION IFAX(13),TRIGS(3*N/2+1)
!C
!C MODE 3 IS USED FOR REAL/HALF-COMPLEX TRANSFORMS.  IT IS POSSIBLE
!C TO DO COMPLEX/COMPLEX TRANSFORMS WITH OTHER VALUES OF MODE, BUT
!C DOCUMENTATION OF THE DETAILS WERE NOT AVAILABLE WHEN THIS ROUTINE
!C WAS WRITTEN.
!C
      DATA MODE /3/
      CALL FAX (IFAX, N, MODE)
      I = IFAX(1)
      IF (IFAX(I+1) .GT. 5 .OR. N .LE. 4) IFAX(1) = -99
      IF (IFAX(1) .LE. 0 ) THEN 
        WRITE(6,*) ' SET99 -- INVALID N'
        STOP 'SET99'
      ENDIF
      CALL FFTRIG (TRIGS, N, MODE)
      RETURN
  END  SUBROUTINE SET99


  SUBROUTINE FAX(IFAX,N,MODE)
    DIMENSION IFAX(13)
    NN=N
      IF (IABS(MODE).EQ.1) GO TO 10
      IF (IABS(MODE).EQ.8) GO TO 10
      NN=N/2
      IF ((NN+NN).EQ.N) GO TO 10
      IFAX(1)=-99
      RETURN
   10 K=1
!C     TEST FOR FACTORS OF 4
   20 IF (MOD(NN,4).NE.0) GO TO 30
      K=K+1
      IFAX(K)=4
      NN=NN/4
      IF (NN.EQ.1) GO TO 80
      GO TO 20
!C     TEST FOR EXTRA FACTOR OF 2
   30 IF (MOD(NN,2).NE.0) GO TO 40
      K=K+1
      IFAX(K)=2
      NN=NN/2
      IF (NN.EQ.1) GO TO 80
!C     TEST FOR FACTORS OF 3
   40 IF (MOD(NN,3).NE.0) GO TO 50
      K=K+1
      IFAX(K)=3
      NN=NN/3
      IF (NN.EQ.1) GO TO 80
      GO TO 40
!C     NOW FIND REMAINING FACTORS
   50 L=5
      INC=2
!C     INC ALTERNATELY TAKES ON VALUES 2 AND 4
   60 IF (MOD(NN,L).NE.0) GO TO 70
      K=K+1
      IFAX(K)=L
      NN=NN/L
      IF (NN.EQ.1) GO TO 80
      GO TO 60
   70 L=L+INC
      INC=6-INC
      GO TO 60
   80 IFAX(1)=K-1
!C     IFAX(1) CONTAINS NUMBER OF FACTORS
      NFAX=IFAX(1)
!C     SORT FACTORS INTO ASCENDING ORDER
      IF (NFAX.EQ.1) GO TO 110
      DO 100 II=2,NFAX
      ISTOP=NFAX+2-II
      DO 90 I=2,ISTOP
      IF (IFAX(I+1).GE.IFAX(I)) GO TO 90
      ITEM=IFAX(I)
      IFAX(I)=IFAX(I+1)
      IFAX(I+1)=ITEM
   90 CONTINUE
  100 CONTINUE
  110 CONTINUE
      RETURN
  END  SUBROUTINE FAX


  SUBROUTINE FFTRIG(TRIGS,N,MODE)
      DIMENSION TRIGS(3*N/2+1)
      PI=2.0*ASIN(1.0)
      IMODE=IABS(MODE)
      NN=N
      IF (IMODE.GT.1.AND.IMODE.LT.6) NN=N/2
      DEL=(PI+PI)/FLOAT(NN)
      L=NN+NN
      DO 10 I=1,L,2
      ANGLE=0.5*FLOAT(I-1)*DEL
      TRIGS(I)=COS(ANGLE)
      TRIGS(I+1)=SIN(ANGLE)
   10 CONTINUE
      IF (IMODE.EQ.1) RETURN
      IF (IMODE.EQ.8) RETURN
      DEL=0.5*DEL
      NH=(NN+1)/2
      L=NH+NH
      LA=NN+NN
      DO 20 I=1,L,2
      ANGLE=0.5*FLOAT(I-1)*DEL
      TRIGS(LA+I)=COS(ANGLE)
      TRIGS(LA+I+1)=SIN(ANGLE)
   20 CONTINUE
      IF (IMODE.LE.3) RETURN
      DEL=0.5*DEL
      LA=LA+NN
      IF (MODE.EQ.5) GO TO 40
      DO 30 I=2,NN
      ANGLE=FLOAT(I-1)*DEL
      TRIGS(LA+I)=2.0*SIN(ANGLE)
   30 CONTINUE
      RETURN
   40 CONTINUE
      DEL=0.5*DEL
      DO 50 I=2,N
      ANGLE=FLOAT(I-1)*DEL
      TRIGS(LA+I)=SIN(ANGLE)
   50 CONTINUE
      RETURN
  END  SUBROUTINE FFTRIG


  SUBROUTINE VPASSM(A,B,C,D,TRIGS,INC1,INC2,INC3,INC4,LOT,N,IFAC,LA)
      DIMENSION A((N+1)*2*LOT),B((N+1)*2*LOT),&
     &          C((N+1)*2*LOT),D((N+1)*2*LOT),&
     &          TRIGS(3*N/2+1)
! C
! C     SUBROUTINE "VPASSM" - MULTIPLE VERSION OF "VPASSA"
! C     PERFORMS ONE PASS THROUGH DATA
! C     AS PART OF MULTIPLE COMPLEX FFT ROUTINE
! C     A IS FIRST REAL INPUT VECTOR
! C     B IS FIRST IMAGINARY INPUT VECTOR
! C     C IS FIRST REAL OUTPUT VECTOR
! C     D IS FIRST IMAGINARY OUTPUT VECTOR
! C     TRIGS IS PRECALCULATED TABLE OF SINES " COSINES
! C     INC1 IS ADDRESSING INCREMENT FOR A AND B
! C     INC2 IS ADDRESSING INCREMENT FOR C AND D
! C     INC3 IS ADDRESSING INCREMENT BETWEEN A"S & B"S
! C     INC4 IS ADDRESSING INCREMENT BETWEEN C"S & D"S
! C     LOT IS THE NUMBER OF VECTORS
! C     N IS LENGTH OF VECTORS
! C     IFAC IS CURRENT FACTOR OF N
! C     LA IS PRODUCT OF PREVIOUS FACTORS
! C
      DATA SIN36/0.587785252292473/,COS36/0.809016994374947/,&
     &     SIN72/0.951056516295154/,COS72/0.309016994374947/,&
     &     SIN60/0.866025403784437/
!C
      M=N/IFAC
      IINK=M*INC1
      JINK=LA*INC2
      JUMP=(IFAC-1)*JINK
      IBASE=0
      JBASE=0
      IGO=IFAC-1
      IF (IGO.GT.4) RETURN
      GO TO (10,50,90,130),IGO
!C
!C     CODING FOR FACTOR 2
!C
   10 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      DO 20 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 15 IJK=1,LOT
      C(JA+J)=A(IA+I)+A(IB+I)
      D(JA+J)=B(IA+I)+B(IB+I)
      C(JB+J)=A(IA+I)-A(IB+I)
      D(JB+J)=B(IA+I)-B(IB+I)
      I=I+INC3
      J=J+INC4
   15 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
   20 CONTINUE
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      JBASE=JBASE+JUMP
      DO 40 K=LA1,M,LA
      KB=K+K-2
      C1=TRIGS(KB+1)
      S1=TRIGS(KB+2)
      DO 30 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 25 IJK=1,LOT
      C(JA+J)=A(IA+I)+A(IB+I)
      D(JA+J)=B(IA+I)+B(IB+I)
      C(JB+J)=C1*(A(IA+I)-A(IB+I))-S1*(B(IA+I)-B(IB+I))
      D(JB+J)=S1*(A(IA+I)-A(IB+I))+C1*(B(IA+I)-B(IB+I))
      I=I+INC3
      J=J+INC4
   25 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
   30 CONTINUE
      JBASE=JBASE+JUMP
   40 CONTINUE
      RETURN
!C
!C     CODING FOR FACTOR 3
!C
   50 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      DO 60 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 55 IJK=1,LOT
      C(JA+J)=A(IA+I)+(A(IB+I)+A(IC+I))
      D(JA+J)=B(IA+I)+(B(IB+I)+B(IC+I))
      C(JB+J)=(A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))
      C(JC+J)=(A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))
      D(JB+J)=(B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I)))
      D(JC+J)=(B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I)))
      I=I+INC3
      J=J+INC4
   55 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
   60 CONTINUE
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      JBASE=JBASE+JUMP
      DO 80 K=LA1,M,LA
      KB=K+K-2
      KC=KB+KB
      C1=TRIGS(KB+1)
      S1=TRIGS(KB+2)
      C2=TRIGS(KC+1)
      S2=TRIGS(KC+2)
      DO 70 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 65 IJK=1,LOT
      C(JA+J)=A(IA+I)+(A(IB+I)+A(IC+I))
      D(JA+J)=B(IA+I)+(B(IB+I)+B(IC+I))
      C(JB+J)= &
     &    C1*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))) &
     &   -S1*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
      D(JB+J)= &
     &    S1*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))) &
     &   +C1*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
      C(JC+J)= &
     &    C2*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))) &
     &   -S2*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
      D(JC+J)= &
     &    S2*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))) &
     &   +C2*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
      I=I+INC3
      J=J+INC4
   65 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
   70 CONTINUE
      JBASE=JBASE+JUMP
   80 CONTINUE
      RETURN
!C
!C     CODING FOR FACTOR 4
!C
   90 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      ID=IC+IINK
      JD=JC+JINK
      DO 100 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 95 IJK=1,LOT
      C(JA+J)=(A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
      C(JC+J)=(A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I))
      D(JA+J)=(B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
      D(JC+J)=(B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I))
      C(JB+J)=(A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I))
      C(JD+J)=(A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I))
      D(JB+J)=(B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I))
      D(JD+J)=(B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I))
      I=I+INC3
      J=J+INC4
   95 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
  100 CONTINUE
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      JBASE=JBASE+JUMP
      DO 120 K=LA1,M,LA
      KB=K+K-2
      KC=KB+KB
      KD=KC+KB
      C1=TRIGS(KB+1)
      S1=TRIGS(KB+2)
      C2=TRIGS(KC+1)
      S2=TRIGS(KC+2)
      C3=TRIGS(KD+1)
      S3=TRIGS(KD+2)
      DO 110 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 105 IJK=1,LOT
      C(JA+J)=(A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
      D(JA+J)=(B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
      C(JC+J)= &
     &    C2*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I))) &
     &   -S2*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
      D(JC+J)= &
     &    S2*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I))) &
     &   +C2*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
      C(JB+J)= &
     &    C1*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I))) &
     &   -S1*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
      D(JB+J)= &
     &    S1*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I))) &
     &   +C1*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
      C(JD+J)= &
     &    C3*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I))) &
     &   -S3*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
      D(JD+J)= &
     &    S3*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I))) &
     &   +C3*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
      I=I+INC3
      J=J+INC4
  105 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
  110 CONTINUE
      JBASE=JBASE+JUMP
  120 CONTINUE
      RETURN
!C
!C     CODING FOR FACTOR 5
!C
  130 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      ID=IC+IINK
      JD=JC+JINK
      IE=ID+IINK
      JE=JD+JINK
      DO 140 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 135 IJK=1,LOT
      C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
      D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
      C(JB+J)=(A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
     &  -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))
      C(JE+J)=(A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
     &  +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))
      D(JB+J)=(B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
     &  +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I)))
      D(JE+J)=(B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
     &  -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I)))
      C(JC+J)=(A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
     &  -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))
      C(JD+J)=(A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
     &  +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))
      D(JC+J)=(B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
     &  +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I)))
      D(JD+J)=(B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
     &  -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I)))
      I=I+INC3
      J=J+INC4
  135 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
  140 CONTINUE
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      JBASE=JBASE+JUMP
      DO 160 K=LA1,M,LA
      KB=K+K-2
      KC=KB+KB
      KD=KC+KB
      KE=KD+KB
      C1=TRIGS(KB+1)
      S1=TRIGS(KB+2)
      C2=TRIGS(KC+1)
      S2=TRIGS(KC+2)
      C3=TRIGS(KD+1)
      S3=TRIGS(KD+2)
      C4=TRIGS(KE+1)
      S4=TRIGS(KE+2)
      DO 150 L=1,LA
      I=IBASE
      J=JBASE
!CDIR$ IVDEP
      DO 145 IJK=1,LOT
      C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
      D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
      C(JB+J)= &
     &    C1*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
     &      -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))) &
     &   -S1*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
     &      +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
      D(JB+J)= &
     &    S1*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
     &      -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))) &
     &   +C1*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
     &      +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
      C(JE+J)= &
     &    C4*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
     &      +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))) &
     &   -S4*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
     &      -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
      D(JE+J)= &
     &    S4*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
     &      +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))) &
     &   +C4*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
     &      -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
      C(JC+J)= &
     &    C2*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
     &      -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))) &
     &   -S2*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
     &      +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
      D(JC+J)= &
     &    S2*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
     &      -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))) &
     &   +C2*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
     &      +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
      C(JD+J)= &
     &    C3*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
     &      +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))) &
     &   -S3*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
     &      -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
      D(JD+J)= &
     &    S3*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
     &      +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))) &
     &   +C3*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
     &      -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
      I=I+INC3
      J=J+INC4
  145 CONTINUE
      IBASE=IBASE+INC1
      JBASE=JBASE+INC2
  150 CONTINUE
      JBASE=JBASE+JUMP
  160 CONTINUE
      RETURN
  END  SUBROUTINE VPASSM

End Module FFT
!--------------------------------------------------------------------------------
!Origin: 'rng/ggnml.f'
! C   IMSL ROUTINE NAME   - GGNML                                         GGNH0010
! C
! C-----------------------------------------------------------------------
! C
! C   COMPUTER            - DGC/SINGLE
! C
! C   LATEST REVISION     - JUNE 1, 1980
! C
! C   PURPOSE             - NORMAL OR GAUSSIAN RANDOM DEVIATE GENERATOR
! C
! C   USAGE               - CALL GGNML (DSEED,NR,R)
! C
! C   ARGUMENTS    DSEED  - INPUT/OUTPUT DOUBLE PRECISION VARIABLE
! C                           ASSIGNED AN INTEGER VALUE IN THE
! C                           EXCLUSIVE RANGE (1.D0, 2147483647.D0).
! C                           DSEED IS REPLACED BY A NEW VALUE TO BE
! C                           USED IN A SUBSEQUENT CALL.
! C                NR     - INPUT NUMBER OF DEVIATES TO BE GENERATED.
! C                R      - OUTPUT VECTOR OF LENGTH NR CONTAINING THE
! C                           NORMAL (0,1) RANDOM NUMBERS.
! C
! C   PRECISION/HARDWARE  - SINGLE/ALL
! C
! C   REQD. IMSL ROUTINES - GGUBS,MDNRIS,MERFI,UERTST,UGETIO
! C
! C   NOTATION            - INFORMATION ON SPECIAL NOTATION AND
! C                           CONVENTIONS IS AVAILABLE IN THE MANUAL
! C                           INTRODUCTION OR THROUGH IMSL ROUTINE UHELP
! C
! C   COPYRIGHT           - 1980 BY IMSL, INC. ALL RIGHTS RESERVED.
! C
! C   WARRANTY            - IMSL WARRANTS ONLY THAT IMSL TESTING HAS BEEN
! C                           APPLIED TO THIS CODE. NO OTHER WARRANTY,
! C                           EXPRESSED OR IMPLIED, IS APPLICABLE.
! C
! C-----------------------------------------------------------------------
! C

SUBROUTINE GGNML  (DSEED,NR,R)
!C
!C                                  SPECIFICATIONS FOR ARGUMENTS
  INTEGER            NR
  REAL               R(NR)
  DOUBLE PRECISION   DSEED
!C                                  SPECIFICATIONS FOR LOCAL VARIABLES
  INTEGER             IER
!C                                  FIRST EXECUTABLE STATEMENT
!C                                  GET NR RANDOM NUMBERS
  CALL GGUBS(DSEED,NR,R)
!C                                  TRANSFORMS EACH UNIFORM DEVIATE
  DO I=1,NR
     CALL MDNRIS(R(I),R(I),IER)
  ENDDO
  RETURN
END SUBROUTINE GGNML
      
!--------------------------------------------------------------------------------
!Origin: 'rng/ggubs.f'
! C   IMSL ROUTINE NAME   - GGUBS                                         GGUS0010
! C
! C-----------------------------------------------------------------------
! C
! C   COMPUTER            - DGC/SINGLE
! C
! C   LATEST REVISION     - JUNE 1, 1980
! C
! C   PURPOSE             - BASIC UNIFORM (0,1) PSEUDO-RANDOM NUMBER
! C                           GENERATOR
! C
! C   USAGE               - CALL GGUBS (DSEED,NR,R)
! C
! C   ARGUMENTS    DSEED  - INPUT/OUTPUT DOUBLE PRECISION VARIABLE
! C                           ASSIGNED AN INTEGER VALUE IN THE
! C                           EXCLUSIVE RANGE (1.D0, 2147483647.D0).
! C                           DSEED IS REPLACED BY A NEW VALUE TO BE
! C                           USED IN A SUBSEQUENT CALL.
! C                NR     - INPUT NUMBER OF DEVIATES TO BE GENERATED.
! C                R      - OUTPUT VECTOR OF LENGTH NR CONTAINING THE
! C                           PSEUDO-RANDOM UNIFORM (0,1) DEVIATES
! C
! C   PRECISION/HARDWARE  - SINGLE/ALL
! C
! C   REQD. IMSL ROUTINES - NONE REQUIRED
! C
! C   NOTATION            - INFORMATION ON SPECIAL NOTATION AND
! C                           CONVENTIONS IS AVAILABLE IN THE MANUAL
! C                           INTRODUCTION OR THROUGH IMSL ROUTINE UHELP
! C
! C   COPYRIGHT           - 1980 BY IMSL, INC. ALL RIGHTS RESERVED.
! C
! C   WARRANTY            - IMSL WARRANTS ONLY THAT IMSL TESTING HAS BEEN
! C                           APPLIED TO THIS CODE. NO OTHER WARRANTY,
! C                           EXPRESSED OR IMPLIED, IS APPLICABLE.
! C
! C-----------------------------------------------------------------------
! C
SUBROUTINE GGUBS (DSEED,NR,R)
!C                                  SPECIFICATIONS FOR ARGUMENTS
  INTEGER            NR
  REAL               R(NR)
  DOUBLE PRECISION   DSEED
!C                                  SPECIFICATIONS FOR LOCAL VARIABLES
  INTEGER            I
  DOUBLE PRECISION   D2P31M,D2P31
!C                                  D2P31M=(2**31) - 1
!C                                  D2P31 =(2**31)(OR AN ADJUSTED VALUE)
  DATA               D2P31M/2147483647.D0/
  DATA               D2P31/2147483648.D0/
!C                                  FIRST EXECUTABLE STATEMENT
  DO I=1,NR
     DSEED = DMOD(16807.D0*DSEED,D2P31M)
     R(I) = DSEED / D2P31
  ENDDO
  RETURN
END SUBROUTINE GGUBS
!--------------------------------------------------------------------------------
!Origin: 'rng/mdnris.f'
! C   IMSL ROUTINE NAME   - MDNRIS                                        MDRS0010
! C
! C-----------------------------------------------------------------------
! C
! C   COMPUTER            - DGC/SINGLE
! C
! C   LATEST REVISION     - JUNE 1, 1981
! C
! C   PURPOSE             - INVERSE STANDARD NORMAL (GAUSSIAN)
! C                           PROBABILITY DISTRIBUTION FUNCTION
! C
! C   USAGE               - CALL MDNRIS (P,Y,IER)
! C
! C   ARGUMENTS    P      - INPUT VALUE IN THE EXCLUSIVE RANGE (0.0,1.0)
! C                Y      - OUTPUT VALUE OF THE INVERSE NORMAL (0,1)
! C                           PROBABILITY DISTRIBUTION FUNCTION
! C                IER    - ERROR PARAMETER (OUTPUT)
! C                         TERMINAL ERROR
! C                           IER = 129 INDICATES P LIES OUTSIDE THE LEGAL
! C                             RANGE. PLUS OR MINUS MACHINE INFINITY IS
! C                             GIVEN AS THE RESULT (SIGN IS THE SIGN OF
! C                             THE FUNCTION VALUE OF THE NEAREST LEGAL
! C                             ARGUMENT).
! C
! C   PRECISION/HARDWARE  - SINGLE/ALL
! C
! C   REQD. IMSL ROUTINES - MERFI,UERTST,UGETIO
! C
! C   NOTATION            - INFORMATION ON SPECIAL NOTATION AND
! C                           CONVENTIONS IS AVAILABLE IN THE MANUAL
! C                           INTRODUCTION OR THROUGH IMSL ROUTINE UHELP
! C
! C   COPYRIGHT           - 1978 BY IMSL, INC. ALL RIGHTS RESERVED.
! C
! C   WARRANTY            - IMSL WARRANTS ONLY THAT IMSL TESTING HAS BEEN
! C                           APPLIED TO THIS CODE. NO OTHER WARRANTY,
! C                           EXPRESSED OR IMPLIED, IS APPLICABLE.
! C
! C-----------------------------------------------------------------------
! C
SUBROUTINE MDNRIS (P,Y,IER)
!C                                  SPECIFICATIONS FOR ARGUMENTS
  REAL               P,Y
  INTEGER            IER
!C                                  SPECIFICATIONS FOR LOCAL VARIABLES
  REAL               EPS,G0,G1,G2,G3,H0,H1,H2,A,W,WI,SN,SD
  REAL               SIGMA,SQRT2,X,XINF
  DATA               XINF/0.7237E+76/
  DATA               SQRT2/1.414214/
  DATA               EPS/0.9537E-06/
  DATA               G0/.1851159E-3/,G1/-.2028152E-2/
  DATA               G2/-.1498384/,G3/.1078639E-1/
  DATA               H0/.9952975E-1/,H1/.5211733/
  DATA               H2/-.6888301E-1/
!C                                  FIRST EXECUTABLE STATEMENT
  IER = 0
  IF (P .GT. 0.0 .AND. P .LT. 1.0) GO TO 5
  IER = 129
  SIGMA = SIGN(1.0,P)
  Y = SIGMA * XINF
  GO TO 9000
5 IF(P.LE.EPS) GO TO 10
  X = 1.0 -(P + P)
  CALL MERFI (X,Y,IER)
  Y = -SQRT2 * Y
  GO TO 9005
!C                                  P TOO SMALL, COMPUTE Y DIRECTLY
10 A = P+P
  W = SQRT(-ALOG(A+(A-A*A)))
!C                                  USE A RATIONAL FUNCTION IN 1./W
  WI = 1./W
  SN = ((G3*WI+G2)*WI+G1)*WI
  SD = ((WI+H2)*WI+H1)*WI+H0
  Y = W + W*(G0+SN/SD)
  Y = -Y*SQRT2
  GO TO 9005
9000 CONTINUE
  CALL UERTST(IER,'MDNRIS')
9005 RETURN
END SUBROUTINE MDNRIS
!--------------------------------------------------------------------------------
!Origin: 'rng/merfi.f'
! C   IMSL ROUTINE NAME   - MERFI                                         MERI0010
! C
! C-----------------------------------------------------------------------
! C
! C   COMPUTER            - DGC/SINGLE
! C
! C   LATEST REVISION     - JANUARY 1, 1978
! C
! C   PURPOSE             - INVERSE ERROR FUNCTION
! C
! C   USAGE               - CALL MERFI (P,Y,IER)
! C
! C   ARGUMENTS    P      - INPUT VALUE IN THE EXCLUSIVE RANGE (-1.0,1.0)
! C                Y      - OUTPUT VALUE OF THE INVERSE ERROR FUNCTION
! C                IER    - ERROR PARAMETER (OUTPUT)
! C                         TERMINAL ERROR
! C                           IER = 129 INDICATES P LIES OUTSIDE THE LEGAL
! C                             RANGE. PLUS OR MINUS MACHINE INFINITY IS
! C                             GIVEN AS THE RESULT (SIGN IS THE SIGN OF
! C                             THE FUNCTION VALUE OF THE NEAREST LEGAL
! C                             ARGUMENT).
! C
! C   PRECISION/HARDWARE  - SINGLE/ALL
! C
! C   REQD. IMSL ROUTINES - UERTST,UGETIO
! C
! C   NOTATION            - INFORMATION ON SPECIAL NOTATION AND
! C                           CONVENTIONS IS AVAILABLE IN THE MANUAL
! C                           INTRODUCTION OR THROUGH IMSL ROUTINE UHELP
! C
! C   COPYRIGHT           - 1978 BY IMSL, INC. ALL RIGHTS RESERVED.
! C
! C   WARRANTY            - IMSL WARRANTS ONLY THAT IMSL TESTING HAS BEEN
! C                           APPLIED TO THIS CODE. NO OTHER WARRANTY,
! C                           EXPRESSED OR IMPLIED, IS APPLICABLE.
! C
! C-----------------------------------------------------------------------
! C
SUBROUTINE MERFI (P,Y,IER)
!C                                  SPECIFICATIONS FOR ARGUMENTS
      REAL               P,Y
      INTEGER            IER
!C                                  SPECIFICATIONS FOR LOCAL VARIABLES
      REAL               A,B,X,Z,W,WI,SN,SD,F,Z2,RINFM,A1,A2,A3,B0,B1, &
     &                   B2,B3,C0,C1,C2,C3,D0,D1,D2,E0,E1,E2,E3,F0,F1, &
     &                   F2,G0,G1,G2,G3,H0,H1,H2,SIGMA
      DATA               A1/-.5751703/,A2/-1.896513/,A3/-.5496261E-1/
      DATA               B0/-.1137730/,B1/-3.293474/,B2/-2.374996/
      DATA               B3/-1.187515/
      DATA               C0/-.1146666/,C1/-.1314774/,C2/-.2368201/
      DATA               C3/.5073975E-1/
      DATA               D0/-44.27977/,D1/21.98546/,D2/-7.586103/
      DATA               E0/-.5668422E-1/,E1/.3937021/,E2/-.3166501/
      DATA               E3/.6208963E-1/
      DATA               F0/-6.266786/,F1/4.666263/,F2/-2.962883/
      DATA               G0/.1851159E-3/,G1/-.2028152E-2/
      DATA               G2/-.1498384/,G3/.1078639E-1/
      DATA               H0/.9952975E-1/,H1/.5211733/
      DATA               H2/-.6888301E-1/
      DATA               RINFM/0.7237E+76/
!C                                  FIRST EXECUTABLE STATEMENT
      IER = 0
      X = P
      SIGMA = SIGN(1.0,X)
!C                                  TEST FOR INVALID ARGUMENT
      IF (.NOT.(X.GT.-1. .AND. X.LT.1.)) GO TO 30
      Z = ABS(X)
      IF (Z.LE. .85) GO TO 20
      A = 1.-Z
      B = Z
!C                                  REDUCED ARGUMENT IS IN (.85,1.),
!C                                     OBTAIN THE TRANSFORMED VARIABLE
    5 W = SQRT(-ALOG(A+A*B))
      IF (W.LT.2.5) GO TO 15
      IF (W.LT.4.) GO TO 10
!C                                  W GREATER THAN 4., APPROX. F BY A
!C                                     RATIONAL FUNCTION IN 1./W
      WI = 1./W
      SN = ((G3*WI+G2)*WI+G1)*WI
      SD = ((WI+H2)*WI+H1)*WI+H0
      F = W + W*(G0+SN/SD)
      GO TO 25
!C                                  W BETWEEN 2.5 AND 4., APPROX. F
!C                                     BY A RATIONAL FUNCTION IN W
   10 SN = ((E3*W+E2)*W+E1)*W
      SD = ((W+F2)*W+F1)*W+F0
      F = W + W*(E0+SN/SD)
      GO TO 25
!C                                  W BETWEEN 1.13222 AND 2.5, APPROX.
!C                                     F BY A RATIONAL FUNCTION IN W
   15 SN = ((C3*W+C2)*W+C1)*W
      SD = ((W+D2)*W+D1)*W+D0
      F = W + W*(C0+SN/SD)
      GO TO 25
!C                                  Z BETWEEN 0. AND .85, APPROX. F
!C                                     BY A RATIONAL FUNCTION IN Z
   20 Z2 = Z*Z
      F = Z+Z*(B0+A1*Z2/(B1+Z2+A2/(B2+Z2+A3/(B3+Z2))))
!C                                  FORM THE SOLUTION BY MULT. F BY
!C                                     THE PROPER SIGN
   25 Y = SIGMA*F
      IER = 0
      GO TO 9005
!C                                  ERROR EXIT. SET SOLUTION TO PLUS
!C                                     (OR MINUS) INFINITY
   30 IER = 129
      Y = SIGMA * RINFM
 9000 CONTINUE
      CALL UERTST(IER,'MERFI ')
 9005 RETURN
END SUBROUTINE MERFI
!--------------------------------------------------------------------------------
!Origin: 'rng/uertst.f'
! C
! C CALLING PROGR: UGETIO
! C
! C
SUBROUTINE UERTST (IER,NAME)                                      
! C-----------------------------------------------------------------------
! C   PURPOSE             - PRINT A MESSAGE REFLECTING AN ERROR CONDITION 
! C                                                                       
! C   USAGE               - CALL UERTST (IER,NAME)                        
! C   ARGUMENTS    IER    - ERROR PARAMETER. (INPUT)                      
! C                           IER = I+J WHERE                             
! C                             I = 128 IMPLIES TERMINAL ERROR,           
! C                             I =  64 IMPLIES WARNING WITH FIX, AND     
! C                             I =  32 IMPLIES WARNING.                  
! C                             J = ERROR CODE RELEVANT TO CALLING        
! C                                 ROUTINE.                              
! C                NAME   - A SIX CHARACTER LITERAL STRING GIVING THE     
! C                           NAME OF THE CALLING ROUTINE. (INPUT)        
! C   PRECISION/HARDWARE  - SINGLE/ALL                                    
! C   REQD. IMSL ROUTINES - UGETIO                                        
! C   REMARKS      THE ERROR MESSAGE PRODUCED BY UERTST IS WRITTEN        
! C                ONTO THE STANDARD OUTPUT UNIT. THE OUTPUT UNIT         
! C                NUMBER CAN BE DETERMINED BY CALLING UGETIO AS          
! C                FOLLOWS..   CALL UGETIO(1,NIN,NOUT).                   
! C                THE OUTPUT UNIT NUMBER CAN BE CHANGED BY CALLING       
! C                UGETIO AS FOLLOWS..                                    
! C                                NIN = 0                                
! C                                NOUT = NEW OUTPUT UNIT NUMBER          
! C                                CALL UGETIO(3,NIN,NOUT)                
! C                SEE THE UGETIO DOCUMENT FOR MORE DETAILS.              
! C-----------------------------------------------------------------------
! C                                  SPECIFICATIONS FOR ARGUMENTS         
      CHARACTER*6 NAME,NAMSET,NAMEQ
      CHARACTER*1 IEQ
      INTEGER  IER
!C                                  SPECIFICATIONS FOR LOCAL VARIABLES   
      DATA               NAMSET/'UERSET'/                         
      DATA               NAMEQ/'      '/                          
      DATA               LEVEL/4/,IEQDF/0/,IEQ/'='/                     
!C                                  FIRST EXECUTABLE STATEMENT           
      IF (IER.GT.999) GO TO 25                                          
      IF (IER.LT.-32) GO TO 55                                          
      IF (IER.LE.128) GO TO 5                                           
      IF (LEVEL.LT.1) GO TO 30                                          
!C                                  PRINT TERMINAL MESSAGE               
      CALL UGETIO(1,NIN,IOUNIT)                                         
      IF (IEQDF.EQ.1) WRITE(IOUNIT,35) IER,NAMEQ,IEQ,NAME               
      IF (IEQDF.EQ.0) WRITE(IOUNIT,35) IER,NAME                         
      GO TO 30                                                          
    5 IF (IER.LE.64) GO TO 10                                           
      IF (LEVEL.LT.2) GO TO 30                                          
!C                                  PRINT WARNING WITH FIX MESSAGE       
      CALL UGETIO(1,NIN,IOUNIT)                                         
      IF (IEQDF.EQ.1) WRITE(IOUNIT,40) IER,NAMEQ,IEQ,NAME               
      IF (IEQDF.EQ.0) WRITE(IOUNIT,40) IER,NAME                         
      GO TO 30                                                          
   10 IF (IER.LE.32) GO TO 15                                           
!C                                  PRINT WARNING MESSAGE                
      IF (LEVEL.LT.3) GO TO 30                                          
      CALL UGETIO(1,NIN,IOUNIT)                                         
      IF (IEQDF.EQ.1) WRITE(IOUNIT,45) IER,NAMEQ,IEQ,NAME               
      IF (IEQDF.EQ.0) WRITE(IOUNIT,45) IER,NAME                         
      GO TO 30                                                          
   15 CONTINUE                                                          
!C                                  CHECK FOR UERSET CALL                
!C
         IF (NAME.NE.NAMSET) GO TO 25                             
!C   20 CONTINUE          
      LEVOLD = LEVEL                                                    
      LEVEL = IER                                                       
      IER = LEVOLD                                                      
      IF (LEVEL.LT.0) LEVEL = 4                                         
      IF (LEVEL.GT.4) LEVEL = 4                                         
      GO TO 30                                                          
   25 CONTINUE                                                          
      IF (LEVEL.LT.4) GO TO 30                                          
!C                                  PRINT NON-DEFINED MESSAGE            
      CALL UGETIO(1,NIN,IOUNIT)                                         
!CMMMMMMMMMMMMMMMMMMMMMMM
!CC    IF (IEQDF.EQ.1) WRITE(IOUNIT,50) IER,NAMEQ,IEQ,NAME               
!CC    IF (IEQDF.EQ.0) WRITE(IOUNIT,50) IER,NAME                         
!CMMMMMMMMMMMMMMMMMMMMMMM
   30 IEQDF = 0                                                         
      RETURN                                                            
   35 FORMAT(' *** TERMINAL ERROR',10X,'(IER = ',I3, &
     &       ') FROM IMSL ROUTINE ',A6,A1,A6)                        
   40 FORMAT(' *** WARNING WITH FIX ERROR  (IER = ',I3, &
     &       ') FROM IMSL ROUTINE ',A6,A1,A6)                        
   45 FORMAT(' *** WARNING ERROR',11X,'(IER = ',I3, &              
     &       ') FROM IMSL ROUTINE ',A6,A1,A6)                        
   50 FORMAT(' *** UNDEFINED ERROR',9X,'(IER = ',I5, &                  
     &       ') FROM IMSL ROUTINE ',A6,A1,A6)                        
!C                                  SAVE P FOR P = R CASE                
!C                                    P IS THE PAGE NAME                 
!C                                    R IS THE ROUTINE NAME              
   55 IEQDF = 1                                                         
!C     DO 60 I=1,3                                                       
   60 NAMEQ = NAME                                             
   65 RETURN                                                            
END SUBROUTINE UERTST
!--------------------------------------------------------------------------------
!Origin: 'rng/ugetio.f'
!C
!C CALLING PROGR: NONE
!C
!C
!C
SUBROUTINE UGETIO(IOPT,NIN,NOUT)                                  
! C-----------------------------------------------------------------------
! C   PURPOSE             - TO RETRIEVE CURRENT VALUES AND TO SET NEW     
! C                           VALUES FOR INPUT AND OUTPUT UNIT            
! C                           IDENTIFIERS.                                
! C   USAGE               - CALL UGETIO(IOPT,NIN,NOUT)                    
! C   ARGUMENTS    IOPT   - OPTION PARAMETER. (INPUT)                     
! C                           IF IOPT=1, THE CURRENT INPUT AND OUTPUT     
! C                           UNIT IDENTIFIER VALUES ARE RETURNED IN NIN  
! C                           AND NOUT, RESPECTIVELY.                     
! C                           IF IOPT=2, THE INTERNAL VALUE OF NIN IS     
! C                           RESET FOR SUBSEQUENT USE.                   
! C                           IF IOPT=3, THE INTERNAL VALUE OF NOUT IS    
! C                           RESET FOR SUBSEQUENT USE.                   
! C                NIN    - INPUT UNIT IDENTIFIER.                        
! C                           OUTPUT IF IOPT=1, INPUT IF IOPT=2.          
! C                NOUT   - OUTPUT UNIT IDENTIFIER.                       
! C                           OUTPUT IF IOPT=1, INPUT IF IOPT=3.          
! C                                                                       
! C   PRECISION/HARDWARE  - SINGLE/ALL                                    
! C                                                                       
! C   REQD. IMSL ROUTINES - NONE REQUIRED                                 
! C   REMARKS      EACH IMSL ROUTINE THAT PERFORMS INPUT AND/OR OUTPUT    
! C                OPERATIONS CALLS UGETIO TO OBTAIN THE CURRENT UNIT     
! C                IDENTIFIER VALUES. IF UGETIO IS CALLED WITH IOPT=2 OR  
! C                IOPT=3, NEW UNIT IDENTIFIER VALUES ARE ESTABLISHED.    
! C                SUBSEQUENT INPUT/OUTPUT IS PERFORMED ON THE NEW UNITS. 
! C-----------------------------------------------------------------------
! C                                  SPECIFICATIONS FOR ARGUMENTS         
      INTEGER            IOPT,NIN,NOUT                                  
!C                                  SPECIFICATIONS FOR LOCAL VARIABLES   
      INTEGER            NIND,NOUTD                                     
!CMMMMMMMMMMMMMMMMMMMMMMMMMMM !!!      !!! MMMMMMMMMMMMMMMMMMM
      DATA               NIND/5/,NOUTD/6/                               
!C                                  FIRST EXECUTABLE STATEMENT           
      IF (IOPT.EQ.3) GO TO 10                                           
      IF (IOPT.EQ.2) GO TO 5                                            
      IF (IOPT.NE.1) GO TO 9005                                         
      NIN = NIND                                                        
      NOUT = NOUTD                                                      
      GO TO 9005                                                        
    5 NIND = NIN                                                        
      GO TO 9005                                                        
   10 NOUTD = NOUT                                                      
 9005 RETURN                                                            
END SUBROUTINE UGETIO
!--------------------------------------------------------------------------------
!Origin: 'set_gen_params.f90'
module set_generator_parameters

contains

Subroutine Calc_corr(a_mnl, time, corr)

!*********************************************************************************************************
! PURPOSE
!
! We calculate the temporal correlation in spectral space by explicit assymptotic formula
!
! Author: D Gayfulin, 2013
! Current code owner: D. Gayfulin
! Last update: December, 2013

Real, intent(in) :: a_mnl
Real, intent(in) :: time
Real, intent(out):: corr

!===========Exexcution==========================
corr=(exp(-a_mnl*time))*(1+a_mnl*time+(1./3.)*(a_mnl*time)**2)

End Subroutine Calc_corr

subroutine L05_true_definer(xhalfngrid, yhalfngrid,verthalfngrid, mesh_size, q, lambda, delta, L05_true)

!*********************************************************************************************************
! PURPOSE
!
! We calculate L05 for given lambda, using a theoretical formula
! 
!
! Authors:  I.Mamay, 2012
!           D Gayfulin, 2013 -2014
! Current code owner: D. Gayfulin
! Last update: March, 2014
!**********************************************************************************************************

Use FFT, Only: SET99, FFT991
Implicit None
!==========================External parameters=========
Integer, intent(in)  :: xhalfngrid, yhalfngrid     ! hor. resolution
Integer, intent(in)  :: verthalfngrid ! vert. resolution
Real   , intent(in)  :: lambda, delta       
Real   , intent(in)  :: q            ! smoothness parameter
!======================Local parameters================
Real    :: sigma
Real    :: gamma
Real    :: corr(0:2*xhalfngrid)
Real    :: Dist(0:xhalfngrid)
Real    :: F_sum(0:2*xhalfngrid)   !sum of b(k, l, m) for fixed k
Real   , intent(out) :: L05_true
Integer :: xngrid, weight2
Real :: mesh_size
Integer :: i, j, k, l,m  ! loop counters
Real :: mu               ! temporal pseudoscales
Real :: pi               ! number pi
Real :: factor           ! value ff3(1,1,1)
Real :: Calc_L           ! result of function Calc_L
Real :: P_d              ! function P_d
Real :: b_nml            ! variance of xi_nml
Real :: p                ! value of P_d
Integer  :: l_05         ! lower estimate of L05 value

Integer :: ifax(1:13)                                   ! array  for subroutine FFT991
Real, Allocatable :: trigs(:), work(:), xx(:)           ! arrays for subroutine FFT991
Real, Allocatable :: ff(:,:,:), ff2(:,:,:), ff3(:,:,:)  ! arrays using for Fourier transform
Real, Allocatable :: ans(:,:,:)                         ! array of desired correlation
pi       = Atan(1.)*4
xngrid     = 2 * xhalfngrid
mu       = 0.0006
sigma=1

Allocate(trigs(1:3*xhalfngrid+1))
Allocate(work(1:xngrid+1))
Allocate(xx(0:xngrid+1))
Allocate(ff (1:xngrid+2,1:xhalfngrid+1,1:xhalfngrid+1))
Allocate(ff2(1:xngrid+2,1:    xngrid+2,1:xhalfngrid+1))

gamma=(1.*xhalfngrid)/yhalfngrid
Call SET99 (trigs,ifax,xngrid)       ! calculation of the FFT coeff
F_sum(:)=0
Do k=0, xhalfngrid
   Do m=0, yhalfngrid
      Do l=0, verthalfngrid
         p=P_d(k,m,l,q,lambda,mu, gamma, delta)
         b_nml=(3*sigma**2)/(16*p**5)
         F_sum(k)=F_sum(k)+b_nml*weight2(m, l)
      End do
   End Do
End do
    Do j = 1, xhalfngrid+1
      xx(2*j-1) = 0
      xx(2*(j-1))=F_sum(j-1)
    End Do
    Dist(0)=0; l_05=0
    Call  FFT991(xx, work, trigs, ifax, 1, xngrid+2, xngrid, 1, 1)       ! inverse  FFT
    Do j = 0, xhalfngrid
      Dist(j)=mesh_size*j
      If (j>0) Then
         xx(j)= xx(j)/xx(0)
      End if
    End do
    xx(0)=1   
    j=0
  Do j = 1, xhalfngrid
     If (xx(j) .ge. 0.5) Then
        l_05=j
     End if
  End Do
L05_true=((l_05)*(0.5-xx(l_05+1))+(l_05+1)*(xx(l_05)-0.5))/(xx(l_05)-xx(l_05+1))! theoretucal L05 for given lambda
Deallocate(xx)

end subroutine L05_true_definer

subroutine T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu, delta, T05_true)

!*********************************************************************************************************
! PURPOSE
!
! We calculate T05 for given mu and lambda, using a theoretical formula
!
! Authors:  I.Mamay, 2012
!           D Gayfulin, 2013 -2014
! Current code owner: D. Gayfulin
! Last update: March, 2014
!
!**********************************************************************************************************

Use FFT, Only: SET99, FFT991
Implicit None

Real, intent(in)  :: q
Integer, intent(in)  :: xhalfngrid, yhalfngrid 
Integer, intent(in)  :: verthalfngrid
Real   , intent(in)  :: lambda, mu, delta
Real   , intent(out) :: T05_true
Real    :: sigma
Integer :: ngrid
Integer :: k, l, i, j, m            ! loop counters
Real :: pi                          ! number pi, time, normalize time
Real :: P_d                         ! function P_d
Integer :: weight3,step, maxnsteps
Real    :: dt                       ! value of time steps
Real    :: F_sum(-1:800)
Real    :: T_max, p, a_nml, t
Integer :: T05_low, T05_up
Real    :: gamma

pi = 4 * Atan(1.)

sigma=1
F_sum(:)=1;
i=0
step =300
maxnsteps=800

gamma=(1.*xhalfngrid)/yhalfngrid

Do While ((F_sum(i-1) .gt. 0.5) .AND. (i .le. maxnsteps))
!   Print *, mu, i, F_sum(i-1)
   t=i*step
   Do k=0, xhalfngrid
      Do m=0, yhalfngrid
         Do l=0, verthalfngrid
            p=P_d(k,m,l,q,lambda,mu, gamma, delta)
            a_nml=(3*sigma**2)/(16*p**5)*exp(-p*t)*(1+p*t+((p*t)**2)/3.)
            F_sum(i)=F_sum(i)+a_nml*weight3(k, m, l)
         End do
      End Do
  End Do
  If (i .ge. 1) Then
     F_sum(i)=F_sum(i)/F_sum(0)
  End if
  i=i+1
End do
T05_up=i-1
T05_low=T05_up-1
T05_true=step*(T05_up*(F_sum(T05_low)-0.5)+T05_low*(0.5-F_sum(T05_up)))/(F_sum(T05_low)-F_sum(T05_up))


end subroutine T05_true_definer


subroutine Calc_lambda(xngrid, yngrid, vertngrid, q, L05, Size_km, lam, delta, stat)

!=========================================================================================================
! PURPOSE
!
! We calculate spatial correltion parameter lambda
!
! ARGS
! ngrid - horizontal gridzize, 
! vertngrid - vertical gridzize
! q - smoothness
! L05 - spatio scales (km)
! Size_km - Size of the domain (km)
! lam - lambda parameter, we define
!
! Authors:  I.Mamay, 2012
!           D Gayfulin, 2013 -2014
! Current code owner: D. Gayfulin
! Last update: October, 2016
!
!=========================================================================================================

Implicit None

Integer, intent(in)  :: xngrid, yngrid  ! number of a points of the grid
Integer, intent(in)  :: vertngrid
Real, intent(in)  :: q           ! smoothness
Real,    intent(in)  :: L05         ! spatio scales (km)
Real,    intent(in)  :: Size_km     ! Size of domain (km)
Real,    intent(out) :: lam         ! spatio pseudoscales
Real, intent(in)  :: delta
Integer, intent(out) :: stat        ! status
Real               ::  L05arr(1:20)
Real    :: alpha                    ! coefficient  for linear interpolation
Real    :: mesh_size
Real    :: lambda_min, lambda_middle, lambda_max   ! min/max value of lambda
Real    :: lambda_low, lambda_up    ! up/low estimate of lambda
Real    :: L05precision, L05_point, L05_true, L05_true_old, L05_true_low, L05_true_middle, L05_true_up  
Integer :: m                        ! index number for linear interpolation
Integer :: i                        ! loop counter
Integer :: n1, n2, n3               ! ngrid = 100*n1 + 10n2 + n3
Integer :: Lmin, Lmax               ! lambda(L05):[Lmin; Lmax] -> R
Integer :: nmesh, mesh              ! parameters of fragmentation of interval [Lmin; Lmax]
Integer :: mesh_km, L_min, L_max    ! result of functions mesh_km, L_min, L_max
Integer :: ier, ie                  ! return code
Integer :: xhalfngrid, yhalfngrid, verthalfngrid

Real :: Pi  
!=========================
!===== Preparations ======
Pi=4*atan(1.)
stat = 0
xhalfngrid=xngrid*0.5
yhalfngrid=yngrid*0.5
verthalfngrid=vertngrid*0.5
!=========================
L05_point=(L05/Size_km)*xngrid
mesh_size=Size_km/xngrid

!==========================================
!=== Calculating of mesh, Lmin and Lmax ===

!==========================================
L05precision=1./xngrid
lambda_min=1./xngrid
lambda_up=Pi/2
lambda_low=lambda_min

Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_low, delta, L05_true_low)
Do while (L05_true_low .gt. L05_point)
   Print *, 'lower estimate not enough', lambda_low, L05_true_low
   lambda_low=lambda_low/2
   Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_low, delta, L05_true_low)
End Do
Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_up, delta, L05_true_up)
Do while (L05_true_up .lt. L05_point)
   Print *, 'upper estimate not enough', lambda_up, L05_true_up
   lambda_up=lambda_up*2
   Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_low, delta, L05_true_low)
End Do


lambda_middle=(lambda_low+lambda_up)/2
Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_middle, delta, L05_true_middle)
   Do while ((lambda_up-lambda_low) .gt. L05precision)
       If (L05_true_middle .gt. L05_point) Then
          lambda_up=lambda_middle
       Else
          lambda_low=lambda_middle
       End If
       lambda_middle=(lambda_low+lambda_up)/2
       Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_middle, delta, L05_true_middle)
   End do
Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_low, delta, L05_true_low)
Call L05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, mesh_size, q, lambda_up, delta, L05_true_up)

lam=(lambda_up*(L05_point-L05_true_low) + lambda_low*(L05_true_up-L05_point))/(L05_true_up-L05_true_low)
Print "(' ',a, f9.5)", 'lambda=', lam

End subroutine Calc_lambda


subroutine Calc_mu(xngrid, yngrid, vertngrid, q, lambda, T05, mu, delta, stat)

!=========================================================================================================
! PURPOSE
!
! We calculate temporal correlation parameter  mu
!
! ARGS
! xngrid, yngrid - horizontal gridzize,
! vertngrid - vertical gridzize
! q - smoothness
! L05 - spatio scales (km)
! T05 - temporal scales (sec)
! Size_km - Size of the domain (km)
! mu - parameter, we define
!
! Authors:  I.Mamay, 2012
!           D Gayfulin, 2013 -2014
! Current code owner: D. Gayfulin
! Last update: March, 2014
!
!=========================================================================================================

Implicit None

Integer, intent(in)  :: xngrid, yngrid  ! number of grid points
Integer, intent(in)  :: vertngrid
Real, intent(in)  :: q         ! smoothness
Real   , intent(in)  :: lambda    ! lambda parameter
Real   , intent(in)  :: T05       ! temporal scales (sec)
Real   , intent(in)  :: delta
Real   , intent(out) :: mu        ! temporal pseudoscales
Integer, intent(out) :: stat      ! status
Real    :: alpha                  ! coefficient  for linear interpolation
Real    :: mu_min, mu_middle, mu_max   ! min/max value of lambda
Real    :: mu_low, mu_up    ! up/low estimate of lambda
Real    :: T05precision, T05_true, T05_true_up, T05_true_low, T05_true_middle

Integer :: m                      ! index number for linear interpolation
Integer :: i                      ! loop counter
Integer :: n1, n2, n3             ! ngrid = 100*n1 + 10n2 + n3
Integer :: Lmin, Lmax             ! lambda(L05):[Lmin; Lmax] -> R
Integer :: nmesh, mesh            ! parameters of fragmentation of interval [Lmin; Lmax]
Integer :: mesh_km, L_min, L_max  ! result of functions mesh_km, L_min, L_max
Integer :: ier, ie                ! return code
Integer :: xhalfngrid, yhalfngrid, verthalfngrid
!=========================
!===== Preparations ======
stat = 0
verthalfngrid=vertngrid/2
xhalfngrid=xngrid/2
yhalfngrid=yngrid/2
!========================
T05precision=0.000001
mu_low=0.00008
mu_up=0.001
mu_middle=(mu_low+mu_up)/2

!======================================================================
!=========== Calculation of linear interpolation parameters ===========
Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_low, delta, T05_true_low)
Do while (T05_true_low .lt. T05)
   Print *, 'lower estimate not enough', mu_low, T05_true_low
   mu_low=mu_low/2
   Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_low, delta, T05_true_low)
End Do
Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_up, delta, T05_true_up)
Do while (T05_true_up .gt. T05)
   Print *, 'upper estimate not enough', mu_up, T05_true_up
   mu_up=mu_up*2
   Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_up, delta, T05_true_up)
End Do


Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_middle, delta, T05_true_middle)
   Do while ((mu_up-mu_low) .gt. T05precision)
       If (T05_true_middle .gt. T05) Then
          mu_low=mu_middle
       Else
          mu_up=mu_middle
       End If
       mu_middle=(mu_low+mu_up)/2
       Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_middle, delta, T05_true_middle)
   End do
Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_low, delta, T05_true_low)
Call T05_true_definer(xhalfngrid, yhalfngrid, verthalfngrid, q, lambda, mu_up, delta, T05_true_up)

mu=(mu_up*(T05_true_low-T05) + mu_low*(T05-T05_true_up))/(T05_true_low-T05_true_up)
Print "(' ',a, e11.4)", 'mu=', mu
End subroutine Calc_mu

Subroutine Calc_sigma(q, xhalfngrid, yhalfngrid, verthalfngrid, lambda, mu, delta, sigma, stat)

!=========================================================================================================
! PURPOSE
!
! This subroutine calculates the field sigma parameter using variance theoretical formula
!
! ARGS
! q - smoothness
! halfngrid = ngrid / 2
! ngrid - horizontal gridzize,
! vertngrid - vertical gridzize
! lambda, mu - spatio and temporal pseudoscales
! sigma - prameter, we define
!
! Authors: I. Mamay, 2012
!          D. Gayfulin, 2013-2014, 2016
! Current code owner: D.Gayfulin
! Last updated: Oct, 2016

!=========================================================================================================

Implicit None

Real, intent(in)  :: q               ! smoothness parameter
Integer, intent(in)  :: xhalfngrid, yhalfngrid        ! halfngrid = ngrid / 2
Integer, intent(in)  :: verthalfngrid      ! verthalfngrid = vertngrid / 2
Real   , intent(in)  :: lambda, mu, delta  ! spatio and temporal pseudoscales
Real   , intent(out) :: sigma              ! sigma parameter of the generator main equation 
Integer, intent(out) :: stat               ! status
Real    :: pi           ! number pi
Real    :: P_d          ! result of function P_d 
Integer :: k, l, j      ! loop counters
Real    :: B0           ! theoritical field variance
Real    :: gamma
!=========================
!===== Preparations ======
stat  = 0
B0    = 0.0
pi    = 4.0 * Atan(1.0)
gamma=(1.*xhalfngrid)/yhalfngrid
!=========================

!=================================
!======= Calculation of B0 =======
Do j = -xhalfngrid, xhalfngrid
  Do l = -yhalfngrid, yhalfngrid
    Do k = -verthalfngrid, verthalfngrid
      B0 = B0 +  3./(16.*P_d(j,l,k,q,lambda,mu,gamma,delta)**5)
    End Do
  End Do
End Do
If (verthalfngrid .ne. 0) Then
   B0 = B0 / ((2*pi)**6)
Else
   B0 = B0 / ((2*pi)**4)
End If

sigma = 1./ sqrt(B0)
Print "(' ',a, e11.4)", 'sigma=', sigma
!=================================

end subroutine Calc_sigma


end module set_generator_parameters



Real Function P_d(j, l, k, q, lambda, mu, gamma, delta)
!========================================
! This Function calculates the polynomial
! of the Laplacian operator
!========================================
Implicit None
Integer, intent(in) :: j, l, k                          ! indexes of Fourier coefficient
Real, intent(in) :: q                                ! smoothness
Real, intent(in)    :: lambda, mu, gamma, delta          ! spatio and temporal pseudoscales
P_d = mu * ((1. + (j**2+(gamma*l)**2+(delta*k)**2)*lambda**2)**q)       ! polynomyal P(Delta)
End Function P_d

Integer Function weight2(l, m) ! number of different elements of the form (+-l, +-m)
Implicit None
Integer, intent(in) :: l, m
integer t1, t2
t1=2; t2=2
If (l==0) Then
  t1=1
End if
If (m==0) Then
  t2=1
End if
weight2=t1*t2
End Function weight2

Integer Function weight3(l, m, n) ! numbers of different elements of the form (+-l, +-m, +-n)
Implicit None
Integer, intent(in) :: l, m, n
integer t1, t2, t3
t1=2; t2=2; t3=2
If (l==0) Then
  t1=1
End if
If (m==0) Then
  t2=1
End if
If (n==0) Then
  t3=1
End if
weight3=t1*t2*t3
End Function weight3
!--------------------------------------------------------------------------------
!Origin: 'generator.f90'
module generator

Use set_generator_parameters, Only: Calc_lambda, Calc_mu, Calc_sigma, Calc_corr

contains

subroutine generator_launch(xngrid, yngrid, vertngrid, q, std, L05, T05, delta, dseed, timestride, nstrides, nsample,&
                            a_dt_min, a_dt_max, mesh_size, n_min_coarse_grid, exp_factor_coarse_grid,&
                            intpl_acceleration, comput_resolution, rand_field, c_exp, stat)

!=========================================================================================================
! PURPOSE
!
! We calculate the internal parameters lambda, mu and sigma.
! After that we generate Fourier coeffitients = rexi_nml + i * imxi_nml 
! such that Re( xi(-n,-m,-l) ) =  Re( xi(n,m,l) )
! and       Im( xi(-n,-m,-l) ) = -Im( xi(n,m,l) )
! Then we calculate the field  rand_field  using                  
! Fourier tranform of rexi_nml + i * imxi_nml
!
! Arguments
! halfngrid = ngrid / 2
! ngrid - number of a points of the grid, 
! q - smoothness parameter
! std - standard deviation
! L05 - spatio scales (km)
! T05 - temporal scales (sec)
! dseed - seed for random number generator
! timestride - length of time interval for one step
! nstrides - number of time steps
! nsample - number of samples generated
! rand_field - 3D random field
! domain_size - size of the domain (in km)
! a_dt_max - the relation (step of integration)/(time scale).
!
! Authors:  I.Mamay, 2012
!           D Gayfulin, 2013 -2014
! Current code owner: D. Gayfulin
! Last update: October, 2016
!=========================================================================================================

Implicit None

Integer          :: xngrid, yngrid ! number of horizontal points
Integer          :: vertngrid      ! number of vertical points

Real            , intent(in)   :: q                  ! smoothness parameter
Real            , intent(in)   :: std                ! standard deviation
Real            , intent(in)   :: L05, T05           ! spatio and temporal scales (km, sec)
Real            , intent(in)   :: delta              ! vertical scale parameter 
Double Precision, intent(inout):: dseed              ! seed for random number generator
Real            , intent(in)   :: timestride          ! length of time interval
Real            , intent(in)   :: a_dt_min, a_dt_max ! min and max of relation between timestep an timescale in sp. space
Real            , intent(in)   :: mesh_size          ! size of horizontal mesh (in km)
Integer         , intent(in)   :: nstrides              ! number of answers on the orbit
Integer         , intent(in)   :: nsample            ! number of random orbits 
Integer         , intent(in)   :: n_min_coarse_grid  !
Integer         , intent(in)   :: intpl_acceleration ! 1 -use acceleration -1 - otherwise
Integer         , intent(in)   :: comput_resolution  ! we recomend to use values from 5 to 20
Real            , intent(in)   :: exp_factor_coarse_grid ! 
Real,allocatable, intent(out)  :: rand_field(:,:,:,:,:)  ! 3D random field
Character(len=*), intent(in)   :: c_exp
Integer         , intent(out)  :: stat               ! status

Integer :: gen_dim            ! spatial dimension of the field (equals 2 or 3)
!Integer :: verthalfngrid   ! (number of points of the grid)/2
Integer :: xngrid_ext, xhalfngrid_ext, yngrid_ext, yhalfngrid_ext ! number of points of the extended grid
Integer :: vertngrid_ext, verthalfngrid_ext ! number of points of the extended grid
Integer :: n, m, l            ! 3-dimensional index
Integer :: retcod             ! return code
Real    :: mu, la             ! temporal and spatio pseudoscales
Real    :: sigma              ! standard deviation parameter 
Real    :: xdomain_size, ydomain_size        ! size of the domain (km)
Real, Allocatable :: rexi_nml(:,:,:,:,:)     ! Real  part of fourier coefficient of function rand_field with index n,m,l
Real, Allocatable :: imxi_nml(:,:,:,:,:)     ! Imaginary part of fourier coefficient of function rand_field with index n,m,l
Real,allocatable  :: rand_field_big(:,:,:,:,:),rand_field_full(:,:,:,:,:)   ! extended 3D random field
Character(Len=10) :: ctime0, ctime1, ctime2, ctime3, ctime4  ! CPU time
Character(Len=10) :: ctime_spec1, ctime_spec2
Character(Len=2)  :: c_hh0, c_hh1, c_hh2, c_hh3, c_hh4, c_mm0, c_mm1, c_mm2, c_mm3, c_mm4, char_m
Character(Len=6)  :: c_ss0, c_ss1, c_ss2, c_ss3, c_ss4
Character(Len=20) :: field_name
Real :: time1, time2, time3    ! CPU time in real format
Real :: hh0, hh1, hh2, hh3, hh4, mm0, mm1, mm2, mm3, mm4, ss0, ss1, ss2, ss3, ss4
Real :: define_par_time, integration_time, integration_time_no_interp, fourier_time, final_interp_time
Real :: rand_phase
Real :: intpl_coeff
Real :: percentage
Integer ::  xngrid_coarse, yngrid_coarse, xngrid_big, yngrid_big
Integer,  Allocatable :: ireg_grid(:,:,:)
Integer, parameter :: ofilid=59              ! output file ID
logical :: l_open
!=========================
!===== Preparations ======
Call Date_and_Time(time=ctime0)  ! time=hhmmss.sss
stat  = 0
xdomain_size=mesh_size*xngrid
ydomain_size=mesh_size*yngrid
Print *, 'Calculation of the extended grid parameters started'
Call definegrid(xngrid, yngrid, vertngrid, xngrid_ext, yngrid_ext, vertngrid_ext, comput_resolution, L05,& 
                intpl_acceleration, mesh_size,xdomain_size,ydomain_size, xngrid_coarse, yngrid_coarse, intpl_coeff) 
Print "(' ',a, i4)", 'extended xngrid=  ', xngrid_ext
Print "(' ',a, i4)", 'extended yngrid=  ', yngrid_ext
Print "(' ',a, i4)", 'extended vertngrid=  ', vertngrid_ext
If (intpl_acceleration .eq. 1) Then
   xngrid_big=xngrid_ext
   yngrid_big=yngrid_ext
   xngrid_ext=xngrid_coarse
   yngrid_ext=yngrid_coarse
   Print "(' ',a, i4)", 'coarse xngrid=  ', xngrid_coarse
   Print "(' ',a, i4)", 'coarse yngrid=  ', yngrid_coarse
End If
Print "(' ',a, f8.2, a)", 'extended xdomain size=', xdomain_size, ' km'
Print "(' ',a, f8.2, a)", 'extended ydomain size=', ydomain_size, ' km'
xhalfngrid_ext=xngrid_ext/2
yhalfngrid_ext=yngrid_ext/2
verthalfngrid_ext=vertngrid_ext/2
!verthalfngrid = vertngrid/2
! seting generated field dimension (2 or 3)
If (vertngrid .eq. 0) Then
   gen_dim=2
   vertngrid=1
   Print *, 'The generator is launched in 2D mode'
Else
   gen_dim=3
   Print *, 'The generator is launched in 3D mode'
End If
Print *, 'Calculation of internal parameters started'
! =========================Calculation of internal parameters=====================================
!===================================================
!============= Calculation of lambda ===============
Call Calc_lambda(xngrid_ext, yngrid_ext, vertngrid_ext, q, L05, xdomain_size, la, delta, stat)
If (stat .NE. 0) Then
  Print"(/'Subroutine generator. Error in Calc_lambda. stat=',i4)", stat
  Return
End If
!===================================================

!===================================================
!=============== Calculation of mu =================
Call Calc_mu (xngrid_ext, yngrid_ext, vertngrid_ext, q, la, T05, mu, delta, stat)
If (stat .NE. 0) Then
  Print"(/'Subroutine generator. Error in Calc_mu. stat=',i4)", stat
  Return
End If
!===================================================

!===================================================
!========== Calculation of sigma ====== ============
Call Calc_sigma(q, xhalfngrid_ext, yhalfngrid_ext, verthalfngrid_ext, la, mu, delta, sigma, stat)
If (stat .NE. 0) Then
  Print"(/'Subroutine generator. Error in Calc_B0_theoretic. stat=',i4)", stat
  Return
End If
Print *, 'The internal parameters are defined'
!======================================================
! OV: hacks to have the parameters written to a separate file
l_open = .false.
inquire(ofilid,opened=l_open)
if (l_open) then
   write(ofilid,'(3A,E11.5)') 'SPGLAMBDA_',trim(c_exp),'=',la
   write(ofilid,'(3A,E11.5)') 'SPGMU_',trim(c_exp),'=',mu
   write(ofilid,'(3A,E11.5)') 'SPGSIGMA_',trim(c_exp),'=',sigma
   close(ofilid)
endif
if (nsample <= 0) return
!===================== Allocation =====================
Allocate(rand_field(0:xngrid-1,0:yngrid-1,0:vertngrid-1,1:nstrides,1:nsample))
Allocate(rexi_nml(-xhalfngrid_ext:xhalfngrid_ext, -yhalfngrid_ext:yhalfngrid_ext,&
                  -verthalfngrid_ext:verthalfngrid_ext, 1:nstrides, 1:nsample))
Allocate(imxi_nml(-xhalfngrid_ext:xhalfngrid_ext, -yhalfngrid_ext:yhalfngrid_ext,&
                  -verthalfngrid_ext:verthalfngrid_ext, 1:nstrides, 1:nsample))
If (vertngrid .eq. 1) Then
   Allocate(rand_field_big(0:xngrid_ext+1,0:yngrid_ext+1,0:0,1:nstrides,1:nsample))
Else
   Allocate(rand_field_big(0:xngrid_ext+1,0:yngrid_ext+1,0:vertngrid_ext-1,1:nstrides,1:nsample))
End If
Allocate(ireg_grid(0:xhalfngrid_ext, -yhalfngrid_ext:yhalfngrid_ext,&
                  -verthalfngrid_ext:verthalfngrid_ext))
!======================================================

Call Date_and_Time(time=ctime1)  ! time=hhmmss.sss
Print *, 'Integration in spectral space started'; Print *, ' '
!=========================================================================================
!=========== Generating of Fourier coeffitients xi = rexi_nml + i * imxi_nml such that ===
!=========== Re( xi(-n,-m,-l) ) =  Re( xi(n,m,l) ) =======================================
!=========== Im( xi(-n,-m,-l) ) = -Im( xi(n,m,l) ) =======================================
Call generate_coarse_grid(xhalfngrid_ext, yhalfngrid_ext, verthalfngrid_ext,&
                          n_min_coarse_grid, exp_factor_coarse_grid, ireg_grid)
Do l = -verthalfngrid_ext, verthalfngrid_ext       ! loop by set {n.NE.0}
  Do m = -yhalfngrid_ext, yhalfngrid_ext
    Call Date_and_Time(time=ctime_spec1)
    Do n = 1, xhalfngrid_ext
       If (ireg_grid(n, m, 0) .eq. 1) Then
          Call solver(xngrid_ext, yngrid_ext, vertngrid_ext,n,m,l,q,sigma,la,mu,delta,dseed,timestride,nstrides,nsample,&
                     rexi_nml(n,m,l,:,:),imxi_nml(n,m,l,:,:),a_dt_min,a_dt_max,stat)
          If (stat .NE. 0) Then
            Print"(/'Subroutine generator. Error in solver. stat=',i4)", stat
            Return
          End If
          rexi_nml(-n,-m,-l,:,:) =  rexi_nml(n,m,l,:,:)
          imxi_nml(-n,-m,-l,:,:) = -imxi_nml(n,m,l,:,:)
       End If
    End Do
  End Do
End Do
Do l = -verthalfngrid_ext, verthalfngrid_ext       ! loop by set {n=0 .and. m.NE.0}
  Do m = 1, yhalfngrid_ext
    n = 0
    Call solver(xngrid_ext,yngrid_ext,vertngrid_ext,n,m,l,q,sigma,la,mu,delta,dseed,timestride,nstrides,nsample,&
               rexi_nml(n,m,l,:,:),imxi_nml(n,m,l,:,:),a_dt_min,a_dt_max, stat)
      If (stat .NE. 0) Then
      Print"(/'Subroutine generator. Error in solver. stat=',i4)", stat
      Return
    End If
    rexi_nml(-n,-m,-l,:,:) =  rexi_nml(n,m,l,:,:)
    imxi_nml(-n,-m,-l,:,:) = -imxi_nml(n,m,l,:,:)
  End Do
End Do
If (gen_dim .eq. 3) then
Do l = 1, verthalfngrid_ext                ! loop by set {n=0 .and. m=0 .and. l.NE.0}
   m = 0; n = 0
   Call solver(xngrid_ext,yngrid_ext,vertngrid_ext,n,m,l,q, sigma,la,mu,delta,dseed, timestride,nstrides,nsample,&
               rexi_nml(n,m,l,:,:),imxi_nml(n,m,l,:,:),a_dt_min,a_dt_max,stat)
   If (stat .NE. 0) Then
      Print"(/'Subroutine generator. Error in solver. stat=',i4)", stat
      Return
   End If
   rexi_nml(-n,-m,-l,:,:) =  rexi_nml(n,m,l,:,:)
   imxi_nml(-n,-m,-l,:,:) = -imxi_nml(n,m,l,:,:)
  End Do
End if                                   ! call for point {n=0 .and. m=0 .and. l=0}
Call solver(xngrid_ext,yngrid_ext,vertngrid_ext,0,0,0,q,sigma,la,mu,delta,dseed,timestride,nstrides,nsample,&
            rexi_nml(0,0,0,:,:),imxi_nml(0,0,0,:,:),a_dt_min,a_dt_max,stat)
If (stat .NE. 0) Then
  Print"(/'Subroutine generator. Error in solver. stat=',i4)", stat
  Return
End If

!=========================================================================================

Call Date_and_Time(time=ctime_spec2)
c_hh1=ctime1(1:2); c_hh2=ctime_spec2(1:2)
c_mm1=ctime1(3:4); c_mm2=ctime_spec2(3:4)
c_ss1=ctime1(5:10); c_ss2=ctime_spec2(5:10)
Read(c_hh1, *) hh1; Read(c_hh2, *) hh2
Read(c_mm1, *) mm1; Read(c_mm2, *) mm2
Read(c_ss1, *) ss1; Read(c_ss2, *) ss2
Integration_time_no_interp=3600*(hh2-hh1)+60*(mm2-mm1)+ss2-ss1

Print *, 'Integration in spectral space ended'
Print *, 'Interpolation in spectral space started'
Call spectral_interpolation(dseed, xhalfngrid_ext, yhalfngrid_ext, verthalfngrid_ext, ireg_grid, la, mu, delta, sigma, q,&
                                  rexi_nml, imxi_nml, nstrides, nsample)
Call Date_and_Time(time=ctime2)  ! time=hhmmss.sss
Print *, 'Interpolation in spectral space ended'
!==================================================================
!=========== Calculation of function rand_field by ====================
!= Fourier trasnsform of the coefficients rexi_nml + i * imxi_nml =
Print *, ' '
Print *, 'Fourier trasnsform started'
Do n = 1, nsample
  Do m = 1, nstrides
     Percentage=100.*((n-1.)*nstrides+m)/(nstrides*nsample)
     Print "(' ',i3,' % of the Fourier transform done')", Nint(Percentage)
     If (gen_dim .eq. 3) Then
      Call fft3d(xhalfngrid_ext, yhalfngrid_ext, verthalfngrid_ext,&
                 rexi_nml(:,:,:,m,n), imxi_nml(:,:,:,m,n), rand_field_big(:,:,:,m,n), stat)
     Else 
      Call fft2d(xhalfngrid_ext, yhalfngrid_ext, rexi_nml(:,:,:,m,n), imxi_nml(:,:,:,m,n), rand_field_big(:,:,0,m,n), stat)
     End If
    If (stat .NE. 0) Then
      Print"(/'Subroutine generator. Error in fft3d. stat=',i4)", stat
      Return
    End If
  End Do
End Do
Print *, 'Fourier trasnsform ended'
Call Date_and_Time(time=ctime3)
If ((intpl_acceleration .eq. 1) .AND. (intpl_coeff .gt. 1)) Then
   If (vertngrid .eq. 1) Then 
      Allocate(rand_field_full(0:xngrid_big-1, 0:yngrid_big-1, 0:0, 1:nstrides, 1:nsample))
      Call bilinear_interpolation(rand_field_big,rand_field_full,xngrid_ext, yngrid_ext, vertngrid,&
                               xngrid_big, yngrid_big, nstrides, nsample)
   Else
      Allocate(rand_field_full(0:xngrid_big-1, 0:yngrid_big-1, 0:vertngrid_ext-1, 1:nstrides, 1:nsample))
      Call bilinear_interpolation(rand_field_big,rand_field_full,xngrid_ext, yngrid_ext, vertngrid_ext,&
                               xngrid_big, yngrid_big, nstrides, nsample)
   End If
   ! seting field variance and cut
   Do l=0, xngrid-1
      Do m=0, yngrid-1
         Do n=0, vertngrid-1 
            rand_field(l,m,n,:,:)=rand_field_full(l,m,n,:,:)*std
         End Do
      End Do
   End Do
Else
   Do l=0, xngrid-1
      Do m=0, yngrid-1
         Do n=0, vertngrid-1
            rand_field(l,m,n,:,:)=rand_field_big(l,m,n,:,:)*std
         End Do
      End Do
   End Do
End If
Deallocate(rand_field_big)
If ((intpl_acceleration .eq. 1) .AND. ((intpl_coeff .gt. 1))) Deallocate(rand_field_full)
Deallocate(rexi_nml)
Deallocate(imxi_nml)
!=================================================================

Call Date_and_Time(time=ctime4)  ! time=hhmmss.sss
Read(ctime1, *) time1; Read(ctime2, *) time2; Read(ctime3, *) time3
c_hh0=ctime0(1:2); c_hh1=ctime1(1:2); c_hh2=ctime2(1:2);  c_hh3=ctime3(1:2); c_hh4=ctime4(1:2)
c_mm0=ctime0(3:4); c_mm1=ctime1(3:4); c_mm2=ctime2(3:4);  c_mm3=ctime3(3:4); c_mm4=ctime4(3:4)
c_ss0=ctime0(5:10); c_ss1=ctime1(5:10); c_ss2=ctime2(5:10); c_ss3=ctime3(5:10); c_ss4=ctime4(5:10)
Read(c_hh0, *) hh0; Read(c_hh1, *) hh1; Read(c_hh2, *) hh2;  Read(c_hh3, *) hh3;  Read(c_hh4, *) hh4;
Read(c_mm0, *) mm0; Read(c_mm1, *) mm1; Read(c_mm2, *) mm2;  Read(c_mm3, *) mm3;  Read(c_mm4, *) mm4;
Read(c_ss0, *) ss0; Read(c_ss1, *) ss1; Read(c_ss2, *) ss2;  Read(c_ss3, *) ss3;  Read(c_ss4, *) ss4;
define_par_time=3600*(hh1-hh0)+60*(mm1-mm0)+ss1-ss0
If (define_par_time .lt. 0) define_par_time=define_par_time+86400
Integration_time=3600*(hh2-hh1)+60*(mm2-mm1)+ss2-ss1
If (Integration_time .lt. 0) Integration_time=Integration_time+86400
fourier_time=3600*(hh3-hh2)+60*(mm3-mm2)+ss3-ss2
If (fourier_time .lt. 0) fourier_time=fourier_time+86400
final_interp_time=3600*(hh4-hh3)+60*(mm4-mm3)+ss4-ss3
If (final_interp_time .lt. 0) final_interp_time=final_interp_time+86400
Print *, ' '
Print "(' ',a,f8.3,a)", 'Parameters definition CPU time=', define_par_time, ' sec.'
Print "(' ',a,f8.3,a)", 'Integration CPU time without interpolation=', Integration_time_no_interp, ' sec.'
!Print "(' ',a,f8.3,a)", 'Integration CPU time=', Integration_time, ' sec.'
Print "(' ',a,f8.3,a)", 'Interpolation CPU time=', Integration_time-Integration_time_no_interp, ' sec.'
Print "(' ',a,f8.3,a)", 'Fourier transform CPU time=', fourier_time, ' sec.'
Print "(' ',a,f8.3,a)", 'Final interpolation CPU time=', final_interp_time, ' sec.'
end subroutine generator_launch

subroutine solver(xngrid, yngrid, vertngrid, n, m, l, q, sigma, lambda, mu, delta, dseed, timestride, nstrides,&
                  nsample, rexi_nml, imxi_nml,a_dt_min, a_dt_max, stat)

!=========================================================================================================
! PURPOSE
!
! We generate random process xi_nml = rexi_nml + i * imxi_nml
!
! ARGS
! ngrid - number of a points of the grid, 
! n,m,l - 3-dimensional index
! q - smoothness parameter
! sigma - standard deviation 
! lambda, mu - parameters for resp. spatial and temporal correlation
! dseed - seed for random numbers generator
! timestride - length of time step
! nstrides - number of time steps
! nsample - number of samples
! rexi_nml, imxi_nml - real and imaginary part of random process xi_nml                
!
! Authors:  I.Mamay, 2012
!           D Gayfulin, 2013 -2014
! Current code owner: D. Gayfulin
! Last update: March, 2014
!
!=========================================================================================================

Implicit None
Integer         , intent(in)   :: xngrid, yngrid     ! hor. resolution        
Integer         , intent(in)   :: vertngrid          ! vert. resoultion
Integer         , intent(in)   :: n, m, l            ! 3-dimensional index
Real            , intent(in)   :: q                  ! smoothness
Real            , intent(in)   :: sigma              ! standart deviation 
Real            , intent(in)   :: lambda, mu, delta  ! spatio and temporal pseudoscales
Double Precision, intent(inout):: dseed              ! seed for random number generator
Real            , intent(in)   :: timestride          ! length of time interval
Real            , intent(in)   :: a_dt_min, a_dt_max      
Integer         , intent(in)   :: nstrides              ! number of answers on the orbit
Integer         , intent(in)   :: nsample            ! number of random orbits 
Real            , intent(out)  :: rexi_nml(1:nstrides, 1:nsample) ! Real  part of random process xi_nml                  
Real            , intent(out)  :: imxi_nml(1:nstrides, 1:nsample) ! Imaginary part of random process xi_nml                   
Integer         , intent(out)  :: stat               ! status
Integer :: i, j, k           ! loop counters
Integer :: nsubsteps         ! number of steps between two answers
Integer :: nsteps            ! nsteps = nstrides * nsubsteps + 1
Integer :: ier               ! return code
Real    :: delta_t           ! delta_t = timestride / nsubsteps 
Real    :: a_nml             ! a_nml = P_dn(n,m,l,...)
Real    :: b_nml             ! Var(xi_mnl)
Real    :: P_dn              ! value of the function P_dn
Real    :: discr_corr        ! we multiply our field by this factor because the variance in continious case
                             ! is different from variance of the field, obtained from our discrete integration scheme
Real, Allocatable :: alpha(:)     ! array of random uncorrelated normally distributed values
Real, Allocatable :: rexi(:,:)    ! Real  part of random process xi
Real, Allocatable :: imxi(:,:)    ! Imaginary part of random process xi
Real :: xi_first(1:3*nsample)     ! Since our differential equation has order three, we should define 
                                  ! three initial steps to start the integration
Real :: kappa                     ! parameter of the inegrated equation (1+a_nml*dt)
Real :: tau                       ! 1/a_nml - temporal scale of integrated process
Real :: percentage                ! percentage of integration done
Real :: c1, c2             ! correlation for 1 step and for 2 steps of integration
!
Real :: a_dt_curr
Real :: max_wavenum, curr_wavenum, start_var_wavenum
Real :: gamma

!=========================
!===== Preparations ======
stat = 0
gamma=(1.*xngrid)/yngrid
max_wavenum=Sqrt((xngrid/2)**2+(yngrid/2)**2+(delta*vertngrid/2)**2)
curr_wavenum=Sqrt(n**2+(gamma*m)**2+(delta*l)**2)
a_dt_curr=a_dt_min+((curr_wavenum)/(max_wavenum))**2*(a_dt_max-a_dt_min)
!=========================
If ((n == xngrid*0.5) .AND. (m==0) .AND. (vertngrid .ne. 0)) Then
    Percentage=100*(l+vertngrid*0.5)/(1.*vertngrid)
    Print "(' ',i3,' % of the time integration done')", Nint(Percentage)
End if
!Print *, n, m
!============================================
!=========== Calculation of a_nml ===========
a_nml = P_dn(n, m, l, q, lambda, mu, gamma, delta, stat)
If (stat .NE. 0) Then
  Print"(/'solver. Error in Function P_dn. stat=',i4)", stat
  Return
End If
!============================================

!====================================================
!=== Calculation of nsubsteps, delta_t and nsteps ===
If (timestride/4 < a_dt_curr / a_nml) Then
  nsubsteps = 4
Else
  nsubsteps = 1 + NINT(timestride / (a_dt_curr / a_nml))
End If
tau=1./a_nml
delta_t = timestride / (nsubsteps * 1.) 
nsteps  = nstrides * nsubsteps + 1
!====================================================

!================================================================
!========================= Allocations ==========================
Allocate(alpha(1:nsteps), Stat=ier)
If(ier.ne.0) Then
  Print "(/'solver error. Allocate alpha failed. ier=', i5)", ier 
  stat=ier ;  Return
End If
Allocate(rexi(1:nsteps,1:nsample))
If(ier.ne.0) Then
  Print "(/'solver error. Allocate rexi failed. ier=', i5)", ier 
  stat=ier ;  Return
End If
Allocate(imxi(1:nsteps,1:nsample))
If(ier.ne.0) Then
  Print "(/'solver error. Allocate imxi failed. ier=', i5)", ier 
  stat=ier ;  Return
End If
!================================================================
discr_corr=sqrt(1. + 0.5 * a_nml * delta_t)**5/Sqrt((a_nml * delta_t)**4*1./6.+&
(a_nml * delta_t)**3*2./3.+(a_nml * delta_t)**2*5./3.+(a_nml * delta_t)*2.+1)

!==============================================================================
!======= Generating of random field rexi_0 and calculation of rexi(1,:) ======= 
kappa=1+a_nml*delta_t
Call GGNML(dseed, 3*nsample, xi_first) 
!Call Calc_corr(a_nml, delta_t, c1)
!Call Calc_corr(a_nml, 2*delta_t, c2)
c1=(3*kappa*(kappa**2+1))/(kappa**4+4*kappa**2+1)
c2=(6*kappa**2)/(kappa**4+4*kappa**2+1)
Do k=1, nsample
   rexi(1,k)=xi_first((k-1)*3+1)
   rexi(2,k)=c1*xi_first((k-1)*3+1)+Sqrt(1-c1**2)*xi_first((k-1)*3+2)
   rexi(3,k)=c2*xi_first((k-1)*3+1)+((c1*(1-c2))/Sqrt(1-c1**2))*xi_first((k-1)*3+2)+&
             Sqrt(1-c2**2-((c1*(1-c2))/Sqrt(1-c1**2))**2)*xi_first((k-1)*3+3)
End do
If ((n .ne. 0) .OR. (m .ne. 0) .OR. (l .ne. 0)) Then
   rexi(1:3,:)=rexi(1:3,:)*sigma*Sqrt(3./(16.*a_nml**5))* (1. / sqrt(2.)) ! seting variance of imxi
Else
  rexi(1:3,:)=rexi(1:3,:) * ( sigma / sqrt((16./3.)*a_nml**5) )! seting variance of rexi
End If

!==============================================================================

!===================================================================
!===== Generating of white noise alpha and calculation of rexi ===== 
Do j = 1, nsample
  Call GGNML(dseed, nsteps, alpha(:))
  If(n == 0 .and. m == 0 .and. l == 0) Then
    alpha = alpha * sqrt(delta_t)
  Else
    alpha = alpha * sqrt(delta_t) / Sqrt(2.)  
  End If
  Do i = 4, nsteps
    ! integraton step
    rexi(i,j) = (3*kappa**2*rexi(i-1,j)-3*kappa*rexi(i-2,j)+rexi(i-3,j)+sigma*delta_t**2*alpha(i-1))/(kappa**3)
  End Do 
End Do
rexi(4:nsteps,:)=rexi(4:nsteps,:)*discr_corr       

!===================================================================

!==============================================================================
!======= Generating of random field imxi_0 and calculation of imxi(1,:) ======= 
If(n == 0 .and. m == 0 .and. l == 0) Then
  imxi(:,:) = 0
Else  
  Call GGNML(dseed, 3*nsample, xi_first) 
Do k=1, nsample
   imxi(1,k)=xi_first((k-1)*3+1)
   imxi(2,k)=c1*xi_first((k-1)*3+1)+Sqrt(1-c1**2)*xi_first((k-1)*3+2)
   imxi(3,k)=c2*xi_first((k-1)*3+1)+((c1*(1-c2))/Sqrt(1-c1**2))*xi_first((k-1)*3+2)+&
             Sqrt(1-c2**2-((c1*(1-c2))/Sqrt(1-c1**2))**2)*xi_first((k-1)*3+3)
End Do
   imxi(1:3,:)=imxi(1:3,:)*sigma*Sqrt(3./(16.*a_nml**5))* (1. / sqrt(2.)) ! seting variance of imxi
End If
!==============================================================================

!===================================================================
!===== Generating of white noise alpha and calculation of imxi ===== 
If(n == 0 .and. m == 0 .and. l == 0) Then
  imxi(:,:) = 0
Else  
  Do j = 1, nsample
    Call GGNML(dseed, nsteps, alpha(:))
    alpha = alpha * sqrt(delta_t) / Sqrt(2.)
    ! integraton step
    Do i = 4, nsteps
       imxi(i,j) = (3*kappa**2*imxi(i-1,j)-3*kappa*imxi(i-2,j)+imxi(i-3,j)+sigma*delta_t**2*alpha(i-1))/(kappa**3)
    End Do 
  End Do  
End If
imxi(4:nsteps,:)=imxi(4:nsteps,:)*discr_corr
!==========================================
!=========== Writing the answer ===========
Do j = 1, nsample  
  Do i = 1, nstrides 
    rexi_nml(i, j) = rexi(i * nsubsteps + 1, j)
    imxi_nml(i, j) = imxi(i * nsubsteps + 1, j)
  End Do
End Do
!=================
!= Deallocations =
Deallocate(rexi)
Deallocate(imxi)
Deallocate(alpha)
!=================

end subroutine solver

subroutine fft2d(xhalfngrid, yhalfngrid, rexi_nml, imxi_nml, rand_field, stat)

!=========================================================================================================
! PURPOSE
!
! This subroutine makes the inverse 2-dimensional fast fourier transformation
!
! Foe detailed description see FFT manual
!
! ARGS
! halfngrid = ngrid / 2
! ngrid - number of a points of the grid,
! rexi_nml, imxi_nml - real and imaginary part of Fourier coeffitients
! rand_field = Inverse_FFT( xi_nml )
!
! Author: D. Gayfulin, 2014
! Current code owner: D.Gayfulin
! Last updated: Jan, 2014
!=========================================================================================================

Use FFT, Only: SET99, FFT991
Implicit None

Integer, intent(in) :: xhalfngrid, yhalfngrid ! halfngrid = ngrid / 2
Real   , intent(in) :: rexi_nml(-xhalfngrid:xhalfngrid, -yhalfngrid:yhalfngrid)
                                                       ! Real  part of coeffitients
Real   , intent(in) :: imxi_nml(-xhalfngrid:xhalfngrid, -yhalfngrid:yhalfngrid)
                                                     ! Imaginary part of coeffitients
Real   , intent(out):: rand_field  (0:2*xhalfngrid + 1, 0:2*yhalfngrid + 1)       ! 2D random field
Integer, intent(out):: stat       ! status
Real                :: pi         ! number pi
Integer             :: xngrid, yngrid, vertngrid       ! grid resolution
Integer             :: i, j, k, m,p ,l    ! 3-dimensional indexes
Integer             :: x_ifax(1:13)                ! array  for subroutine FFT991
Integer             :: y_ifax(1:13)                ! array  for subroutine FFT991
Real, Allocatable   :: x_trigs(:), x_work(:), x_xx(:)  ! arrays for subroutine FFT991
Real, Allocatable   :: y_trigs(:), y_work(:), y_xx(:)  ! arrays for subroutine FFT991
Real, Allocatable   :: Reel(:,:), Imel(:,:)  ! arrays using for Fourier transform
Real, Allocatable   :: phi3(:,:), psi3(:,:)  ! arrays using for Fourier transform

!=========================
!===== Preparations ======
stat = 0
xngrid = 2 * xhalfngrid
yngrid = 2 * yhalfngrid
pi   = 4.0 * Atan(1.)
!============================================================
!======================= Allocations ========================
Allocate(x_trigs(1:3*xhalfngrid+1)); Allocate(y_trigs(1:3*yhalfngrid+1))
Allocate(x_work(1:xngrid+1)); Allocate(y_work(1:yngrid+1))
Allocate(x_xx(0:xngrid+1)); Allocate(y_xx(0:yngrid+1))
Allocate(Reel(-xhalfngrid:xhalfngrid,0:yngrid-1))
Allocate(Imel(-xhalfngrid:xhalfngrid,0:yngrid-1))

!============================================================
Call SET99 (x_trigs,x_ifax,xngrid)       ! calculation of the FFT coeff
Call SET99 (y_trigs,y_ifax,yngrid)       ! calculation of the FFT coeff
!=======================First stage==========================
Do l = -xhalfngrid, xhalfngrid

    Do m = 0, yhalfngrid
      y_xx(2*m) = 0.5 * (rexi_nml(l,m) + rexi_nml(-l,m))
    End Do

    Do m = 0, yhalfngrid-1
      y_xx(2*m+1) = 0.5 * (imxi_nml(l,m) + imxi_nml(-l,m))
    End Do

    y_xx(1)    = 0
    y_xx(yngrid)=2*y_xx(yngrid) ! this coeffitent should be multiplied by 2, see FFT manual
    y_xx(yngrid+1)=0
    Call  FFT991(y_xx, y_work, y_trigs, y_ifax, 1, yngrid+2, yngrid, 1, 1)       ! inverse  FFT
    Reel(l,0:yngrid-1) = y_xx(0:yngrid-1)

    Do m = 0, yhalfngrid
       y_xx(2*m) = 0.5 * (imxi_nml(l,m) - imxi_nml(-l,m))
    End Do

    Do m = 0, yhalfngrid-1
      y_xx(2*m+1) =  0.5 * (rexi_nml(-l,m) - rexi_nml(l,m))
    End Do
    y_xx(yngrid)=2*y_xx(yngrid) ! this coeffitent should be multiplied by 2, see FFT manual
    y_xx(1)      = 0
    y_xx(yngrid+1) = 0

    Call  FFT991(y_xx, y_work, y_trigs, y_ifax, 1, yngrid+2, yngrid, 1, 1)       ! inverse  FFT
    Imel(l,0:yngrid-1) = y_xx(0:yngrid-1)

End Do
Allocate( phi3(0:xngrid-1,0:yngrid-1))
Allocate( psi3(0:xngrid-1,0:yngrid-1))
!======================================Second stage=========================
Do j = 0, yngrid-1
    Do l = 0, xhalfngrid
       x_xx(2*l) = Reel(l,j)
    End Do

    Do l = 0, xhalfngrid-1
        x_xx(2*l+1)=Imel(l,j)
    End Do
    x_xx(xngrid)=2*x_xx(xngrid)    ! this coeffitent should be multiplied by 2, see FFT manual
    x_xx(1)      = 0
    x_xx(xngrid+1) = 0

    Call  FFT991(x_xx, x_work, x_trigs, x_ifax, 1, xngrid+2, xngrid, 1, 1)       ! inverse  FFT
    phi3(0:xngrid-1,j) = x_xx(0:xngrid-1) / (4*pi**2)

    Do l = 0, xhalfngrid
      x_xx(2*l) = 0.5 * (Imel(l,j) - Imel(-l,j))
    End Do

    Do l = 0, xhalfngrid-1
      x_xx(2*l+1) = 0.5 * (Reel(l,j) - Reel(-l,j))
    End Do
    x_xx(xngrid)=2*x_xx(xngrid)    ! this coeffitent should be multiplied by 2, see FFT manual
    x_xx(1)      = 0
    x_xx(xngrid+1) = 0

    Call  FFT991(x_xx, x_work, x_trigs, x_ifax, 1, xngrid+2, xngrid, 1, 1)       ! inverse  FFT
    psi3(0:xngrid-1,j) = x_xx(0:xngrid-1) / (4*pi**2)

End Do
!======================Deallocation=================================
Deallocate(Reel)
Deallocate(Imel)
Deallocate(x_trigs, y_trigs)
Deallocate(x_work, y_work)
Deallocate(x_xx, y_xx)
!======= Output of the result =======
Do i = 0, xngrid - 1
  Do j = 0, yngrid - 1
      rand_field(i,j) = phi3(i,j)
  End Do
End Do
!=====================================

Deallocate(phi3)
Deallocate(psi3)

End subroutine fft2d

subroutine fft3d(xhalfngrid, yhalfngrid, verthalfngrid, rexi_nml, imxi_nml, rand_field, stat)

!=========================================================================================================
! PURPOSE
!
! This subroutine makes the inverse 3-dimensional fast fourier transformation
!
! Foe detailed description see FFT manual
!
! ARGS
! halfngrid = ngrid / 2, where ngrid is the horizontal gridsize,
! verthalfngrid= vertngrid/ 2, where vertngrid is the vertical gridsize
! rexi_nml, imxi_nml - real and imaginary part of Fourier coeffitients
! rand_field = Inverse_FFT( xi_nml )
!
! Authors: I. Mamay, 2012
!          D. Gayfulin, 2013-2014
! Current code owner: D.Gayfulin
! Last updated: Jan, 2014
!=========================================================================================================


Use FFT, Only: SET99, FFT991
Implicit None

Integer, intent(in) :: xhalfngrid, yhalfngrid   ! halfngrid = ngrid / 2     
Integer, intent(in) :: verthalfngrid
Real   , intent(in) :: rexi_nml(-xhalfngrid:xhalfngrid, -yhalfngrid:yhalfngrid, -verthalfngrid:verthalfngrid)
                                                       ! Real  part of random process xi
Real   , intent(in) :: imxi_nml(-xhalfngrid:xhalfngrid, -yhalfngrid:yhalfngrid, -verthalfngrid:verthalfngrid) 
                                                     ! Imaginary part of random process xi
Real   , intent(out):: rand_field  (0:2*xhalfngrid + 1, 0:2*yhalfngrid + 1, 0:2*verthalfngrid + 1)       ! 3D random field
Integer, intent(out):: stat       ! status
Real                :: pi         ! number pi
Integer             :: xngrid, yngrid, vertngrid       ! number of a points of the grid
Integer             :: i, j, k, m,p ,l    ! 3-dimensional index
Integer             :: x_ifax(1:13)                ! array  for subroutine FFT991
Integer             :: y_ifax(1:13)                ! array  for subroutine FFT991
Integer             :: v_ifax(1:13)                ! array  for subroutine FFT991
Real, Allocatable   :: x_trigs(:), x_work(:), x_xx(:)  ! arrays for subroutine FFT991
Real, Allocatable   :: y_trigs(:), y_work(:), y_xx(:)  ! arrays for subroutine FFT991
Real, Allocatable   :: v_trigs(:), v_work(:), v_xx(:)  ! arrays for subroutine FFT991
Real, Allocatable   :: Redlm (:,:,:), Imdlm (:,:,:)  ! arrays using for Fourier transform
Real, Allocatable   :: Reel(:,:,:), Imel(:,:,:)  ! arrays using for Fourier transform
Real, Allocatable   :: phi3(:,:,:), psi3(:,:,:)  ! arrays using for Fourier transform

!=========================
!===== Preparations ======
stat = 0
xngrid = 2 * xhalfngrid
yngrid = 2 * yhalfngrid
vertngrid=2*verthalfngrid
pi   = 4.0 * Atan(1.)
!=========================

!============================================================
!======================= Allocations ========================
Allocate(x_trigs(1:3*xhalfngrid+1)); Allocate(y_trigs(1:3*yhalfngrid+1)); Allocate(v_trigs(1:3*verthalfngrid+1))
Allocate(x_work(1:xngrid+1)); Allocate(y_work(1:yngrid+1)); Allocate(v_work(1:vertngrid+1))
Allocate(x_xx(0:xngrid+1)); Allocate(y_xx(0:yngrid+1)); Allocate(v_xx(0:vertngrid+1))
Allocate(Redlm(-xhalfngrid:xhalfngrid,-yhalfngrid:yhalfngrid, 0:vertngrid-1))
Allocate(Imdlm(-xhalfngrid:xhalfngrid,-yhalfngrid:yhalfngrid, 0:vertngrid-1))
Allocate(Reel(-xhalfngrid:xhalfngrid,0:yngrid-1,0:vertngrid-1))
Allocate(Imel(-xhalfngrid:xhalfngrid,0:yngrid-1,0:vertngrid-1))
!============================================================

!================================================================
!=============== First stage=====================================
Call SET99 (x_trigs,x_ifax,xngrid)       ! calculation of the FFT coeff
Call SET99 (y_trigs,y_ifax,yngrid)       ! calculation of the FFT coeff
Call SET99 (v_trigs,v_ifax, vertngrid)
Do l = -xhalfngrid, xhalfngrid
  Do m = -yhalfngrid, yhalfngrid

    Do p = 0, verthalfngrid
      v_xx(2*p) = 0.5 * (rexi_nml(l,m,p) + rexi_nml(-l,-m,p))
    End Do

    Do p = 0, verthalfngrid-1
      v_xx(2*p+1) = 0.5 * (imxi_nml(l,m,p) + imxi_nml(-l,-m,p))
    End Do

    v_xx(1)    = 0
    v_xx(vertngrid)=2*v_xx(vertngrid)
    v_xx(vertngrid+1)=0
    Call  FFT991(v_xx, v_work, v_trigs, v_ifax, 1, vertngrid+2, vertngrid, 1, 1)       ! inverse  FFT
    Redlm(l,m,0:vertngrid-1) = v_xx(0:vertngrid-1)
   
    Do p = 0, verthalfngrid
       v_xx(2*p) = 0.5 * (imxi_nml(l,m,p) - imxi_nml(-l,-m,p))
    End Do

    Do p = 0, verthalfngrid-1
      v_xx(2*p+1) =  0.5 * (rexi_nml(-l,-m,p) - rexi_nml(l,m,p))
    End Do
    v_xx(vertngrid)=2*v_xx(vertngrid)
    v_xx(1)      = 0
    v_xx(vertngrid+1) = 0

    Call  FFT991(v_xx, v_work, v_trigs, v_ifax, 1, vertngrid+2, vertngrid, 1, 1)       ! inverse  FFT
    Imdlm(l,m,0:vertngrid-1) = v_xx(0:vertngrid-1)
    End Do
End Do
Deallocate(v_xx); Deallocate(v_trigs); Deallocate(v_work)
!================================================================

!================================================================
!=============== Second stage ===================================
Do l = -xhalfngrid, xhalfngrid
  Do k = 0, vertngrid-1

    Do m = 0, yhalfngrid
      y_xx(2*m) = 0.5 * ( Redlm(l,m,k) + Redlm(-l,m,k))
    End Do

    Do m = 0, yhalfngrid-1
      y_xx(2*m+1) = 0.5 * (Imdlm(l,m,k) + Imdlm(-l,m,k))
    End Do

    y_xx(1)      = 0
    y_xx(yngrid+1) = 0
    y_xx(yngrid)=2*y_xx(yngrid)
    Call  FFT991(y_xx, y_work, y_trigs, y_ifax, 1, yngrid+2, yngrid, 1, 1)       ! inverse  FFT
    Reel(l,0:yngrid-1,k) = y_xx(0:yngrid-1)

    Do m = 0, yhalfngrid
      y_xx(2*m) = 0.5 * (Imdlm(l,m,k) - Imdlm(-l,m,k))
    End Do

    Do m = 0, yhalfngrid-1
       y_xx(2*m+1) = 0.5 * (Redlm(-l,m,k) - Redlm(l,m,k))
    End Do

    y_xx(1)      = 0
    y_xx(yngrid+1) = 0
    y_xx(yngrid)=2*y_xx(yngrid)
    Call  FFT991(y_xx, y_work, y_trigs, y_ifax, 1, yngrid+2, yngrid, 1, 1)       ! inverse  FFT
    Imel(l,0:yngrid-1,k) = y_xx(0:yngrid-1)

  End Do
End Do
!================================================================

Deallocate(Redlm)
Deallocate(Imdlm)
Allocate(phi3(0:xngrid-1,0:yngrid-1,0:vertngrid-1))
Allocate(psi3(0:xngrid-1,0:yngrid-1,0:vertngrid-1))

!================================================================
!=============== Third stage ===================================
Do j = 0, yngrid-1
  Do k = 0, vertngrid-1

    Do l = 0, xhalfngrid
       x_xx(2*l) =  Reel(l,j,k)
    End Do

    Do l = 0, xhalfngrid-1
        x_xx(2*l+1)=Imel(l,j,k)
    End Do
    x_xx(xngrid)=2*x_xx(xngrid)
    x_xx(1)      = 0
    x_xx(xngrid+1) = 0

    Call  FFT991(x_xx, x_work, x_trigs, x_ifax, 1, xngrid+2, xngrid, 1, 1)       ! inverse  FFT
    phi3(0:xngrid-1,j,k) = x_xx(0:xngrid-1) / (8*pi**3)

    Do l = 0, xhalfngrid
      x_xx(2*l) = 0.5 * (Imel(l,j,k) - Imel(-l,j,k))
    End Do

    Do l = 0, xhalfngrid-1
      x_xx(2*l+1) = 0.5 * (Reel(l,j,k) - Reel(-l,j,k))
    End Do
    x_xx(xngrid)=2*x_xx(xngrid)
    x_xx(1)      = 0
    x_xx(xngrid+1) = 0

    Call  FFT991(x_xx, x_work, x_trigs, x_ifax, 1, xngrid+2, xngrid, 1, 1)       ! inverse  FFT
    psi3(0:xngrid-1,j,k) = x_xx(0:xngrid-1) / (8*pi**3) 

  End Do
End Do
!================================================================

Deallocate(Reel)
Deallocate(Imel)
Deallocate(x_trigs, y_trigs)
Deallocate(x_work, y_work)
Deallocate(x_xx, y_xx)

!=====================================
!======= Calculation of rand_field =======
Do i = 0, xngrid - 1
  Do j = 0, yngrid - 1
    Do k = 0, vertngrid - 1
      rand_field(i,j,k) = phi3(i,j,k)
    End Do
  End Do
End Do
!=====================================

Deallocate(phi3)
Deallocate(psi3)

end subroutine fft3d 

Subroutine generate_coarse_grid(xhalfngrid, yhalfngrid, verthalfngrid, n_min_coarse_grid, exp_factor_coarse_grid, ireg_grid)
!=========================================================================================================
! PURPOSE
!
! We perform integration in spectral space not for all wavevectors, but for coarser grid and then interpolate
! Author: D. Gayfulin, 2016
! Current code owner: D.Gayfulin
! Last updated: Feb, 2016
!
!==========================================================
Implicit None
!
Integer, intent(in)  :: xhalfngrid, yhalfngrid, verthalfngrid
Integer, intent(in)  :: n_min_coarse_grid
Real, Intent(in)     :: exp_factor_coarse_grid
Integer, intent(Out) :: ireg_grid(0:xhalfngrid,-yhalfngrid:yhalfngrid,-verthalfngrid:verthalfngrid)
!
Integer :: i, j, m, n, l
Integer :: coarse_points(0:xhalfngrid+yhalfngrid)
!===================Execituon========================
ireg_grid=0
Do i=0, n_min_coarse_grid
   coarse_points(i)=i
End Do
n=n_min_coarse_grid; i=n_min_coarse_grid
m=n; j=i
Do While (n .lt. xhalfngrid)
   n=Nint(exp_factor_coarse_grid*n); i=i+1
   If (n .gt. xhalfngrid) n=xhalfngrid
   coarse_points(i)=n
End do
Do While (m .lt. yhalfngrid)
   m=Nint(exp_factor_coarse_grid*m); j=j+1
   If (m .gt. yhalfngrid) m=yhalfngrid
   coarse_points(j)=m
End do
Do n=0, i
   Do m= 0, j
      ireg_grid(coarse_points(n), coarse_points(m), :)=1
      ireg_grid(coarse_points(n), -coarse_points(m), :)=1
   End Do
End Do
End Subroutine generate_coarse_grid

Subroutine spectral_interpolation(dseed, xhalfngrid, yhalfngrid, verthalfngrid, ireg_grid, lambda, mu, sigma, delta, q,&
                                  rexi_nml, imxi_nml, nstrides, nsample)
!=========================================================================================================
! PURPOSE
!
! Interpolation of random field in spectral space
! Author: D. Gayfulin, 2016
! Current code owner: D.Gayfulin
! Last updated: Feb, 2016
!

!==========================================================
Implicit None
!
Double Precision, intent(inout):: dseed

Integer, intent(in) :: xhalfngrid, yhalfngrid, verthalfngrid, nstrides, nsample
Integer, intent(in) :: ireg_grid(0:xhalfngrid,-yhalfngrid:yhalfngrid,-verthalfngrid:verthalfngrid)
Real, intent(in)    :: lambda, mu, sigma, delta, q
Real, intent(inout) :: rexi_nml(-xhalfngrid:xhalfngrid,-yhalfngrid:yhalfngrid,&
                                   -verthalfngrid:verthalfngrid, 1:nstrides, 1:nsample)
Real, intent(inout) :: imxi_nml(-xhalfngrid:xhalfngrid,-yhalfngrid:yhalfngrid,&
                                   -verthalfngrid:verthalfngrid, 1:nstrides, 1:nsample)
Integer :: i, j, m, n, l, curr_answ, curr_sample, stat
Integer :: x1, x2, y1, y2, x,y
Real :: P_dn
Real :: fx1y1, fx1y2, fx2y2, fx2y1
Real :: varnml, varx1y1, varx1y2, varx2y2, varx2y1
Real :: a_nml, a_nmlx1y1, a_nmlx1y2, a_nmlx2y2, a_nmlx2y1
Real :: wx1y1, wx1y2, wx2y1, wx2y2
Real :: rand_phase
Real :: gamma
Real :: Pi
!===================Execituon========================
Pi=4*atan(1.)
gamma=(1.*xhalfngrid)/yhalfngrid
Do m = -yhalfngrid, yhalfngrid
   Do n = 1, xhalfngrid
      If (ireg_grid(n, m, 0) .eq. 0) Then
         x1=n
         Do While (ireg_grid(x1, yhalfngrid, 0) .eq. 0)
            x1=x1-1
         End Do
         x2=n
         Do While (ireg_grid(x2, yhalfngrid, 0) .eq. 0)
            x2=x2+1
         End Do
         y2=m
         Do While (ireg_grid(xhalfngrid, Nint(Abs(1.*y2)), 0) .eq. 0)
            y2=y2+1
         End Do
         y1=m
         Do While (ireg_grid(xhalfngrid, Nint(Abs(1.*y1)), 0) .eq. 0)
            y1=y1-1
         End Do
         Do l=-verthalfngrid, verthalfngrid
            a_nml=P_dn(n, m, l, q, lambda, mu, gamma, delta, stat)
            varnml=sigma*Sqrt(3./(16.*a_nml**5))*(1./sqrt(2.))

            a_nmlx1y1=P_dn(x1, y1, l, q, lambda, mu, gamma, delta, stat)
            varx1y1=sigma*Sqrt(3./(16.*a_nmlx1y1**5))*(1./sqrt(2.))

            a_nmlx1y2=P_dn(x1, y2, l, q, lambda, mu, gamma, delta, stat)
            varx1y2=sigma*Sqrt(3./(16.*a_nmlx1y2**5))*(1./sqrt(2.))

            a_nmlx2y2=P_dn(x2, y2, l, q, lambda, mu, gamma, delta, stat)
            varx2y2=sigma*Sqrt(3./(16.*a_nmlx2y2**5))*(1./sqrt(2.))

            a_nmlx2y1=P_dn(x2, y1, l, q, lambda, mu, gamma, delta, stat)
            varx2y1=sigma*Sqrt(3./(16.*a_nmlx2y1**5))*(1./sqrt(2.))
            Do curr_answ=1, nstrides
               Do curr_sample=1, nsample
                  fx1y1=rexi_nml(x1,y1,l,curr_answ,curr_sample)
                  fx1y2=rexi_nml(x1,y2,l,curr_answ,curr_sample)
                  fx2y2=rexi_nml(x2,y2,l,curr_answ,curr_sample)
                  fx2y1=rexi_nml(x2,y1,l,curr_answ,curr_sample)
                  x=(n-x1)/(1.*x2-x1)
                  y=(m-y1)/(1.*y2-y1)
                  wx1y1=1-x-y+x*y
                  wx1y2=x-x*y
                  wx2y1=y-x*y
                  wx2y2=x*y
                  rexi_nml(n,m,l,curr_answ,curr_sample)=wx1y1*fx1y1+wx1y2*fx1y2+wx2y1*fx2y1+wx2y2*fx2y2
                  rexi_nml(n,m,l,curr_answ,curr_sample)=rexi_nml(n,m,l,curr_answ,curr_sample)*Sqrt(varnml)/&
                                Sqrt(wx1y1**2*varx1y1+wx1y2**2*varx1y2+wx2y1**2*varx2y1+wx2y2**2*varx2y2)

                  fx1y1=imxi_nml(x1,y1,l,curr_answ,curr_sample)
                  fx1y2=imxi_nml(x1,y2,l,curr_answ,curr_sample)
                  fx2y2=imxi_nml(x2,y2,l,curr_answ,curr_sample)
                  fx2y1=imxi_nml(x2,y1,l,curr_answ,curr_sample)
                  imxi_nml(n,m,l,curr_answ,curr_sample)=wx1y1*fx1y1+wx1y2*fx1y2+wx2y1*fx2y1+wx2y2*fx2y2
                  imxi_nml(n,m,l,curr_answ,curr_sample)=imxi_nml(n,m,l,curr_answ,curr_sample)*Sqrt(varnml)/&
                                Sqrt(wx1y1**2*varx1y1+wx1y2**2*varx1y2+wx2y1**2*varx2y1+wx2y2**2*varx2y2)
              End Do
            End Do
            Call GGUBS(dseed, 1, rand_phase)
            rand_phase=2*Pi*rand_phase
            rexi_nml(n,m,l,:,:)=rexi_nml(n,m,l,:,:)*Cos(rand_phase)-imxi_nml(n,m,l,:,:)*Sin(rand_phase)
            imxi_nml(n,m,l,:,:)=rexi_nml(n,m,l,:,:)*Sin(rand_phase)+imxi_nml(n,m,l,:,:)*Cos(rand_phase)
            rexi_nml(-n,-m,-l,:,:) =  rexi_nml(n,m,l,:,:)
            imxi_nml(-n,-m,-l,:,:) = -imxi_nml(n,m,l,:,:)
         End Do
      End If
   End Do
End Do

End Subroutine spectral_interpolation

Subroutine definegrid(xngrid_old, yngrid_old, vertngrid_old, xngrid_new, yngrid_new, vertngrid_new, comput_resolution,&
           L05, intpl_acceleration,  mesh_size, xdomain_size, ydomain_size, xngrid_coarse, yngrid_coarse, intpl_coeff)
!=========================================================================================================
! PURPOSE
!
! This subroutine calculates the prameters of extended area. 
! We expand our domain size to prevent correlations of the borders
!
! Author: D. Gayfulin, 2016
! Current code owner: D.Gayfulin
! Last updated: Oct, 2016
!
!==========================================================
Implicit None
!
Integer, intent(in)    :: xngrid_old, yngrid_old, vertngrid_old
Integer, intent(in)    :: intpl_acceleration
Integer, intent(in)    :: comput_resolution
Integer, intent(out)   :: xngrid_new, yngrid_new, vertngrid_new, xngrid_coarse, yngrid_coarse
Real   , intent(in)    :: L05
Real   , intent(in)    :: mesh_size
Real   , intent(inout) :: xdomain_size, ydomain_size
Real   , intent(out)   :: intpl_coeff
!Local parameters
Real :: L02
Integer :: xngrid_coarse_tmp, yngrid_coarse_tmp       
Real :: xcut_partion, ycut_partion
Integer :: xngrid_est, yngrid_est, vertngrid_est
!===================Execituon========================
L02=2.5*L05
xcut_partion=xdomain_size/(xdomain_size+L02)
Print "(' ',a, f7.4)", 'xcut_partition=', xcut_partion
ycut_partion=ydomain_size/(ydomain_size+L02)
Print "(' ',a, f7.4)", 'ycut_partition=', ycut_partion
xngrid_est=nint(xngrid_old/xcut_partion)
yngrid_est=nint(yngrid_old/ycut_partion)
If (intpl_acceleration .eq. 1) Then
   intpl_coeff=max((L05/mesh_size)/comput_resolution, 1.)
   Print *, 'intpl_coeff=', intpl_coeff
   xngrid_coarse_tmp=nint(xngrid_est/intpl_coeff)
   yngrid_coarse_tmp=nint(yngrid_est/intpl_coeff)
End If
Call nearest235(xngrid_est, xngrid_new)
Call nearest235(yngrid_est, yngrid_new)
If (intpl_acceleration .eq. 1) Then
   Call nearest235(xngrid_coarse_tmp, xngrid_coarse)
   Call nearest235(yngrid_coarse_tmp, yngrid_coarse)
Else
   xngrid_coarse=xngrid_est
   yngrid_coarse=yngrid_est
End If
If (vertngrid_old .ne. 0) Then
   vertngrid_est=nint(vertngrid_old/xcut_partion)
   Call nearest235(vertngrid_est, vertngrid_new)
Else
   vertngrid_new=0
End If
xdomain_size=mesh_size*xngrid_new
ydomain_size=mesh_size*yngrid_new

End subroutine definegrid

Subroutine bilinear_interpolation(rand_field_coarse, rand_field_full,&
                                  xngrid_ext, yngrid_ext, vertngrid_ext, xngrid_big, yngrid_big, nstrides, nsample)
!=========================================================================================================
! PURPOSE
!
! We interpolate our field from the coarse grid to the full grid
!
! Author: D. Gayfulin, 2016
! Current code owner: D.Gayfulin
! Last updated: Nov, 2016
Implicit None
Integer, intent(in)  ::  xngrid_ext, yngrid_ext, vertngrid_ext, xngrid_big, yngrid_big, nstrides, nsample
Real, intent(in)  :: rand_field_coarse(0:xngrid_ext+1, 0:yngrid_ext+1, 0:vertngrid_ext-1, 1:nstrides, 1:nsample)
Real,  intent(Out) :: rand_field_full(0:xngrid_big-1, 0:yngrid_big-1, 0:vertngrid_ext-1, 1:nstrides, 1:nsample)
! local vars
Integer :: i, j, k, m, t
Integer :: x1, x2, y1, y2, x, y
Real :: wx1y1, wx1y2, wx2y1, wx2y2
!Real :: fx1y1, fx1y2, fx2y2, fx2y1
Real :: x_coeff, y_coeff
!===================Execituon========================
x_coeff=(xngrid_big-1.)/(xngrid_ext-1)
y_coeff=(yngrid_big-1.)/(yngrid_ext-1)
Print *, 'bilinear interpolation started'
If (vertngrid_ext .eq. 1) Then
   Do i=0, xngrid_big-1
      Do j=0, yngrid_big-1
         x1=floor(i/x_coeff); x2=x1+1;
         y1=floor(j/y_coeff); y2=y1+1;
         x=i/x_coeff-x1
         y=j/y_coeff-y1
         wx1y1=1-x-y+x*y
         wx1y2=x-x*y
         wx2y1=y-x*y
         wx2y2=x*y
          Do m=1, nsample
            Do t=1, nstrides
               rand_field_full(i, j, 0, t, m)=wx1y1*rand_field_coarse(x1,y1,0,t,m)+&
                                              wx1y2*rand_field_coarse(x1,y2,0,t,m)+&
                                              wx2y1*rand_field_coarse(x2,y1,0,t,m)+&
                                              wx2y2*rand_field_coarse(x2,y2,0,t,m)
            End Do  
         End Do
      End Do
   End Do
Else
   Do i=0, xngrid_big-1
      Do j=0, yngrid_big-1
         x1=floor(i/x_coeff); x2=x1+1;
         y1=floor(j/y_coeff); y2=y1+1;
         x=i/x_coeff-x1
         y=j/y_coeff-y1
         wx1y1=1-x-y+x*y
         wx1y2=x-x*y
         wx2y1=y-x*y
         wx2y2=x*y
        Do k=0, vertngrid_ext-1
            Do t=1, nstrides
               Do m=1, nsample
                  rand_field_full(i, j, k, t, m)=wx1y1*rand_field_coarse(x1,y1,k,t,m)+&
                                                 wx1y2*rand_field_coarse(x1,y2,k,t,m)+&
                                                 wx2y1*rand_field_coarse(x2,y1,k,t,m)+&
                                                 wx2y2*rand_field_coarse(x2,y2,k,t,m)
               End Do
            End Do
        End Do
      End Do
   End Do
End If
Print *, 'bilinear interpolation ended'
End Subroutine bilinear_interpolation

Subroutine nearest235(ngrid, ngridnew)
!=========================================================================================================
! PURPOSE
!
! we find the smallest number ngridnew, greater than ngrid such that ngridnew=2^n*3^m*5^l
!
! Author: D. Gayfulin, 2016
! Current code owner: D.Gayfulin
! Last updated: Feb, 2016
!
Implicit None
Integer, intent(in)  :: ngrid
Integer, intent(out) :: ngridnew
!
integer :: answ
!===================Execituon========================
ngridnew=ngrid
Call is235(ngridnew, answ)
Do While ((answ .ne. 1) .OR. (MOD(ngridnew, 2) .eq. 1))
  ngridnew=ngridnew+1
  Call is235(ngridnew, answ)
End do
End Subroutine nearest235

Subroutine is235(input, answer)
!=========================================================================================================
! PURPOSE
!
! we check, if input nomber has the form 2^n*3^m*5^l
!
! Author: D. Gayfulin, 2016
! Current code owner: D.Gayfulin
! Last updated: Feb, 2016
!
! 1 for true, otherwise for false
Implicit None
Integer, intent(in)  :: input
Integer, intent(out) :: answer
!
Integer :: curr_num
!===================Execituon========================
curr_num=input
Do While (MOD(curr_num, 2) .eq. 0)
  curr_num=curr_num/2
End Do
Do While (MOD(curr_num, 3) .eq. 0)
  curr_num=curr_num/3
End Do
Do While (MOD(curr_num, 5) .eq. 0)
  curr_num=curr_num/5
End Do
answer=curr_num
!===================Execituon========================
End Subroutine is235
end module generator
 

Real Function P_dn(n, m, l, q, lambda, mu, gamma, delta, stat)
!========================================
! This Function calculates the polynomial
! of the Laplacian operator
!========================================
Implicit None
Integer, intent(in)  :: n, m, l                      ! indexes of Fourier coefficient
Real,    intent(in)  :: q                            ! smoothness
Real   , intent(in)  :: lambda, mu, gamma, delta     ! spatio and temporal pseudoscales
Integer, intent(out) :: stat                         ! status
stat = 0
P_dn = mu * ((1. + (n**2+(gamma*m)**2+(delta*l)**2)*lambda**2)**q)   ! polynomial 
End Function P_dn
!--------------------------------------------------------------------------------
!Origin: 'main.f90'
Program main

Use generator, Only: generator_launch   
Implicit None
!====================================
!  This is the main program of the SPG. Here we read the external parameters from the config file,
!  call the subroutine that computes the pseudo-random spatio-temporal field, and calculate the diagnostic statistics
!  of the computed field
! 
!  The external parameters are:
!  1)ngrid - number of gridpoints in each horizontal dimension.
!  2)vertngrid - number of gridpoints in the vertical dimension. 
!    !!!Note that for the two-dimensional version vertngrid should be equal to zero or one!!!
!  3)timeslice - time step in seconds, i.e. the time interval between the subsequent output spatial fields.
!  4)nstrides - number of time steps.
!  5)nsample - number of samples of fields generated. The fields from different samples are completely independent.
!  6)Std - field standard deviation.
!  7)L05 - The spatial correlation function of the field equals 0.5 at range L05.
!  8)T05 - The temporal correlation function of the field equals 0.2 at range T05.
!  9)a_dt_min - mininmal over the spectrum ratio step of integration/time scale. Should be less than 0.2.
!  10)a_dt_max - maximal over the spectrum ratio step of integration/time scale. Should be less than 3.
!  11)n_min_coarse_grid  - parameter n_0 of the coarse grid. The recommended value is 20 or more.
!  12)exp_factor_coarse_grid - parameter epsilon of the coarse grid. The recommended value is 0.1-0.2.
!  13)mesh_size - horizontal grid spacing (km).
!  14)dseed - seed for random numbers generation. Real number, should be greater than 1.
!
!  Authors: I.Mamay - 2012
!           D. Gayfulin - 2013-2016
!  Last update: October, 2016
!  Current code owner - D. Gayfulin, HMC of Russia, gayfulin@rambler.ru
!====================================
! External parameters:
! See the description above
!
Integer :: xngrid, yngrid, vertngrid
Integer :: n_min_coarse_grid
Integer :: nstrides, nsample
Integer :: calc_stat

Integer :: intpl_acceleration
Integer :: comput_resolution
!--------------------------------
Real :: timeslice
Real :: q
Real :: delta
Real :: std
Real :: L05, T05
Real :: a_dt_max, a_dt_min
Real :: mesh_size
Real :: exp_factor_coarse_grid
!-------------------------------
! Iternal parameters
!-------------------------------
! generated field
Real, Allocatable :: rand_field(:,:,:,:,:) ! dimensions: 1,2 - horisontal, 3 - vertical, 4 -time, 5-samples
!-------------------------------
! field parameters
Integer :: xhalfngrid, yhalfngrid, verthalfngrid ! 1/2 of resp. ngrid and vertngrid
!-------------------------------
! file access parameters
CHARACTER(Len=100):: filename ! config file
CHARACTER(Len=200):: fileout  ! output file for parameters
Integer, Parameter :: fileid=57              ! config file ID
Integer, Parameter :: ofilid=59              ! output file ID
!-------------------------------
! statistics parameters
Real :: avr ! variance of the whole field
Integer :: curr_range ! current distance between points (in km)
Real, Allocatable :: Corr_arr_x(:) ! array of spatial correlations 
Real, Allocatable :: Corr_arr_y(:) ! array of spatial correlations
Real, Allocatable :: Corr_arr_vert(:) ! array of spatial correlations
Real, Allocatable :: Corr_t(:)   ! array of temporal correlations 
Real, Allocatable :: var_arr(:)  ! array of variances for different time moments
Real, Allocatable :: num_l(:)    ! number of points, among which 
                                 ! the spatial correlation is being calculated for given range in space
Real, Allocatable :: num_l_y(:)    !
Real, Allocatable :: num_vert_l(:) ! number of vertical points, among which
                                 ! the spatial correlation is being calculated for given range in space
Real, Allocatable :: num_t(:)    ! number of points, among which
                                 ! the spatial correlation is being calculated for given time range
!-------------------------------
! other parameters
Integer :: n, m, l, i, k, j, t       ! loop counters
Integer :: ret_code, rtc, rtcc, stat ! return codes for subroutines
Double Precision  :: dseed           ! parameter for generating random values

! OV: for reading SPP instead of SDT
CHARACTER(Len=100):: carg3    ! possible third argument
Character(Len=3)  :: c_exp

Character(Len=10) :: ctime1, ctime2  ! CPU time

Real :: Computation_time
Character(Len=2)  :: c_hh1, c_hh2, c_mm1, c_mm2
Character(Len=6)  :: c_ss1, c_ss2
Real :: hh1, hh2, mm1, mm2, ss1, ss2

!INTEGER iargc,  getarg               ! input arguments parameters
integer :: iargc
!=========================================EXECUTION=============================================
!
!Opening config file
Print *, 'Stochastic Pattern Generator is launched'
Call Date_and_Time(time=ctime1)  ! time=hhmmss.sss
Print *, ''
IF( iargc() < 1) THEN
   Print *, 'Required parameters are:'
   Print *, ' 1. Config file name'
   Call Exit
END IF
Call getarg(1, filename)
Print *, 'Config file is ', Trim(filename)
Open(fileid, file = filename, form = 'formatted', Action='Read', Iostat=ret_code)
If (ret_code .eq. 0) Then
  Print *, 'Config file successfully opened'
Else
  Print *, 'Config file open failed, ret_code=', ret_code
  Call Exit(1)
End If
! reading config file
rtcc=0
Read(fileid, *, Iostat=rtc); rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) xngrid; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) yngrid; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) vertngrid; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) timeslice; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) nstrides; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) nsample; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) std; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) L05; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) T05; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) delta; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) a_dt_min; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) a_dt_max; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) n_min_coarse_grid; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) exp_factor_coarse_grid; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) intpl_acceleration; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) comput_resolution; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) calc_stat; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) mesh_size; rtcc=rtcc+rtc
Read(fileid, *, Iostat=rtc) dseed; rtcc=rtcc+rtc

If (xngrid .lt. 1) Then
   Print *, 'xngrid should be >=1, we set the default value 256'
   xngrid=256
End If

If (yngrid .lt. 1) Then
   Print *, 'yngrid should be >=1, we set the default value 256'
   yngrid=256
End If

If (vertngrid .lt. 0) Then
   Print *, 'vertngrid should be >=0, we set the default value 32'
   vertngrid=32
End If

If (timeslice .le. 0) Then
   Print *, 'timeslice should be >=0, we set the default value 3600'
   timeslice=3600
End If

If (nstrides .lt. 1) Then
   Print *, 'nstrides should be >=1,  we set the default value 12'
   nstrides=12
End If

If (nsample .lt. 1) Then
!   Print *, 'nsample should be >=1,  we set the default value 4'
!   nsample=4
   Print *, 'nsample <= 0, only parameters will be calculated'
   nsample = 0
   calc_stat = -1
End If

If (std .le. 0) Then
   Print *, 'std should be >0,  we set the default value 1'
   std=1
End If

If (L05 .le. 0) Then
   Print *, 'L05 should be >0,  we set the default value 100'
   L05=100
End If

If (T05 .le. 0) Then
   Print *, 'T02 should be >0,  we set the default value 7200'
   T05=7200
End If

If ((a_dt_min .le. 0) .OR. (a_dt_min .gt. 0.25)) Then
   Print *, 'a_dt_min should be between 0 and 0.25, we set the default value 0.05'
   a_dt_min=0.05
End If

If ((a_dt_max .lt. a_dt_min) .OR. (a_dt_max .gt. 5)) Then
   Print *, 'a_dt_max should be between a_dt_min and 5, we set the default value 3'
   a_dt_max=3
End If

If (n_min_coarse_grid .lt. 20) Then
    Print *, 'n_min_coarse_grid  should be >=20, we set the default value 20'
    n_min_coarse_grid=20
End If

If ((exp_factor_coarse_grid .le. 0.01) .OR. (exp_factor_coarse_grid .gt. 0.2)) Then
   Print *, 'exp_factor_coarse_grid should be between 0.01 and 0.2, we set the default value 0.1'
   exp_factor_coarse_grid=0.1
End If

If (mesh_size .le. 0) Then
   Print *, 'mesh_size should be >0,  we set the default value 7'
   mesh_size=7
End If

If (dseed .lt. 1) Then
   Print *, 'dseed should be >1,  we set the default value 405.7'
   dseed=405.7
End If
If (rtcc .eq. 0) Then
  Print *, 'Config file successfully read. The internal parameters are:'
  Print "(' ',a, i4, a)", 'x-dimension gridsize=', xngrid, ' points'
  Print "(' ',a, i4, a)", 'y-dimension gridsize=', yngrid, ' points'
  Print "(' ',a, i4, a)", 'vertical gridsize=', vertngrid, ' points'
  Print "(' ',a, f7.2, a)", 'time step=', timeslice, ' sec'
  Print "(' ',a, i4)", 'number of time steps=', nstrides
  Print "(' ',a, i4)", 'number of samples=', nsample
  Print "(' ',a, f6.3)", 'STD=', std
  Print "(' ',a, f8.2, a)", 'L05=', L05, ' km'
  Print "(' ',a, f9.2, a)", 'T05=', T05, ' sec'
  Print "(' ',a, f6.3)", 'delta=', delta
  Print "(' ',a, f6.3)", 'a_dt_min=', a_dt_min
  Print "(' ',a, f6.3)", 'a_dt_max=', a_dt_max
  Print "(' ',a, i4)", 'paramemter n_0 of the coarse grid=', n_min_coarse_grid
  Print "(' ',a, f6.3)", 'parameter epsilon of the coarse grid=', exp_factor_coarse_grid
  Print "(' ',a, i4)", 'interpolation acceleration, 1-yes, -1 -no=', intpl_acceleration
  Print "(' ',a, i4)", 'computational resolution=', comput_resolution
  Print "(' ',a, i4)", 'Calculate field statistics, 1-yes, -1 -no=', calc_stat
  Print "(' ',a, f6.3, a)", 'mesh_size=', mesh_size, ' km'
  Print "(' ',a, f16.8)", 'dseed=', dseed
  Print *, ''
Else
  Print *, 'Config file read failed, ret_code=', rtcc
  Call Exit(1)
End if
Close(fileid)
if ( iargc() >= 2 ) then
   call getarg(2, fileout)
   open(ofilid,file=trim(fileout),form='formatted',action='write',iostat=ret_code)
   if (ret_code /= 0) then
      print *, 'Open of parameter file '//trim(fileout)//' failed, ret_code=', ret_code
      call exit(1)
   endif
endif
IF( iargc() >= 3) THEN
  Call getarg(3, carg3)
  c_exp = carg3(1:3)
ELSE
  c_exp = 'SDT'
ENDIF

! defining parameters
q=0.5
exp_factor_coarse_grid=1+exp_factor_coarse_grid
xhalfngrid= Floor(xngrid*0.5)
yhalfngrid= Floor(yngrid*0.5)
verthalfngrid=Floor(vertngrid*0.5)
!Print *, 'verthalfngrid', verthalfngrid
!   main Call
Call Date_and_Time(time=ctime1)
Call generator_launch(xngrid, yngrid, vertngrid, q, std, L05, T05, delta, dseed, timeslice, nstrides, nsample,&
                      a_dt_min, a_dt_max, mesh_size, n_min_coarse_grid, exp_factor_coarse_grid,&
                      intpl_acceleration, comput_resolution, rand_field, c_exp, stat)
If (stat .NE. 0) Then
  Call Exit(stat)
End If
Call Date_and_Time(time=ctime2)  ! time=hhmmss.sss
!*******************************************************************************************!
! The field rand_field is already calculated at this point and can be written to an output file !
!*******************************************************************************************!

! Now we calculate some statistics of the generated field
If (calc_stat .eq. 1) Then

!Call Date_and_Time(time=ctime2)
!Print *, ctime1, ctime2
! Allocating statistics arrays
avr=0
Allocate(Corr_arr_x(0:xhalfngrid))
Allocate(Corr_arr_y(0:yhalfngrid))
Allocate(Corr_arr_vert(0:vertngrid-2))
Allocate(Corr_t(0:nstrides-1))
Allocate(var_arr(1:nstrides))
Allocate(num_l(0:xhalfngrid))
Allocate(num_l_y(0:yhalfngrid))
Allocate(num_vert_l(0:vertngrid-2))
Allocate(num_t(0:xngrid))
num_t(:)=0; Corr_arr_x(:)=0; Corr_arr_y(:)=0; Corr_arr_vert(:)=0; Corr_t(:)=0; var_arr(:)=0; num_l(:)=0; num_vert_l(:)=0
num_l_y(:)=0
Print "(' ',a, 2f11.5)", 'Field minimum and maximum', Minval(rand_field(:,:,:,:,:)), Maxval(rand_field(:,:,:,:,:))
! Calculating variance for different time moments
If (vertngrid .eq. 0) vertngrid=1
Do t=1, nstrides
Do m=1, nsample
   Do i = 0, xngrid-1
      Do j = 0, yngrid-1
        Do k = 0, vertngrid-1
            var_arr(t)= var_arr(t)+rand_field(i,j,k,t,m)*rand_field(i,j,k,t,m)
         End Do
      End Do
    End Do
End do
End do
var_arr(:)=var_arr(:)/((nsample*xngrid*yngrid)*(vertngrid))
! Variance output
!Do i=1, nstrides
!   Print *, 'Std, time=', i*timeslice,'sec',Sqrt(var_arr(i))
!End Do
! Calculating the total variance
Do t=1, nstrides
Do m=1, nsample
   Do i = 0, xngrid-1
      Do j = 0, yngrid-1
        Do k = 0, vertngrid-1
            avr=avr+rand_field(i,j,k,t,m)*rand_field(i,j,k,t,m)
         End Do
      End Do
    End Do
End do
End do
! Variance output
avr=avr/(nsample*xngrid*yngrid*nstrides*vertngrid)
Print "(' ',a, f9.5)", 'Standard deviation of the field=',Sqrt(avr)
! Calculating the spatial correlation function
Print *, 'Estimating correlation functions'
Do l=0, xhalfngrid
    num_l(l)=0
Do m=1, nsample
   Do t=1, nstrides
      Do j = 0, yngrid-1
         Do k = 0, vertngrid-1
            i=0
            Do While (i+l+1 .le. xngrid-1) 
               Corr_arr_x(l)=Corr_arr_x(l)+rand_field(i+l+1,j,k,t,m)*rand_field(i,j,k,t,m)
               num_l(l)=num_l(l)+1
               i=i+l+1
            End do
         End do
      End Do
   End Do
   End do
End Do
Do l=0, yhalfngrid
    num_l_y(l)=0
Do m=1, nsample
   Do t=1, nstrides
      Do i = 0, xngrid-1
         Do k = 0, vertngrid-1
            j=0
            Do While (j+l+1 .le. yngrid-1)
               Corr_arr_y(l)=Corr_arr_y(l)+rand_field(i,j+l+1,k,t,m)*rand_field(i,j,k,t,m)
               num_l_y(l)=num_l_y(l)+1
               j=j+l+1
            End do
         End do
      End Do
   End Do
   End do
End Do
Do l=0, vertngrid-2
    num_vert_l(l)=0
Do m=1, nsample
   Do t=1, nstrides
      Do i = 0, xngrid-1
         Do j = 0, yngrid-1
            k=0
            Do While (k+l+1 .le. vertngrid-1)
               Corr_arr_vert(l)=Corr_arr_vert(l)+rand_field(i,j,k+l+1,t,m)*rand_field(i,j,k,t,m)
               num_vert_l(l)=num_vert_l(l)+1
               k=k+l+1
            End do
         End do
      End Do
   End Do
   End do
End Do
! Calculating the temporal correlation function
Do l=0, nstrides-2
num_t(l)=0
Do m=1, nsample
  Do j = 0, yngrid-1
     Do k = 0, vertngrid-1
        Do i = 0, xngrid-1
            t=1
            Do While (t+l+1 .le. nstrides)
                Corr_t(l)=Corr_t(l)+rand_field(i,j,k,t,m)*rand_field(i,j,k,t+l+1,m)
                num_t(l)=num_t(l)+1
                t=t+l+1
            End do
         End do
      End do
   End Do
End Do
End do


Print *, ''
Print *, ' Spatial correlation x'
Print *, '---------------------------------'
Print *, '|  Distance(km) | Correlation   |'
Print *, '---------------------------------'
Print "(' |',i5, '          |    ',f7.4,'    |')", 0, 1.0
Do l=0, nint(1.*xhalfngrid/2)
   curr_range=nint((mesh_size)*(l+1))  ! range in km in the domain, 
                                                     ! which corresponds to l points distance on torus
   Print "(' |',i5, '          |    ',f7.4,'    |')", curr_range, Corr_arr_x(l)/(avr*num_l(l))
End do
Print *, '---------------------------------'
Print *, ' '
Print *, ' Spatial correlation y'
Print *, '---------------------------------'
Print *, '|  Distance(km) | Correlation   |'
Print *, '---------------------------------'
Print "(' |',i5, '          |    ',f7.4,'    |')", 0, 1.0
Do l=0, nint(1.*yhalfngrid/2)
   curr_range=nint((mesh_size)*(l+1))  ! range in km in the domain,
                                                     ! which corresponds to l points distance on torus
   Print "(' |',i5, '          |    ',f7.4,'    |')", curr_range, Corr_arr_y(l)/(avr*num_l_y(l))
End do
Print *, '---------------------------------'
Print *, ' '

If (vertngrid .gt. 1) Then
Print *, ' Vertical correlation'
Print *, '---------------------------------'
Print *, '|   Distance,   | Correlation   |'
Print *, '|   gridpoints  |               |'
Print *, '---------------------------------'
Print "(' |',i5, '          |    ',f7.4,'    |')", 0, 1.0
Do l=0, nint(1.*vertngrid/2-1)
   curr_range=nint((mesh_size*xngrid/(1.*vertngrid))*(l+1))  ! range in km in the domain,
                                                            ! which corresponds to l points distance on torus
   Print "(' |',i5, '          |    ',f7.4,'    |')", l+1, Corr_arr_vert(l)/(avr*num_vert_l(l))
End do
Print *, '---------------------------------'
End If
Print *, ' '

Print *, 'Temporal correlation'

Print *, '---------------------------------'
Print *, '|  Time(hours)  | Correlation   |'
Print *, '---------------------------------'
Print "(' |',i5, '          |    ',f7.4,'    |')", 0, 1.0
Do l=0, nstrides-2
   Print "(' |',f7.2, '        |    ',f7.4,'    |')", (Nint((l+1)*timeslice))/3600., Corr_t(l)/(avr*num_t(l))
End do
Print *, '---------------------------------'
Print *, ' '

Deallocate(var_arr)
Deallocate(Corr_arr_x, Corr_arr_y)
Deallocate(Corr_t)
Deallocate(num_l, num_l_y)
Deallocate(num_t)
End If
if (allocated(rand_field)) deallocate(rand_field)

!Call Date_and_Time(time=ctime2)  ! time=hhmmss.sss
c_hh1=ctime1(1:2); c_hh2=ctime2(1:2)
c_mm1=ctime1(3:4); c_mm2=ctime2(3:4)
c_ss1=ctime1(5:10); c_ss2=ctime2(5:10)
Read(c_hh1, *) hh1; Read(c_hh2, *) hh2
Read(c_mm1, *) mm1; Read(c_mm2, *) mm2
Read(c_ss1, *) ss1; Read(c_ss2, *) ss2
Computation_time=3600*(hh2-hh1)+60*(mm2-mm1)+ss2-ss1
Print "(' ',a,f8.3,a)", 'Total CPU time=', Computation_time, ' sec'
Print *, ' '
Print*, 'The program is successfully completed!'

End program main
