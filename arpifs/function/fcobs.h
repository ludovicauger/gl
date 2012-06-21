C
C*    YOMOBFUN - STATEMENT FUNCTIONS FOR OBS. PROCESSING
C
C        D. VASILJEVIC    ECMWF    09/09/1991
C
#ifdef DOC
C
C     IBITS (INVAR,IPOS,ICOVR)=AND(SHIFTR(INVAR,IPOS),ICOVR)
C     STATEMENT FUNCTION TO UNPACK ANY BIT PATTERN
C
C     VARIABLE   / TYPE /                   MEANING                    /
C     --------     -----                    --------
C     IBITST         I        STATEMENT FUNCTION
C     INVAR          I        WORD TO BE UNPACKED
C     IPOS           I        BIT POSITION OF BIT STRUCT. TO BE UNPACKED
C     ICOVR          I        NO. OF BIT OCC. BY THE BIT STRUCTURE
C     not used
C
C     INSERT(INVAR,INVAL,IBIT)=INVAR.OR.(SHIFTL(INVAL,IBIT))
C     STATEMENT FUNCTION TO INSERT ANY BIT PATTERN
C
C     VARIABLE   / TYPE /                   MEANING                    /
C     --------     -----                    --------
C     INSERT         I        STATEMENT FUNCTION
C     INVAR          I        WORD TO APPLY FUN. ON
C     INVAL          I        BIT PATTERN TO BE INSERTED
C     IBIT           I        BIT POSITION
C
C     WE CHANGED SHIFTL T0 ISHFT AND .OR. TO IOR
C
C
C
C     ICHBPT(IVAR,IBP,IBO)    =IVAR.AND.
C    &                      (SHIFTL(177777777777777777777B,IBP+IBO).OR.
C                            SHIFTR(177777777777777777777B,64 -IBP)   )
C     STATEMENT FUNCTION TO CHANGE BIT PATTERN OF ONES TO ZEROS
C
C     VARIABLE   / TYPE /                   MEANING                    /
C     --------     -----                    --------
C     ICHBPT         I        STATEMENT FUNCTION
C     IVAR           I        INPUT WORD TO BE DEALT WITH
C     IBP            I        BIT POSITION OF BIT PATTERN
C     IBO            I        NUMBER OF BITS TAKEN BY BIT PATTERN
C     not used
#endif
C     INSERT(INVAR,INVAL,INBIT)=INVAR.OR.(SHIFTL(INVAL,INBIT))
      INSERT(INVAR,INVAL,INBIT) = IOR(INVAR,ISHFT(INVAL,INBIT))
      INTREA(ZARG)=MIN(MAX(-2147483647,INT(ZARG)),2147483647)
      REAINT(IARG)=FLOAT(MIN(MAX(-2147483647,IARG),2147483647))
C
C     ------------------------------------------------------------------
C
