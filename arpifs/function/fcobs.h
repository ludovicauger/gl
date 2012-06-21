
!*    YOMOBFUN - STATEMENT FUNCTIONS FOR OBS. PROCESSING

!        D. VASILJEVIC    ECMWF    09/09/1991

#ifdef DOC

!     IBITS (INVAR,IPOS,ICOVR)=AND(SHIFTR(INVAR,IPOS),ICOVR)
!     STATEMENT FUNCTION TO UNPACK ANY BIT PATTERN

!     VARIABLE   / TYPE /                   MEANING                    /
!     --------     -----                    --------
!     IBITST         I        STATEMENT FUNCTION
!     INVAR          I        WORD TO BE UNPACKED
!     IPOS           I        BIT POSITION OF BIT STRUCT. TO BE UNPACKED
!     ICOVR          I        NO. OF BIT OCC. BY THE BIT STRUCTURE
!     not used

!     INSERT(INVAR,INVAL,IBIT)=INVAR.OR.(SHIFTL(INVAL,IBIT))
!     STATEMENT FUNCTION TO INSERT ANY BIT PATTERN

!     VARIABLE   / TYPE /                   MEANING                    /
!     --------     -----                    --------
!     INSERT         I        STATEMENT FUNCTION
!     INVAR          I        WORD TO APPLY FUN. ON
!     INVAL          I        BIT PATTERN TO BE INSERTED
!     IBIT           I        BIT POSITION

!     WE CHANGED SHIFTL T0 ISHFT AND .OR. TO IOR



!     ICHBPT(IVAR,IBP,IBO)    =IVAR.AND.
!    &                      (SHIFTL(177777777777777777777B,IBP+IBO).OR.
!                            SHIFTR(177777777777777777777B,64 -IBP)   )
!     STATEMENT FUNCTION TO CHANGE BIT PATTERN OF ONES TO ZEROS

!     VARIABLE   / TYPE /                   MEANING                    /
!     --------     -----                    --------
!     ICHBPT         I        STATEMENT FUNCTION
!     IVAR           I        INPUT WORD TO BE DEALT WITH
!     IBP            I        BIT POSITION OF BIT PATTERN
!     IBO            I        NUMBER OF BITS TAKEN BY BIT PATTERN
!     not used
#endif
!     INSERT(INVAR,INVAL,INBIT)=INVAR.OR.(SHIFTL(INVAL,INBIT))

      INTEGER INSERT,INVAR,INVAL,INBIT
      INSERT(INVAR,INVAL,INBIT) = IOR(INVAR,ISHFT(INVAL,INBIT))
      INTEGER INTREA
      REAL ZARG
      INTREA(ZARG)=MIN(MAX(-2147483647,INT(ZARG)),2147483647)
      REAL REAINT
      INTEGER IARG
      REAINT(IARG)=FLOAT(MIN(MAX(-2147483647,IARG),2147483647))

!     ------------------------------------------------------------------

