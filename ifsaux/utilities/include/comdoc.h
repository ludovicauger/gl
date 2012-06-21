*COMDECK COMDOC
C*    *COMDOC* - SYSTEM PARAMETERS FOR *DOCTOR* SYSTEM.
C
C          J. K. GIBSON     5/2/80.
C
C     *OLYMPUS* *COMBAS* MODIFIED FOR *DOCTOR* SYSTEM.
C
      COMMON /COMDOC/
     + NOUT,     NIN,
     I NCYCLE,   NVERS,
     R OSVERS,
     + HLABL1,   HLABL2,   HLABL3,   HLABL4,   HLABL5,   HLABL6,
     + HLABL7,   HLABL8
#ifdef DOC
C***
C
C      NAME     TYPE      PURPOSE
C      ----     ----      -------
C
C     *NOUT*    INTEGER   OUTPUT STREAM FOR PRINT.
C     *NIN*     INTEGER   INPUT STREAM FOR INPUT DATA.
C     *NCYCLE*  INTEGER   CYCLE NUMBER OF SOURCE LIBRARIES
C     *NVERS*   INTEGER   MODEL VERSION NUMBER
C     *OSVERS*  REAL      Operating System Version number
C     *HLABEL1*           *HLABL1* TO *HLABL8* CONTAIN SPACE FOR STORING
C        TO     INTEGER   LABELS IN HOLLERITH FORM.
C     *HLABEL8*
C
#endif
      DIMENSION
     H HLABL1(5),          HLABL2(5),          HLABL3(5),
     H HLABL4(5),          HLABL5(5),          HLABL6(5),
     H HLABL7(5),          HLABL8(5)
C
C     ------------------------------------------------------------------
C
