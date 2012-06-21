C
C*    *COMIOT* - COMMON BLOCK CONTAINING INPUT/OUTPUT TABLES.
C
C     J. K. GIBSON     E.C.M.W.F.     17/11/81.
C
      COMMON /COMIOT/
     I NUMDDR,   NDDRLEN,
     I NIOLWF,   NIOSWF,   NIOUWF,   NIOFWF,   NIODWF,   NIOSLF,
     I NIOSLRF,  NIODFW,   NIOSHF,   NIOUHF,   NIOFHF,   NIODHF,
     I NIOQHF,
     I           NRLFWF(JPHGL),
     I           NUWFTAB(0:2,0:11),
     I           NFWFTAB(0:2,0:13),
     I           NSWFTAB(0:2,0:JPG3FLD+JPG3XF),
     I           NDFWTAB(0:2,0:3 ),
     I NG3FLDI,  NG3FLD,
     I NG3XP,    NG3XL(JPG3XF),
     L LMRLWF,   LMRSWF,   LMRUWF,   LMRFWF,   LMRDWF,   LMRDFW,
     I      NIOQWF,       NQWFTAB(0:2,0:10),   NRLQWF(JPHGL),
     L      LMRQWF,
     I HDNTAB
#ifdef DOC
C
C*      *NAME*    *TYPE*          *PURPOSE*
C
C
C     *LMRLWF*    *LOGICAL*   .TRUE. IF lwf IS MEMORY RESIDENT
C     *LMRSWF*    *LOGICAL*   .TRUE. IF swf IS MEMORY RESIDENT
C     *LMRUWF*    *LOGICAL*   .TRUE. IF uwf IS MEMORY RESIDENT
C     *LMRFWF*    *LOGICAL*   .TRUE. IF fwf IS MEMORY RESIDENT
C     *LMRDWF*    *LOGICAL*   .TRUE. IF dwf IS MEMORY RESIDENT
C     *LMRDFW*    *LOGICAL*   .TRUE. IF dfw IS MEMORY RESIDENT
C     *NUMDDR*    *INTEGER*   NUMBER OF DATA DESCRIPTION RECORDS ON
C                             UNBLOCKED FILES.
C     *NDDRLEN*   *INTEGER*   LENGTH OF DATA DESCRIPTION RECORDS ON
C                             UNBLOCKED FILES.
C     *NG3FLDI*  *INTEGER*  NO OF FIELDS IN INPUT  *G3* FILE
C     *NG3FLD*   *INTEGER*  NO OF FIELDS IN OUTPUT *G3* FILE
C     *NG3XP*      *INTEGER*   NO. OF EXTRA *G3 FIELDS
C     *NG3XL*      *INTEGER*   NO. OF LEVELS OF EACH EXTRA *G3 FIELD
C     *HDNTAB*    *INTEGER*   LOOK-UP TABLE. THE ARE 2 ENTRIES PER DATA
C                             SET:-
C                                  1) DATA SET NAME (EG 8HFT20    )
C                                  2) DATA TYPE:- 0 = BLOCKED DATA SET
C                                                 + = RECORD LENGTH FOR
C                                                     REGULAR UNBLOCKED
C                                                     DATA SET
C                                                 - = POINTER TO WORD
C                                                     ADDRESS TABLE FOR
C                                                     IRREGULAR DATA SET.
C
#endif
      DIMENSION
     I HDNTAB(2,100)
      INTEGER
     I HDNTAB
      LOGICAL
     L LMRLWF,   LMRSWF,   LMRUWF,   LMRFWF,   LMRDWF,   LMRDFW
C
C     ------------------------------------------------------------------
C
