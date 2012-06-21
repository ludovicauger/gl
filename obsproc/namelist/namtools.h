C
C*    NAMELIST NAMTOOLS - TOOLS PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/09/94
C
#ifdef DOC
C
C     NAME        TYPE                   MEANING
C     ----        ----                   -------
C     LBUFTOOL      L      BUFR OBS. TOOLS
C     LSPLITR       L      SPLIT COMPRESSED BUFR REPORTS
C     LBUGDE        L      DEBUG BUFR DECODER
C     LBUGEN        L      DEBUG BUFR ENCODER
C     LBUGKY        L      DEBUG BUFR ENCODER (KEY)
C     LBUGRE        L      DEBUG BUFR DECODER (FOR RANGE)
C     NOTIBFTL      I      TOTAL NO. IF INPUT BUFR FILES
C
C     LCMATOOL      L      CMA OBS. TOOLS
C     LCMAFD        L  
C
C     LSIMTOOL      L      SIMULATED OBS. TOOLS
C     LSIMCONV      L      SIMULATED OBS. CONVERTION
C
#endif
                             NAMELIST/NAMTOOLS/
     L LBUFTOOL,LSPLITR ,LBUGDE  ,LBUGEN  ,LBUGKY  ,LBUGRE  ,
     I NOTIBFTL,
C
     L LCMATOOL,LCMAFD  ,
C
     L LSIMTOOL,LSIMCONV
C
C-----------------------------------------------------------------------
C
