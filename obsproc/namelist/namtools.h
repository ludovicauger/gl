
!*    NAMELIST NAMTOOLS - TOOLS PARAMETERS

!        D. VASILJEVIC   ECMWF     15/09/94

#ifdef DOC

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     LBUFTOOL      L      BUFR OBS. TOOLS
!     LSPLITR       L      SPLIT COMPRESSED BUFR REPORTS
!     LBUGDE        L      DEBUG BUFR DECODER
!     LBUGEN        L      DEBUG BUFR ENCODER
!     LBUGKY        L      DEBUG BUFR ENCODER (KEY)
!     LBUGRE        L      DEBUG BUFR DECODER (FOR RANGE)
!     NOTIBFTL      I      TOTAL NO. IF INPUT BUFR FILES

!     LCMATOOL      L      CMA OBS. TOOLS
!     LCMAFD        L  

!     LSIMTOOL      L      SIMULATED OBS. TOOLS
!     LSIMCONV      L      SIMULATED OBS. CONVERTION

#endif
NAMELIST/NAMTOOLS/&
&LBUFTOOL,LSPLITR ,LBUGDE  ,LBUGEN  ,LBUGKY  ,LBUGRE  ,&
&NOTIBFTL,&

&LCMATOOL,LCMAFD  ,&

&LSIMTOOL,LSIMCONV

!-----------------------------------------------------------------------


