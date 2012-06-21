      MODULE COMTOOLS

      IMPLICIT NONE


!*     COMTOOLS - TOOLS PARAMETERS

!        D. VASILJEVIC   ECMWF     15/09/94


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

      LOGICAL LBUFTOOL 
      LOGICAL LSPLITR 
      LOGICAL LBUGDE 
      LOGICAL LBUGEN 
      LOGICAL LBUGKY 
      LOGICAL LBUGRE 
      LOGICAL LCMATOOL 
      LOGICAL LCMAFD 
      LOGICAL LSIMTOOL 
      LOGICAL LSIMCONV 


      INTEGER NOTIBFTL 

!-----------------------------------------------------------------------

      END MODULE COMTOOLS
