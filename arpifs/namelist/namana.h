!
!        D. VASILJEVIC   ECMWF     01/03/1990
!
#ifdef DOC
!
!     NAME                 MEANING                         DEFAULT
!     ----                 -------                         -------
!
!     ALATNB  NORTHERN BOUNDARY OF ANALYSIS AREA             90.
!     ALATSB  SOUTHERN BOUNDARY OF ANALYSIS AREA            -90.
!     ALONWB  WESTERN BOUNDARY OF ANALYSIS AREA            -180.
!     ALONEB  EASTERN BOUNDARY OF ANALYSIS AREA             180.
!     ALEVINF INFERIOR PRESSURE LEVEL OF ANALYSIS AREA   120000.
!     ALEVSUP SUPERIOR PRESSURE LEVEL OF ANALYSIS AREA        1.
#endif
      NAMELIST/NAMANA/
     & ALATNB  ,ALATSB  ,ALONWB  ,ALONEB  ,ALEVINF ,ALEVSUP
!
!     ------------------------------------------------------------------
!
